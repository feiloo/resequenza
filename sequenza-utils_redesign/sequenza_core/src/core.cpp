#include "sequenza_core/core.hpp"
#include "parsers.h"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cerrno>
#include <cstring>
#include <dirent.h>
#include <exception>
#include <fcntl.h>
#include <fstream>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <signal.h>
#include <thread>
#include <unistd.h>
#include <unordered_map>
#include <vector>

namespace sequenza_core {
namespace {

constexpr std::array<char, 4> BASES = {'A', 'C', 'G', 'T'};
constexpr std::array<const char*, 24> CANONICAL_SUFFIXES = {
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12",
    "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "X", "Y",
};
constexpr std::array<const char*, 24> CANONICAL_CHROMOSOMES_NATIVE = {
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
    "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
    "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY",
};
constexpr std::array<unsigned long long, 24> GRCH38_CANONICAL_LENGTHS = {
    248956422ULL, 242193529ULL, 198295559ULL, 190214555ULL,
    181538259ULL, 170805979ULL, 159345973ULL, 145138636ULL,
    138394717ULL, 133797422ULL, 135086622ULL, 133275309ULL,
    114364328ULL, 107043718ULL, 101991189ULL, 90338345ULL,
    83257441ULL, 80373285ULL, 58617616ULL, 64444167ULL,
    46709983ULL, 50818468ULL, 156040895ULL, 57227415ULL,
};
constexpr size_t CANONICAL_AUTOSOME_COUNT = 22;

struct SampleCounts {
    std::array<int, 4> counts = {0, 0, 0, 0};
    std::array<int, 4> strand = {0, 0, 0, 0};
    int sum = 0;
};

struct BinnedRow {
    std::string raw;
    std::string chromosome;
    int position = 0;
    int depth_normal = 0;
    int depth_tumor = 0;
    double depth_ratio = 0.0;
    std::string genotype;
    double gc = 0.0;
    std::string alleles_tumor;
};

struct BinnedWindowState {
    std::string chromosome;
    int start = 0;
    long depth_normal_sum = 0;
    long depth_tumor_sum = 0;
    double depth_ratio_sum = 0.0;
    double gc_sum = 0.0;
    int row_count = 0;

    bool is_empty() const {
        return row_count == 0;
    }

    void reset() {
        chromosome.clear();
        start = 0;
        depth_normal_sum = 0;
        depth_tumor_sum = 0;
        depth_ratio_sum = 0.0;
        gc_sum = 0.0;
        row_count = 0;
    }
};

struct PartitionOutputStats {
    unsigned long long line_count = 0;
    unsigned long long byte_size = 0;
};

using PileupRow = PileupRecord;

std::string join_strings(const std::vector<std::string>& items,
                         const std::string& sep);
bool round_half_even_to_long(double value, int digits, long* out);
std::string read_fd_all(int fd);
bool starts_with(const std::string& text, const std::string& prefix);
bool gz_getline(gzFile handle, std::string* out);
std::string dirname_of(const std::string& path);
std::string basename_of(const std::string& path);
bool flush_gc_windows(const std::string& chrom,
                      int* start,
                      std::string* buffer,
                      int window,
                      const std::vector<std::string>& needed,
                      std::vector<GCData>* gc_windows);
void filter_auto_regions_native(const std::vector<std::string>& region_names,
                                bool ignore_nonchr_contigs,
                                std::vector<std::string>* kept,
                                std::vector<std::string>* ignored_noncanonical_chr,
                                std::vector<std::string>* ignored_nonchr);
bool process_region_task(const RegionTask& task,
                         PartitionOutputStats* output_stats,
                         NativeError* error);

std::string strip_trailing_newline(const std::string& line) {
    if (!line.empty() && line.back() == '\n') {
        return line.substr(0, line.size() - 1);
    }
    return line;
}

std::vector<std::string> split_tabs(const std::string& line) {
    std::vector<std::string> fields;
    std::string current;
    for (char ch : line) {
        if (ch == '\t') {
            fields.push_back(current);
            current.clear();
        } else {
            current.push_back(ch);
        }
    }
    fields.push_back(current);
    return fields;
}

std::string join_tabs(const std::vector<std::string>& fields) {
    if (fields.empty()) {
        return std::string();
    }
    std::string out = fields[0];
    for (size_t i = 1; i < fields.size(); ++i) {
        out.push_back('\t');
        out += fields[i];
    }
    return out;
}

bool is_canonical_suffix(const std::string& suffix) {
    for (const char* canonical : CANONICAL_SUFFIXES) {
        if (suffix == canonical) {
            return true;
        }
    }
    return false;
}

bool is_noncanonical_chr_label_native(const std::string& chromosome) {
    return starts_with(chromosome, "chr") &&
           !is_canonical_suffix(chromosome.substr(3));
}

bool parse_binned_row_text_native(const std::string& raw_line,
                                  BinnedRow* out,
                                  NativeError* error) {
    out->raw = raw_line;
    std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_line));
    if (fields.size() != 14) {
        error->type_name = "ValueError";
        error->message = "seqz row must have exactly 14 tab-separated fields (got " +
            std::to_string(fields.size()) + ")";
        return false;
    }
    try {
        out->chromosome = fields[0];
        out->position = std::stoi(fields[1]);
        out->depth_normal = std::stoi(fields[3]);
        out->depth_tumor = std::stoi(fields[4]);
        out->depth_ratio = std::stod(fields[5]);
        out->genotype = fields[8];
        out->gc = std::stod(fields[9]);
        out->alleles_tumor = fields[12];
    } catch (const std::exception&) {
        error->type_name = "ValueError";
        error->message = "failed to parse seqz row fields";
        return false;
    }
    return true;
}

bool parse_pileup_row_text_native(const std::string& raw_line,
                                  PileupRow* out,
                                  NativeError* error) {
    std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_line));
    if (fields.size() != 6) {
        error->type_name = "ValueError";
        error->message = "pileup row must have exactly 6 tab-separated fields (got " +
            std::to_string(fields.size()) + ")";
        return false;
    }
    if (fields[2].empty()) {
        error->type_name = "ValueError";
        error->message = "pileup reference base must not be empty";
        return false;
    }
    try {
        out->chromosome = fields[0];
        out->position = std::stoi(fields[1]);
        out->ref = static_cast<char>(std::toupper(
            static_cast<unsigned char>(fields[2][0])));
        out->depth = std::stoi(fields[3]);
        out->pileup = fields[4];
        out->quality = fields[5];
    } catch (const std::exception&) {
        error->type_name = "ValueError";
        error->message = "failed to parse pileup row fields";
        return false;
    }
    return true;
}

struct TabixReader {
    pid_t pid = -1;
    FILE* stream = nullptr;
    int stderr_fd = -1;
};

struct FastaReader {
    pid_t pid = -1;
    FILE* stream = nullptr;
    int stderr_fd = -1;
    std::string reference_path;
    std::string region;
    int position = 0;
    char current_base = 'N';
    bool header_read = false;
};

struct CommandResult {
    int exit_status = 0;
    std::string stdout_text;
    std::string stderr_text;
};

bool run_command_capture(const std::vector<std::string>& argv,
                         bool capture_stdout,
                         CommandResult* result,
                         NativeError* error) {
    int stdout_pipe[2] = {-1, -1};
    int stderr_pipe[2] = {-1, -1};
    if (capture_stdout && pipe(stdout_pipe) != 0) {
        error->type_name = "OSError";
        error->message = "failed to create stdout pipe: " + std::string(std::strerror(errno));
        return false;
    }
    if (pipe(stderr_pipe) != 0) {
        if (stdout_pipe[0] >= 0) {
            close(stdout_pipe[0]);
            close(stdout_pipe[1]);
        }
        error->type_name = "OSError";
        error->message = "failed to create stderr pipe: " + std::string(std::strerror(errno));
        return false;
    }

    pid_t pid = fork();
    if (pid < 0) {
        if (stdout_pipe[0] >= 0) {
            close(stdout_pipe[0]);
            close(stdout_pipe[1]);
        }
        close(stderr_pipe[0]);
        close(stderr_pipe[1]);
        error->type_name = "OSError";
        error->message = "failed to fork process: " + std::string(std::strerror(errno));
        return false;
    }

    if (pid == 0) {
        if (capture_stdout) {
            dup2(stdout_pipe[1], STDOUT_FILENO);
            close(stdout_pipe[0]);
            close(stdout_pipe[1]);
        } else {
            int devnull = open("/dev/null", O_WRONLY);
            if (devnull >= 0) {
                dup2(devnull, STDOUT_FILENO);
                close(devnull);
            }
        }
        dup2(stderr_pipe[1], STDERR_FILENO);
        close(stderr_pipe[0]);
        close(stderr_pipe[1]);

        std::vector<char*> argv_ptrs;
        argv_ptrs.reserve(argv.size() + 1);
        for (const std::string& arg : argv) {
            argv_ptrs.push_back(const_cast<char*>(arg.c_str()));
        }
        argv_ptrs.push_back(nullptr);
        execvp(argv_ptrs[0], argv_ptrs.data());
        dprintf(STDERR_FILENO, "failed to exec %s: %s\n",
                argv[0].c_str(), std::strerror(errno));
        _exit(127);
    }

    if (capture_stdout) {
        close(stdout_pipe[1]);
    }
    close(stderr_pipe[1]);

    result->stdout_text.clear();
    result->stderr_text.clear();
    if (capture_stdout) {
        result->stdout_text = read_fd_all(stdout_pipe[0]);
        close(stdout_pipe[0]);
    }
    result->stderr_text = read_fd_all(stderr_pipe[0]);
    close(stderr_pipe[0]);

    int status = 0;
    if (waitpid(pid, &status, 0) < 0) {
        error->type_name = "OSError";
        error->message = "failed waiting for child process: " + std::string(std::strerror(errno));
        return false;
    }
    result->exit_status = status;
    return true;
}

bool is_missing_dependency_status(int status, const std::string& stderr_text) {
    return WIFEXITED(status) &&
           WEXITSTATUS(status) == 127 &&
           stderr_text.find("failed to exec") != std::string::npos;
}

bool is_expected_broken_pipe_status(int status, const std::string& stderr_text) {
    if (WIFSIGNALED(status) && WTERMSIG(status) == SIGPIPE) {
        return true;
    }
    return stderr_text.find("Broken pipe") != std::string::npos;
}

bool run_tabix_command_native(const std::string& tabix_bin,
                              const std::vector<std::string>& tabix_args,
                              const std::string& file_name,
                              const std::string& operation,
                              bool capture_stdout,
                              CommandResult* result,
                              NativeError* error) {
    std::vector<std::string> argv;
    argv.reserve(tabix_args.size() + 2);
    argv.push_back(tabix_bin);
    for (const std::string& arg : tabix_args) {
        argv.push_back(arg);
    }
    argv.push_back(file_name);

    if (!run_command_capture(argv, capture_stdout, result, error)) {
        return false;
    }
    if (!WIFEXITED(result->exit_status) || WEXITSTATUS(result->exit_status) != 0) {
        std::string stderr = result->stderr_text;
        if (!stderr.empty() && stderr.back() == '\n') {
            stderr.pop_back();
        }
        if (stderr.empty()) {
            stderr = "unknown error";
        }
        if (is_missing_dependency_status(result->exit_status, result->stderr_text)) {
            error->type_name = "DependencyError";
            error->message = "Please install tabix or provide tabix path in the appropriate argument";
        } else {
            error->type_name = "TabixError";
            error->message = "tabix " + operation + " failed for " + file_name + ": " + stderr;
        }
        return false;
    }
    return true;
}

bool open_tabix_reader(const std::string& tabix_bin,
                       const std::string& pileup_path,
                       const std::string& region,
                       TabixReader* out,
                       NativeError* error) {
    int stdout_pipe[2];
    int stderr_pipe[2];
    if (pipe(stdout_pipe) != 0 || pipe(stderr_pipe) != 0) {
        error->type_name = "OSError";
        error->message = "failed to create tabix pipes: " + std::string(std::strerror(errno));
        return false;
    }

    pid_t pid = fork();
    if (pid < 0) {
        close(stdout_pipe[0]);
        close(stdout_pipe[1]);
        close(stderr_pipe[0]);
        close(stderr_pipe[1]);
        error->type_name = "OSError";
        error->message = "failed to fork tabix process: " + std::string(std::strerror(errno));
        return false;
    }

    if (pid == 0) {
        dup2(stdout_pipe[1], STDOUT_FILENO);
        dup2(stderr_pipe[1], STDERR_FILENO);
        close(stdout_pipe[0]);
        close(stdout_pipe[1]);
        close(stderr_pipe[0]);
        close(stderr_pipe[1]);
        execlp(tabix_bin.c_str(),
              tabix_bin.c_str(),
              pileup_path.c_str(),
              region.c_str(),
              static_cast<char*>(nullptr));
        dprintf(STDERR_FILENO, "failed to exec %s: %s\n",
                tabix_bin.c_str(), std::strerror(errno));
        _exit(127);
    }

    close(stdout_pipe[1]);
    close(stderr_pipe[1]);
    FILE* stream = fdopen(stdout_pipe[0], "r");
    if (stream == nullptr) {
        close(stdout_pipe[0]);
        close(stderr_pipe[0]);
        int status = 0;
        waitpid(pid, &status, 0);
        error->type_name = "OSError";
        error->message = "failed to open tabix stdout stream: " + std::string(std::strerror(errno));
        return false;
    }

    out->pid = pid;
    out->stream = stream;
    out->stderr_fd = stderr_pipe[0];
    return true;
}

std::string read_fd_all(int fd) {
    std::string out;
    char buf[4096];
    while (true) {
        ssize_t n = read(fd, buf, sizeof(buf));
        if (n < 0) {
            if (errno == EINTR) {
                continue;
            }
            break;
        }
        if (n == 0) {
            break;
        }
        out.append(buf, static_cast<size_t>(n));
    }
    return out;
}

bool close_tabix_reader(TabixReader* reader,
                        const std::string& file_name,
                        NativeError* error) {
    if (reader->stream != nullptr) {
        fclose(reader->stream);
        reader->stream = nullptr;
    }
    std::string stderr_text;
    if (reader->stderr_fd >= 0) {
        stderr_text = read_fd_all(reader->stderr_fd);
        close(reader->stderr_fd);
        reader->stderr_fd = -1;
    }
    int status = 0;
    if (reader->pid >= 0) {
        if (waitpid(reader->pid, &status, 0) < 0) {
            error->type_name = "TabixError";
            error->message = "failed waiting for tabix process on " + file_name + ": " + std::string(std::strerror(errno));
            reader->pid = -1;
            return false;
        }
        reader->pid = -1;
    }
    // The reader may stop consuming once the join logic has enough data for the
    // region. In that case tabix can terminate with a broken pipe while still
    // writing the rest of the chromosome, which is expected here.
    if (is_expected_broken_pipe_status(status, stderr_text)) {
        return true;
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        if (!stderr_text.empty() && stderr_text.back() == '\n') {
            stderr_text.pop_back();
        }
        if (stderr_text.empty()) {
            stderr_text = "unknown error";
        }
        if (is_missing_dependency_status(status, stderr_text)) {
            error->type_name = "DependencyError";
            error->message = "Please install tabix or provide tabix path in the appropriate argument";
        } else {
            error->type_name = "TabixError";
            error->message = "tabix read failed for " + file_name + ": " + stderr_text;
        }
        return false;
    }
    return true;
}

bool next_pileup_row(TabixReader* reader, PileupRow* out, bool* has_value, NativeError* error) {
    char* line_ptr = nullptr;
    size_t line_cap = 0;
    ssize_t line_len = getline(&line_ptr, &line_cap, reader->stream);
    if (line_len < 0) {
        free(line_ptr);
        if (feof(reader->stream)) {
            *has_value = false;
            return true;
        }
        error->type_name = "OSError";
        error->message = "failed reading tabix stream: " + std::string(std::strerror(errno));
        return false;
    }
    std::string raw_line(line_ptr, static_cast<size_t>(line_len));
    free(line_ptr);
    if (!parse_pileup_row_text_native(raw_line, out, error)) {
        return false;
    }
    *has_value = true;
    return true;
}

bool open_fasta_reader(const std::string& samtools_bin,
                       const std::string& reference_path,
                       const std::string& region,
                       FastaReader* out,
                       NativeError* error) {
    int stdout_pipe[2] = {-1, -1};
    int stderr_pipe[2] = {-1, -1};
    if (pipe(stdout_pipe) != 0) {
        error->type_name = "OSError";
        error->message = "failed to create samtools faidx stdout pipe: " +
                         std::string(std::strerror(errno));
        return false;
    }
    if (pipe(stderr_pipe) != 0) {
        close(stdout_pipe[0]);
        close(stdout_pipe[1]);
        error->type_name = "OSError";
        error->message = "failed to create samtools faidx stderr pipe: " +
                         std::string(std::strerror(errno));
        return false;
    }

    pid_t pid = fork();
    if (pid < 0) {
        close(stdout_pipe[0]);
        close(stdout_pipe[1]);
        close(stderr_pipe[0]);
        close(stderr_pipe[1]);
        error->type_name = "OSError";
        error->message = "failed to fork samtools faidx: " +
                         std::string(std::strerror(errno));
        return false;
    }

    if (pid == 0) {
        dup2(stdout_pipe[1], STDOUT_FILENO);
        dup2(stderr_pipe[1], STDERR_FILENO);
        close(stdout_pipe[0]);
        close(stdout_pipe[1]);
        close(stderr_pipe[0]);
        close(stderr_pipe[1]);
        execlp(samtools_bin.c_str(),
               samtools_bin.c_str(),
               "faidx",
               reference_path.c_str(),
               region.c_str(),
               static_cast<char*>(nullptr));
        dprintf(STDERR_FILENO, "failed to exec %s: %s\n",
                samtools_bin.c_str(), std::strerror(errno));
        _exit(127);
    }

    close(stdout_pipe[1]);
    close(stderr_pipe[1]);
    FILE* stream = fdopen(stdout_pipe[0], "r");
    if (stream == nullptr) {
        const int saved_errno = errno;
        close(stdout_pipe[0]);
        close(stderr_pipe[0]);
        int status = 0;
        waitpid(pid, &status, 0);
        error->type_name = "OSError";
        error->message = "failed to open samtools faidx stdout stream: " +
                         std::string(std::strerror(saved_errno));
        return false;
    }

    out->pid = pid;
    out->stream = stream;
    out->stderr_fd = stderr_pipe[0];
    out->reference_path = reference_path;
    out->region = region;
    out->position = 0;
    out->current_base = 'N';
    out->header_read = false;
    return true;
}

bool read_fasta_header(FastaReader* reader, NativeError* error) {
    if (reader->header_read) {
        return true;
    }
    char* line_ptr = nullptr;
    size_t line_cap = 0;
    const ssize_t line_len = getline(&line_ptr, &line_cap, reader->stream);
    if (line_len < 0) {
        free(line_ptr);
        error->type_name = "ReferenceConsistencyError";
        error->message = "samtools faidx returned no FASTA record for " +
                         reader->region + " from " + reader->reference_path;
        return false;
    }
    std::string header(line_ptr, static_cast<size_t>(line_len));
    free(line_ptr);
    if (header.empty() || header[0] != '>') {
        error->type_name = "ReferenceConsistencyError";
        error->message = "invalid samtools faidx output for " + reader->region +
                         " from " + reader->reference_path;
        return false;
    }
    size_t token_end = header.find_first_of(" \t\r\n", 1);
    const std::string observed = header.substr(
        1,
        token_end == std::string::npos ? std::string::npos : token_end - 1);
    if (observed != reader->region) {
        error->type_name = "ReferenceConsistencyError";
        error->message = "samtools faidx returned FASTA record " + observed +
                         " while validating " + reader->region + " from " +
                         reader->reference_path;
        return false;
    }
    reader->header_read = true;
    return true;
}

bool fasta_base_at(FastaReader* reader,
                   int target_position,
                   char* base,
                   NativeError* error) {
    if (target_position < 1) {
        error->type_name = "ReferenceConsistencyError";
        error->message = "invalid 1-based pileup position " +
                         std::to_string(target_position) + " for " +
                         reader->region;
        return false;
    }
    if (target_position < reader->position) {
        error->type_name = "ReferenceConsistencyError";
        error->message = "pileup coordinates are not sorted for " +
                         reader->region + ": requested " +
                         std::to_string(target_position) + " after " +
                         std::to_string(reader->position);
        return false;
    }
    if (!read_fasta_header(reader, error)) {
        return false;
    }

    while (reader->position < target_position) {
        const int value = fgetc(reader->stream);
        if (value == EOF) {
            error->type_name = "ReferenceConsistencyError";
            if (ferror(reader->stream)) {
                error->message = "failed reading FASTA " +
                                 reader->reference_path + " for " +
                                 reader->region + ": " +
                                 std::string(std::strerror(errno));
            } else {
                error->message = "FASTA " + reader->reference_path +
                                 " ends before " + reader->region + ":" +
                                 std::to_string(target_position);
            }
            return false;
        }
        const unsigned char ch = static_cast<unsigned char>(value);
        if (std::isspace(ch)) {
            continue;
        }
        if (value == '>') {
            error->type_name = "ReferenceConsistencyError";
            error->message = "FASTA record " + reader->region + " in " +
                             reader->reference_path + " ends before position " +
                             std::to_string(target_position);
            return false;
        }
        reader->current_base = static_cast<char>(std::toupper(ch));
        ++reader->position;
    }
    *base = reader->current_base;
    return true;
}

bool close_fasta_reader(FastaReader* reader, NativeError* error) {
    if (reader->stream != nullptr) {
        fclose(reader->stream);
        reader->stream = nullptr;
    }
    std::string stderr_text;
    if (reader->stderr_fd >= 0) {
        stderr_text = read_fd_all(reader->stderr_fd);
        close(reader->stderr_fd);
        reader->stderr_fd = -1;
    }
    int status = 0;
    if (reader->pid >= 0) {
        if (waitpid(reader->pid, &status, 0) < 0) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "failed waiting for samtools faidx on " +
                             reader->reference_path + ": " +
                             std::string(std::strerror(errno));
            reader->pid = -1;
            return false;
        }
        reader->pid = -1;
    }
    if (is_expected_broken_pipe_status(status, stderr_text)) {
        return true;
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        if (!stderr_text.empty() && stderr_text.back() == '\n') {
            stderr_text.pop_back();
        }
        if (stderr_text.empty()) {
            stderr_text = "unknown error";
        }
        if (is_missing_dependency_status(status, stderr_text)) {
            error->type_name = "DependencyError";
            error->message =
                "Please install samtools or provide its path for FASTA validation";
        } else {
            error->type_name = "ReferenceConsistencyError";
            error->message = "samtools faidx failed for " +
                             reader->reference_path + " region " +
                             reader->region + ": " + stderr_text;
        }
        return false;
    }
    return true;
}

int interval_relation(int position, int start, int end) {
    if (position < start) {
        return -1;
    }
    if (position >= end) {
        return 1;
    }
    return 0;
}

bool write_all(FILE* file,
               const std::string& text,
               NativeError* error,
               const std::string& path,
               PartitionOutputStats* output_stats = nullptr) {
    size_t written = fwrite(text.data(), 1, text.size(), file);
    if (written != text.size()) {
        error->type_name = "OSError";
        error->message = "failed to write output file " + path + ": " + std::strerror(errno);
        return false;
    }
    if (output_stats != nullptr) {
        output_stats->line_count += static_cast<unsigned long long>(
            std::count(text.begin(), text.end(), '\n'));
    }
    return true;
}

std::vector<std::string> unique_strings_preserve_order(const std::vector<std::string>& items) {
    std::set<std::string> seen;
    std::vector<std::string> unique;
    unique.reserve(items.size());
    for (const std::string& item : items) {
        if (!item.empty() && seen.insert(item).second) {
            unique.push_back(item);
        }
    }
    return unique;
}

void filter_auto_regions_native(const std::vector<std::string>& region_names,
                                bool ignore_nonchr_contigs,
                                std::vector<std::string>* kept,
                                std::vector<std::string>* ignored_noncanonical_chr,
                                std::vector<std::string>* ignored_nonchr) {
    kept->clear();
    ignored_noncanonical_chr->clear();
    ignored_nonchr->clear();
    for (const std::string& region : region_names) {
        if (is_noncanonical_chr_label_native(region)) {
            ignored_noncanonical_chr->push_back(region);
        } else if (ignore_nonchr_contigs && !starts_with(region, "chr")) {
            ignored_nonchr->push_back(region);
        } else {
            kept->push_back(region);
        }
    }
}

bool parse_region_specs_checked(const std::vector<std::string>& regions,
                                const std::string& source_label,
                                bool require_chr_prefix,
                                std::vector<ParsedRegion>* out,
                                NativeError* error) {
    std::set<std::string> seen;
    std::vector<std::string> nonprefixed;
    out->clear();
    out->reserve(regions.size());

    for (const std::string& region : regions) {
        if (region.find(':') != std::string::npos) {
            error->type_name = "RegionSpecificationError";
            error->message =
                source_label + " contains coordinate region \"" + region +
                "\". Only whole chromosomes are supported (chr1..chr22, chrX, "
                "chrY, or 1..22, X, Y).";
            return false;
        }

        std::string query = region;
        std::string suffix;
        if (starts_with(query, "chr")) {
            suffix = query.substr(3);
        } else {
            suffix = query;
            if (require_chr_prefix && is_canonical_suffix(suffix)) {
                nonprefixed.push_back(query);
                continue;
            }
        }

        if (!is_canonical_suffix(suffix)) {
            error->type_name = "RegionSpecificationError";
            error->message =
                "Unsupported chromosome label \"" + region + "\" in " +
                source_label + ". Use canonical chromosomes: chr1..chr22, "
                "chrX, chrY (or 1..22, X, Y).";
            return false;
        }

        std::string normalized = "chr" + suffix;
        if (!seen.insert(normalized).second) {
            error->type_name = "RegionSpecificationError";
            error->message =
                "Duplicate chromosome after normalization in " + source_label +
                ": " + normalized;
            return false;
        }
        out->push_back({query, normalized});
    }

    if (!nonprefixed.empty()) {
        error->type_name = "ChromosomeNamingError";
        error->message =
            "Detected non-chr chromosome naming in " + source_label + ": " +
            join_strings(nonprefixed, ", ") + ". This workflow requires "
            "chr-prefixed canonical chromosomes (chr1..chr22, chrX, chrY). "
            "Please regenerate/reheader inputs to chr naming.";
        return false;
    }
    return true;
}

bool resolve_region_selection_checked(const std::vector<ParsedRegion>& normal_regions,
                                      const std::vector<ParsedRegion>& tumor_regions,
                                      const std::string& chromosome_selection,
                                      const std::string& normal_label,
                                      const std::string& tumor_label,
                                      std::vector<ParsedRegion>* resolved,
                                      NativeError* error) {
    std::set<std::string> normal_set;
    std::set<std::string> tumor_set;
    for (const ParsedRegion& region : normal_regions) {
        normal_set.insert(region.chromosome);
    }
    for (const ParsedRegion& region : tumor_regions) {
        tumor_set.insert(region.chromosome);
    }

    resolved->clear();
    if (chromosome_selection == "canonical24") {
        std::vector<std::string> missing;
        std::vector<std::string> missing_normal;
        std::vector<std::string> missing_tumor;
        for (size_t i = 0; i < CANONICAL_AUTOSOME_COUNT; ++i) {
            std::string value(CANONICAL_CHROMOSOMES_NATIVE[i]);
            if (normal_set.find(value) == normal_set.end()) {
                missing_normal.push_back(value);
            }
            if (tumor_set.find(value) == tumor_set.end()) {
                missing_tumor.push_back(value);
            }
        }
        if (!missing_normal.empty()) {
            missing.push_back(normal_label + " missing: " + join_strings(missing_normal, ", "));
        }
        if (!missing_tumor.empty()) {
            missing.push_back(tumor_label + " missing: " + join_strings(missing_tumor, ", "));
        }
        if (!missing.empty()) {
            error->type_name = "ChromosomeSelectionError";
            error->message =
                "chromosome-selection=canonical24 requires chr1..chr22 in "
                "every input; chrX and chrY are optional and selected only "
                "when present in both inputs. " +
                join_strings(missing, " | ");
            return false;
        }
        for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
            std::string value(chromosome);
            if (normal_set.find(value) != normal_set.end() &&
                tumor_set.find(value) != tumor_set.end()) {
                resolved->push_back({value, value});
            }
        }
        return true;
    }

    for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
        std::string value(chromosome);
        if (normal_set.find(value) != normal_set.end() &&
            tumor_set.find(value) != tumor_set.end()) {
            resolved->push_back({value, value});
        }
    }
    if (resolved->empty()) {
        error->type_name = "ChromosomeSelectionError";
        error->message =
            "No canonical chr-prefixed chromosome intersection found across "
            "inputs. normal=" + normal_label + " tumor=" + tumor_label;
        return false;
    }
    return true;
}

void split_lines_nonempty(const std::string& text, std::vector<std::string>* out) {
    out->clear();
    std::istringstream stream(text);
    std::string line;
    while (std::getline(stream, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (!line.empty()) {
            out->push_back(line);
        }
    }
}

std::vector<std::string> sorted_unique_strings(const std::vector<std::string>& items) {
    std::set<std::string> dedup(items.begin(), items.end());
    return std::vector<std::string>(dedup.begin(), dedup.end());
}

std::vector<std::string> canonical_region_names(
        const std::vector<ParsedRegion>& regions) {
    std::set<std::string> present;
    for (const ParsedRegion& region : regions) {
        present.insert(region.chromosome);
    }

    std::vector<std::string> ordered;
    for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
        if (present.find(chromosome) != present.end()) {
            ordered.emplace_back(chromosome);
        }
    }
    return ordered;
}

std::vector<std::string> missing_canonical_chromosomes(
        const std::vector<std::string>& present) {
    std::set<std::string> present_set(present.begin(), present.end());
    std::vector<std::string> missing;
    for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
        if (present_set.find(chromosome) == present_set.end()) {
            missing.emplace_back(chromosome);
        }
    }
    return missing;
}

bool validate_run_config(const RunMpile2SeqzConfig& config, NativeError* error) {
    if (config.normal_path.empty()) {
        error->type_name = "OutputConfigurationError";
        error->message = "missing normal pileup path";
        return false;
    }
    if (config.tumor_path.empty()) {
        error->type_name = "OutputConfigurationError";
        error->message = "missing tumor pileup path";
        return false;
    }
    if (config.reference_path.empty()) {
        error->type_name = "OutputConfigurationError";
        error->message = "missing reference FASTA path";
        return false;
    }
    if (config.samtools_bin.empty()) {
        error->type_name = "OutputConfigurationError";
        error->message = "missing samtools path for FASTA validation";
        return false;
    }
    if (config.out_prefix.empty()) {
        error->type_name = "OutputConfigurationError";
        error->message = "missing output prefix";
        return false;
    }
    if (config.nproc < 1) {
        error->type_name = "OutputConfigurationError";
        error->message = "nproc must be >= 1";
        return false;
    }
    if (config.window < 1 || config.gc_window < 1) {
        error->type_name = "OutputConfigurationError";
        error->message = "window and gc_window must be >= 1";
        return false;
    }
    if (config.chromosome_selection != "intersection" &&
        config.chromosome_selection != "canonical24") {
        error->type_name = "OutputConfigurationError";
        error->message = "unsupported chromosome_selection: " + config.chromosome_selection;
        return false;
    }
    if (config.reference_profile != "none" &&
        config.reference_profile != "grch38") {
        error->type_name = "OutputConfigurationError";
        error->message = "unsupported reference_profile: " +
                         config.reference_profile;
        return false;
    }
    return true;
}

bool list_tabix_chromosomes_checked(const std::string& tabix_bin,
                                    const std::string& file_name,
                                    std::vector<std::string>* out,
                                    NativeError* error) {
    CommandResult result;
    if (!run_tabix_command_native(
            tabix_bin,
            {"-l"},
            file_name,
            "list",
            true,
            &result,
            error)) {
        return false;
    }
    split_lines_nonempty(result.stdout_text, out);
    return true;
}

bool validate_reference_index_checked(
        const RunMpile2SeqzConfig& config,
        const std::vector<ParsedRegion>& regions,
        NativeError* error) {
    const std::string fai_path = config.reference_path + ".fai";
    std::ifstream input(fai_path);
    if (!input.is_open()) {
        error->type_name = "ReferenceConsistencyError";
        error->message = "reference FASTA index not found or unreadable: " +
                         fai_path;
        return false;
    }

    std::unordered_map<std::string, unsigned long long> lengths;
    std::string line;
    size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> fields = split_tabs(line);
        if (fields.size() < 2 || fields[0].empty()) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "malformed FASTA index record at " + fai_path +
                             ":" + std::to_string(line_number);
            return false;
        }
        unsigned long long length = 0;
        try {
            size_t consumed = 0;
            length = std::stoull(fields[1], &consumed);
            if (consumed != fields[1].size() || length == 0) {
                throw std::invalid_argument("invalid length");
            }
        } catch (const std::exception&) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "invalid contig length in FASTA index at " +
                             fai_path + ":" + std::to_string(line_number) +
                             ": " + fields[1];
            return false;
        }
        if (!lengths.emplace(fields[0], length).second) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "duplicate contig in FASTA index " + fai_path +
                             ": " + fields[0];
            return false;
        }
    }
    if (!input.eof()) {
        error->type_name = "ReferenceConsistencyError";
        error->message = "failed reading FASTA index: " + fai_path;
        return false;
    }

    for (const ParsedRegion& region : regions) {
        const auto found = lengths.find(region.query);
        if (found == lengths.end()) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "selected pileup chromosome " + region.query +
                             " is absent from FASTA index " + fai_path;
            return false;
        }
        if (config.reference_profile != "grch38") {
            continue;
        }
        if (region.query != region.chromosome ||
            !starts_with(region.query, "chr")) {
            error->type_name = "ReferenceConsistencyError";
            error->message =
                "reference_profile=grch38 requires chr-prefixed canonical "
                "contigs; selected " + region.query;
            return false;
        }
        size_t canonical_index = CANONICAL_CHROMOSOMES_NATIVE.size();
        for (size_t i = 0; i < CANONICAL_CHROMOSOMES_NATIVE.size(); ++i) {
            if (region.chromosome == CANONICAL_CHROMOSOMES_NATIVE[i]) {
                canonical_index = i;
                break;
            }
        }
        if (canonical_index == CANONICAL_CHROMOSOMES_NATIVE.size()) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "unsupported GRCh38 canonical contig: " +
                             region.chromosome;
            return false;
        }
        const unsigned long long expected =
            GRCH38_CANONICAL_LENGTHS[canonical_index];
        if (found->second != expected) {
            error->type_name = "ReferenceConsistencyError";
            error->message =
                "GRCh38 contig length mismatch for " + region.query +
                " in " + fai_path + ": expected " +
                std::to_string(expected) + ", observed " +
                std::to_string(found->second) +
                ". Supported profiles are GRCh38 primary chromosomes "
                "shared by patch releases p0 through p14.";
            return false;
        }
    }
    return true;
}

bool validate_region_reference_consistency_checked(
        const RunMpile2SeqzConfig& config,
        const ParsedRegion& region,
        NativeError* error) {
    TabixReader normal_reader;
    TabixReader tumor_reader;
    FastaReader fasta_reader;

    auto close_after_error = [&]() {
        NativeError ignored;
        if (normal_reader.stream != nullptr || normal_reader.pid >= 0) {
            close_tabix_reader(&normal_reader, config.normal_path, &ignored);
        }
        if (tumor_reader.stream != nullptr || tumor_reader.pid >= 0) {
            close_tabix_reader(&tumor_reader, config.tumor_path, &ignored);
        }
        if (fasta_reader.stream != nullptr || fasta_reader.pid >= 0) {
            close_fasta_reader(&fasta_reader, &ignored);
        }
    };

    if (!open_tabix_reader(
            config.tabix_bin, config.normal_path, region.query,
            &normal_reader, error) ||
        !open_tabix_reader(
            config.tabix_bin, config.tumor_path, region.query,
            &tumor_reader, error) ||
        !open_fasta_reader(
            config.samtools_bin, config.reference_path, region.query,
            &fasta_reader, error)) {
        close_after_error();
        return false;
    }

    PileupRow normal_row;
    PileupRow tumor_row;
    bool has_normal = false;
    bool has_tumor = false;
    if (!next_pileup_row(&normal_reader, &normal_row, &has_normal, error) ||
        !next_pileup_row(&tumor_reader, &tumor_row, &has_tumor, error)) {
        close_after_error();
        return false;
    }

    while (has_normal && has_tumor) {
        if (normal_row.chromosome != region.query) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "normal pileup query for " + region.query +
                             " returned chromosome " +
                             normal_row.chromosome + " from " +
                             config.normal_path;
            close_after_error();
            return false;
        }
        if (tumor_row.chromosome != region.query) {
            error->type_name = "ReferenceConsistencyError";
            error->message = "tumor pileup query for " + region.query +
                             " returned chromosome " +
                             tumor_row.chromosome + " from " +
                             config.tumor_path;
            close_after_error();
            return false;
        }

        if (normal_row.position < tumor_row.position) {
            if (!next_pileup_row(
                    &normal_reader, &normal_row, &has_normal, error)) {
                close_after_error();
                return false;
            }
            continue;
        }
        if (tumor_row.position < normal_row.position) {
            if (!next_pileup_row(
                    &tumor_reader, &tumor_row, &has_tumor, error)) {
                close_after_error();
                return false;
            }
            continue;
        }

        const std::string locus =
            region.query + ":" + std::to_string(normal_row.position);
        if (normal_row.ref != tumor_row.ref) {
            error->type_name = "ReferenceConsistencyError";
            error->message =
                "normal/tumor reference-base mismatch at " + locus + ": " +
                config.normal_path + "=" + std::string(1, normal_row.ref) +
                ", " + config.tumor_path + "=" +
                std::string(1, tumor_row.ref);
            close_after_error();
            return false;
        }

        char fasta_base = 'N';
        if (!fasta_base_at(
                &fasta_reader, normal_row.position, &fasta_base, error)) {
            close_after_error();
            return false;
        }
        if (normal_row.ref != fasta_base) {
            error->type_name = "ReferenceConsistencyError";
            error->message =
                "pileup/FASTA reference-base mismatch at " + locus +
                ": pileups=" + std::string(1, normal_row.ref) +
                ", FASTA " + config.reference_path + "=" +
                std::string(1, fasta_base);
            close_after_error();
            return false;
        }

        if (!next_pileup_row(
                &normal_reader, &normal_row, &has_normal, error) ||
            !next_pileup_row(
                &tumor_reader, &tumor_row, &has_tumor, error)) {
            close_after_error();
            return false;
        }
    }

    if (!close_tabix_reader(&normal_reader, config.normal_path, error)) {
        NativeError ignored;
        close_tabix_reader(&tumor_reader, config.tumor_path, &ignored);
        close_fasta_reader(&fasta_reader, &ignored);
        return false;
    }
    if (!close_tabix_reader(&tumor_reader, config.tumor_path, error)) {
        NativeError ignored;
        close_fasta_reader(&fasta_reader, &ignored);
        return false;
    }
    return close_fasta_reader(&fasta_reader, error);
}

bool validate_reference_consistency_checked(
        const RunMpile2SeqzConfig& config,
        const std::vector<ParsedRegion>& regions,
        NativeError* error) {
    if (!validate_reference_index_checked(config, regions, error)) {
        return false;
    }
    if (regions.empty()) {
        return true;
    }

    const int worker_count = std::max(
        1,
        std::min(config.nproc, static_cast<int>(regions.size())));
    std::atomic<size_t> next_index(0);
    std::atomic<bool> failed(false);
    std::mutex error_mutex;
    NativeError first_error;

    auto worker = [&]() {
        while (!failed.load()) {
            const size_t region_index = next_index.fetch_add(1);
            if (region_index >= regions.size()) {
                return;
            }
            NativeError task_error;
            if (!validate_region_reference_consistency_checked(
                    config, regions[region_index], &task_error)) {
                std::lock_guard<std::mutex> lock(error_mutex);
                if (!failed.exchange(true)) {
                    first_error = task_error;
                }
                return;
            }
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(worker_count));
    for (int i = 0; i < worker_count; ++i) {
        threads.emplace_back(worker);
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    if (failed.load()) {
        *error = first_error;
        return false;
    }
    return true;
}

bool build_gc_windows_checked(const std::string& reference_path,
                              int window,
                              const std::vector<ParsedRegion>& regions,
                              std::vector<GCData>* gc_windows,
                              NativeError* error) {
    std::vector<std::string> needed;
    needed.reserve(regions.size());
    for (const ParsedRegion& region : regions) {
        needed.push_back(region.query);
    }

    gc_windows->assign(needed.size(), GCData{});
    for (size_t i = 0; i < needed.size(); ++i) {
        (*gc_windows)[i].chromosome = needed[i];
    }

    gzFile fasta = gzopen(reference_path.c_str(), "rb");
    if (fasta == nullptr) {
        error->type_name = "OSError";
        error->message = "failed to open FASTA: " + reference_path;
        return false;
    }

    std::string chrom;
    int start = 1;
    std::string buffer;
    std::string raw_line;
    while (gz_getline(fasta, &raw_line)) {
        std::string line = strip_trailing_newline(raw_line);
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (line[0] == '>') {
            if (!flush_gc_windows(chrom, &start, &buffer, window, needed, gc_windows)) {
                gzclose(fasta);
                error->type_name = "RuntimeError";
                error->message = "failed building GC windows";
                return false;
            }
            size_t header_end = line.find_first_of(" \t", 1);
            chrom = line.substr(1, header_end == std::string::npos
                                   ? std::string::npos
                                   : header_end - 1);
            start = 1;
            buffer.clear();
            continue;
        }
        for (char& ch : line) {
            ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        }
        buffer += line;
        if (!flush_gc_windows(chrom, &start, &buffer, window, needed, gc_windows)) {
            gzclose(fasta);
            error->type_name = "RuntimeError";
            error->message = "failed building GC windows";
            return false;
        }
    }
    gzclose(fasta);

    std::vector<std::string> missing;
    for (const GCData& gc_data : *gc_windows) {
        if (gc_data.starts.empty()) {
            missing.push_back(gc_data.chromosome);
        }
    }
    if (!missing.empty()) {
        std::sort(missing.begin(), missing.end());
        error->type_name = "GCWindowError";
        error->message =
            "Missing GC windows for chromosomes from FASTA: " +
            join_strings(missing, ", ");
        return false;
    }
    return true;
}

bool cleanup_partition_outputs_checked(const std::string& prefix,
                                       NativeError* error) {
    std::string out_dir = dirname_of(prefix);
    std::set<std::string> final_names;
    for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
        final_names.insert(basename_of(prefix) + "_" + chromosome);
    }

    auto is_owned_temp = [&final_names](const std::string& name) {
        for (const std::string& final_name : final_names) {
            const std::string temp_prefix = final_name + ".tmp.";
            if (name.compare(0, temp_prefix.size(), temp_prefix) != 0) {
                continue;
            }
            const std::string suffix = name.substr(temp_prefix.size());
            const size_t dot = suffix.find('.');
            if (dot == std::string::npos || dot == 0 || dot + 1 >= suffix.size() ||
                suffix.find('.', dot + 1) != std::string::npos) {
                return false;
            }
            return std::all_of(suffix.begin(), suffix.begin() + dot, [](char ch) {
                       return std::isdigit(static_cast<unsigned char>(ch)) != 0;
                   }) &&
                   std::all_of(suffix.begin() + dot + 1, suffix.end(), [](char ch) {
                       return std::isdigit(static_cast<unsigned char>(ch)) != 0;
                   });
        }
        return false;
    };

    struct stat out_dir_stat;
    if (stat(out_dir.c_str(), &out_dir_stat) != 0) {
        if (errno == ENOENT) {
            return true;
        }
        error->type_name = "OSError";
        error->message = "failed to stat output directory " + out_dir + ": " + std::strerror(errno);
        return false;
    }
    if (!S_ISDIR(out_dir_stat.st_mode)) {
        return true;
    }

    DIR* dir = opendir(out_dir.c_str());
    if (dir == nullptr) {
        error->type_name = "OSError";
        error->message = "failed to open output directory " + out_dir + ": " + std::strerror(errno);
        return false;
    }

    errno = 0;
    while (true) {
        struct dirent* entry = readdir(dir);
        if (entry == nullptr) {
            if (errno != 0) {
                error->type_name = "OSError";
                error->message = "failed reading output directory " + out_dir + ": " + std::strerror(errno);
                closedir(dir);
                return false;
            }
            break;
        }

        std::string name(entry->d_name);
        if (final_names.find(name) == final_names.end() && !is_owned_temp(name)) {
            continue;
        }

        std::string path = out_dir;
        if (!path.empty() && path.back() != '/') {
            path.push_back('/');
        }
        path += name;

        if (unlink(path.c_str()) != 0 && errno != ENOENT) {
            error->type_name = "OSError";
            error->message = "failed to remove partition file " + path + ": " + std::strerror(errno);
            closedir(dir);
            return false;
        }
    }

    closedir(dir);
    return true;
}

bool build_region_tasks_checked(const RunMpile2SeqzConfig& config,
                                const std::vector<ParsedRegion>& regions,
                                const std::vector<GCData>& gc_windows,
                                std::vector<RegionTask>* tasks,
                                NativeError* error) {
    std::unordered_map<std::string, size_t> gc_index;
    for (size_t i = 0; i < gc_windows.size(); ++i) {
        gc_index[gc_windows[i].chromosome] = i;
    }

    tasks->clear();
    tasks->reserve(regions.size());
    for (const ParsedRegion& region : regions) {
        auto gc_it = gc_index.find(region.query);
        if (gc_it == gc_index.end()) {
            error->type_name = "GCWindowError";
            error->message = "Missing GC windows for chromosome from FASTA: " + region.query;
            return false;
        }

        RegionTask task{};
        task.normal_path = config.normal_path;
        task.tumor_path = config.tumor_path;
        task.tabix_bin = config.tabix_bin;
        task.region_query = region.query;
        task.region_chromosome = region.chromosome;
        task.out_path = config.out_prefix + "_" + region.chromosome;
        task.gc_data = gc_windows[gc_it->second];
        task.depth_sum = config.depth_sum;
        task.qlimit = config.qlimit;
        task.hom_t = config.hom_t;
        task.het_t = config.het_t;
        task.het_f = config.het_f;
        task.window = config.window;
        task.gc_window = config.gc_window;
        tasks->push_back(task);
    }
    return true;
}

bool run_region_tasks_checked(const std::vector<RegionTask>& tasks,
                              int nproc,
                              std::vector<PartitionOutputStats>* output_stats,
                              NativeError* error) {
    if (output_stats != nullptr) {
        output_stats->assign(tasks.size(), PartitionOutputStats{});
    }
    if (tasks.empty()) {
        return true;
    }

    int worker_count = std::max(1, std::min(nproc, static_cast<int>(tasks.size())));
    std::atomic<size_t> next_idx(0);
    std::atomic<bool> failed(false);
    std::mutex error_mutex;
    NativeError first_error;

    auto worker = [&]() {
        while (true) {
            if (failed.load()) {
                return;
            }
            size_t task_idx = next_idx.fetch_add(1);
            if (task_idx >= tasks.size()) {
                return;
            }
            NativeError task_error;
            PartitionOutputStats task_stats;
            if (!process_region_task(
                    tasks[task_idx], &task_stats, &task_error)) {
                std::lock_guard<std::mutex> lock(error_mutex);
                if (!failed.exchange(true)) {
                    first_error = task_error;
                }
                return;
            }
            if (output_stats != nullptr) {
                (*output_stats)[task_idx] = task_stats;
            }
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(worker_count));
    for (int i = 0; i < worker_count; ++i) {
        threads.emplace_back(worker);
    }
    for (std::thread& thread : threads) {
        thread.join();
    }

    if (failed.load()) {
        *error = first_error;
        return false;
    }
    return true;
}

bool prepare_parallel_prerequisites_checked(const std::string& tabix_bin,
                                            const std::vector<std::string>& raw_files,
                                            int nproc,
                                            NativeError* error) {
    std::vector<std::string> files = unique_strings_preserve_order(raw_files);
    if (files.empty()) {
        return true;
    }

    int worker_count = nproc > 0 ? nproc : static_cast<int>(files.size());
    worker_count = std::max(1, std::min(worker_count, static_cast<int>(files.size())));

    std::atomic<size_t> next_idx(0);
    std::atomic<bool> failed(false);
    std::mutex error_mutex;
    NativeError first_error;

    auto worker = [&]() {
        while (true) {
            if (failed.load()) {
                return;
            }
            size_t file_idx = next_idx.fetch_add(1);
            if (file_idx >= files.size()) {
                return;
            }
            CommandResult result;
            NativeError task_error;
            if (!run_tabix_command_native(
                    tabix_bin,
                    {"-f", "-s", "1", "-b", "2", "-e", "2"},
                    files[file_idx],
                    "index",
                    false,
                    &result,
                    &task_error)) {
                std::lock_guard<std::mutex> lock(error_mutex);
                if (!failed.exchange(true)) {
                    first_error = task_error;
                }
                return;
            }
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(worker_count));
    for (int i = 0; i < worker_count; ++i) {
        threads.emplace_back(worker);
    }
    for (std::thread& thread : threads) {
        thread.join();
    }

    if (failed.load()) {
        *error = first_error;
        return false;
    }
    return true;
}

bool resolve_regions_for_parallel_checked(const RunMpile2SeqzConfig& config,
                                          std::vector<ParsedRegion>* regions,
                                          RunMpile2SeqzResult* selection_result,
                                          NativeLogger* logger,
                                          NativeError* error) {
    if (!config.explicit_regions.empty()) {
        if (!parse_region_specs_checked(
            config.explicit_regions,
            "--chromosome",
            false,
            regions,
            error)) {
            return false;
        }
        selection_result->selection_mode = "explicit";
        selection_result->selected_chromosomes = canonical_region_names(*regions);
        logger->info(
            "Explicit chromosome selection resolved " +
            std::to_string(selection_result->selected_chromosomes.size()) +
            " partition(s): " +
            join_strings(selection_result->selected_chromosomes, ", "));
        return true;
    }

    std::vector<std::string> normal_region_names;
    std::vector<std::string> tumor_region_names;
    if (!list_tabix_chromosomes_checked(
            config.tabix_bin, config.normal_path, &normal_region_names, error) ||
        !list_tabix_chromosomes_checked(
            config.tabix_bin, config.tumor_path, &tumor_region_names, error)) {
        return false;
    }

    std::vector<std::string> kept_normal;
    std::vector<std::string> kept_tumor;
    std::vector<std::string> ignored_noncanonical_chr;
    std::vector<std::string> ignored_nonchr;
    filter_auto_regions_native(
        normal_region_names,
        config.ignore_nonchr_contigs,
        &kept_normal,
        &ignored_noncanonical_chr,
        &ignored_nonchr);
    if (!ignored_noncanonical_chr.empty()) {
        logger->warning(
            "Ignoring noncanonical chr-prefixed contigs in " + config.normal_path +
            " during automatic chromosome selection: " +
            join_strings(sorted_unique_strings(ignored_noncanonical_chr), ", "));
    }
    if (!ignored_nonchr.empty()) {
        logger->warning(
            "Ignoring non-chr contigs in " + config.normal_path +
            " during automatic chromosome selection because --ignore-nonchr-contigs is set: " +
            join_strings(sorted_unique_strings(ignored_nonchr), ", "));
    }

    std::vector<std::string> tumor_ignored_noncanonical_chr;
    std::vector<std::string> tumor_ignored_nonchr;
    filter_auto_regions_native(
        tumor_region_names,
        config.ignore_nonchr_contigs,
        &kept_tumor,
        &tumor_ignored_noncanonical_chr,
        &tumor_ignored_nonchr);
    if (!tumor_ignored_noncanonical_chr.empty()) {
        logger->warning(
            "Ignoring noncanonical chr-prefixed contigs in " + config.tumor_path +
            " during automatic chromosome selection: " +
            join_strings(sorted_unique_strings(tumor_ignored_noncanonical_chr), ", "));
    }
    if (!tumor_ignored_nonchr.empty()) {
        logger->warning(
            "Ignoring non-chr contigs in " + config.tumor_path +
            " during automatic chromosome selection because --ignore-nonchr-contigs is set: " +
            join_strings(sorted_unique_strings(tumor_ignored_nonchr), ", "));
    }

    std::vector<ParsedRegion> normal_regions;
    std::vector<ParsedRegion> tumor_regions;
    if (!parse_region_specs_checked(
            kept_normal, config.normal_path, true, &normal_regions, error) ||
        !parse_region_specs_checked(
            kept_tumor, config.tumor_path, true, &tumor_regions, error)) {
        return false;
    }

    if (!resolve_region_selection_checked(
        normal_regions,
        tumor_regions,
        config.chromosome_selection,
        config.normal_path,
        config.tumor_path,
        regions,
        error)) {
        return false;
    }

    selection_result->selection_mode = config.chromosome_selection;
    selection_result->selected_chromosomes = canonical_region_names(*regions);
    selection_result->normal_chromosomes = canonical_region_names(normal_regions);
    selection_result->tumor_chromosomes = canonical_region_names(tumor_regions);
    selection_result->ignored_normal_contigs = ignored_noncanonical_chr;
    selection_result->ignored_normal_contigs.insert(
        selection_result->ignored_normal_contigs.end(),
        ignored_nonchr.begin(),
        ignored_nonchr.end());
    selection_result->ignored_normal_contigs =
        sorted_unique_strings(selection_result->ignored_normal_contigs);
    selection_result->ignored_tumor_contigs = tumor_ignored_noncanonical_chr;
    selection_result->ignored_tumor_contigs.insert(
        selection_result->ignored_tumor_contigs.end(),
        tumor_ignored_nonchr.begin(),
        tumor_ignored_nonchr.end());
    selection_result->ignored_tumor_contigs =
        sorted_unique_strings(selection_result->ignored_tumor_contigs);

    logger->info(
        "Chromosome selection resolved " +
        std::to_string(selection_result->selected_chromosomes.size()) +
        " partition(s): " +
        join_strings(selection_result->selected_chromosomes, ", "));

    if ((config.chromosome_selection == "intersection" ||
         config.chromosome_selection == "canonical24") &&
        selection_result->selected_chromosomes.size() <
            CANONICAL_CHROMOSOMES_NATIVE.size()) {
        std::vector<std::string> details;
        const std::vector<std::string> missing_normal =
            missing_canonical_chromosomes(selection_result->normal_chromosomes);
        const std::vector<std::string> missing_tumor =
            missing_canonical_chromosomes(selection_result->tumor_chromosomes);
        if (!missing_normal.empty()) {
            details.push_back(
                "absent from normal: " + join_strings(missing_normal, ", "));
        }
        if (!missing_tumor.empty()) {
            details.push_back(
                "absent from tumor: " + join_strings(missing_tumor, ", "));
        }
        const std::string policy = config.chromosome_selection == "canonical24"
            ? "chromosome-selection=canonical24 requires all autosomes but "
              "treats chrX and chrY as optional; selected "
            : "chromosome-selection=intersection selected ";
        logger->warning(
            policy +
            std::to_string(selection_result->selected_chromosomes.size()) +
            " of 24 canonical chromosomes (" +
            join_strings(selection_result->selected_chromosomes, ", ") + "). " +
            join_strings(details, " | "));
    }
    return true;
}

bool run_mpile2seqz_binning_checked(const RunMpile2SeqzConfig& config,
                                    RunMpile2SeqzResult* result,
                                    NativeLogger* logger,
                                    NativeError* error) {
    if (result != nullptr) {
        *result = RunMpile2SeqzResult{};
    }
    if (!validate_run_config(config, error)) {
        return false;
    }
    logger->info("Start mpile2seqz_binning");
    if (config.out_prefix == "-") {
        error->type_name = "OutputConfigurationError";
        error->message =
            "mpile2seqz_binning requires --output prefix; STDOUT is not "
            "supported when emitting per-chromosome files.";
        return false;
    }

    logger->info("Indexing prerequisite pileup inputs");
    if (!prepare_parallel_prerequisites_checked(
            config.tabix_bin,
            {config.normal_path, config.tumor_path},
            2,
            error)) {
        return false;
    }

    std::vector<ParsedRegion> regions;
    RunMpile2SeqzResult selection_result;
    logger->info("Resolving chromosome regions");
    if (!resolve_regions_for_parallel_checked(
            config, &regions, &selection_result, logger, error)) {
        return false;
    }

    logger->info("Validating normal, tumor, and FASTA reference consistency");
    if (!validate_reference_consistency_checked(config, regions, error)) {
        return false;
    }

    std::vector<GCData> gc_windows;
    logger->info("Building GC windows");
    if (!build_gc_windows_checked(
            config.reference_path, config.gc_window, regions, &gc_windows, error)) {
        return false;
    }

    logger->info("Cleaning stale partition outputs");
    if (!cleanup_partition_outputs_checked(config.out_prefix, error)) {
        return false;
    }

    std::vector<RegionTask> tasks;
    logger->info("Preparing chromosome worker tasks");
    if (!build_region_tasks_checked(config, regions, gc_windows, &tasks, error)) {
        return false;
    }
    logger->info("Running chromosome workers");
    std::vector<PartitionOutputStats> output_stats;
    if (!run_region_tasks_checked(tasks, config.nproc, &output_stats, error)) {
        return false;
    }
    selection_result.partition_data_rows.reserve(output_stats.size());
    selection_result.partition_byte_sizes.reserve(output_stats.size());
    for (const PartitionOutputStats& stats : output_stats) {
        selection_result.partition_data_rows.push_back(
            stats.line_count > 0 ? stats.line_count - 1 : 0);
        selection_result.partition_byte_sizes.push_back(stats.byte_size);
    }
    if (result != nullptr) {
        *result = selection_result;
    }
    return true;
}

int index_of_query(const std::vector<std::string>& queries,
                   const std::string& chromosome) {
    for (size_t i = 0; i < queries.size(); ++i) {
        if (queries[i] == chromosome) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

double gc_percent_for_base(const std::string& chunk, char base) {
    int count = 0;
    for (char ch : chunk) {
        if (ch == base) {
            count += 1;
        }
    }
    return 100.0 * static_cast<double>(count) / static_cast<double>(chunk.size());
}

double n_percent(const std::string& chunk) {
    int count = 0;
    for (char ch : chunk) {
        if (ch == 'N') {
            count += 1;
        }
    }
    return 100.0 * static_cast<double>(count) / static_cast<double>(chunk.size());
}

bool flush_gc_windows(const std::string& chrom,
                      int* start,
                      std::string* buffer,
                      int window,
                      const std::vector<std::string>& needed,
                      std::vector<GCData>* gc_windows) {
    while (static_cast<int>(buffer->size()) >= window) {
        std::string chunk = buffer->substr(0, static_cast<size_t>(window));
        if (!chrom.empty()) {
            int idx = index_of_query(needed, chrom);
            if (idx >= 0 && n_percent(chunk) < 50.0) {
                long g_round = 0;
                long c_round = 0;
                if (!round_half_even_to_long(gc_percent_for_base(chunk, 'G'), 0, &g_round) ||
                    !round_half_even_to_long(gc_percent_for_base(chunk, 'C'), 0, &c_round)) {
                    return false;
                }
                (*gc_windows)[static_cast<size_t>(idx)].starts.push_back(*start);
                (*gc_windows)[static_cast<size_t>(idx)].values.push_back(
                    static_cast<int>(g_round + c_round));
            }
        }
        buffer->erase(0, static_cast<size_t>(window));
        *start += window;
    }
    return true;
}

bool gz_getline(gzFile handle, std::string* out) {
    out->clear();
    char buffer[65536];
    while (true) {
        char* res = gzgets(handle, buffer, static_cast<int>(sizeof(buffer)));
        if (res == nullptr) {
            if (out->empty()) {
                return false;
            }
            break;
        }
        out->append(res);
        if (!out->empty() && out->back() == '\n') {
            break;
        }
    }
    return true;
}

std::string dirname_of(const std::string& path) {
    size_t slash = path.find_last_of('/');
    if (slash == std::string::npos) {
        return ".";
    }
    if (slash == 0) {
        return "/";
    }
    return path.substr(0, slash);
}

std::string basename_of(const std::string& path) {
    size_t slash = path.find_last_of('/');
    if (slash == std::string::npos) {
        return path;
    }
    return path.substr(slash + 1);
}

bool starts_with(const std::string& text, const std::string& prefix) {
    return text.compare(0, prefix.size(), prefix) == 0;
}

long long pow10_int(int digits) {
    long long factor = 1;
    for (int i = 0; i < digits; ++i) {
        factor *= 10;
    }
    return factor;
}

bool round_half_even_scaled(double value, int digits, long long* out) {
    long long factor = pow10_int(digits);
    double scaled = value * static_cast<double>(factor);
    bool negative = std::signbit(scaled);
    double abs_scaled = std::fabs(scaled);
    double floored = std::floor(abs_scaled);
    long long lower = static_cast<long long>(floored);
    double fraction = abs_scaled - floored;
    long long rounded_abs = 0;
    if (fraction < 0.5) {
        rounded_abs = lower;
    } else if (fraction > 0.5) {
        rounded_abs = lower + 1;
    } else {
        rounded_abs = (lower % 2 == 0) ? lower : (lower + 1);
    }
    *out = (negative && rounded_abs != 0) ? -rounded_abs : rounded_abs;
    return true;
}

bool round_half_even_to_long(double value, int digits, long* out) {
    long long scaled = 0;
    if (!round_half_even_scaled(value, digits, &scaled)) {
        return false;
    }
    *out = static_cast<long>(scaled / pow10_int(digits));
    return true;
}

std::string format_scaled_fixed(long long scaled_value, int digits) {
    unsigned long long factor = static_cast<unsigned long long>(pow10_int(digits));
    bool negative = scaled_value < 0;
    unsigned long long abs_scaled = static_cast<unsigned long long>(
        negative ? -scaled_value : scaled_value);
    unsigned long long whole = abs_scaled / factor;
    unsigned long long fraction = abs_scaled % factor;

    std::string out = negative ? "-" : "";
    out += std::to_string(whole);
    if (digits == 0) {
        return out;
    }
    out.push_back('.');
    std::string fraction_text = std::to_string(fraction);
    if (fraction_text.size() < static_cast<size_t>(digits)) {
        out.append(static_cast<size_t>(digits) - fraction_text.size(), '0');
    }
    out += fraction_text;
    return out;
}

bool round_decimal_text(const std::string& decimal_text,
                        int digits,
                        std::string* out) {
    bool negative = !decimal_text.empty() && decimal_text[0] == '-';
    size_t start = negative ? 1 : 0;
    size_t dot = decimal_text.find('.', start);
    std::string whole = dot == std::string::npos
        ? decimal_text.substr(start)
        : decimal_text.substr(start, dot - start);
    std::string fraction = dot == std::string::npos
        ? std::string()
        : decimal_text.substr(dot + 1);
    if (whole.empty()) {
        whole = "0";
    }

    if (fraction.size() < static_cast<size_t>(digits + 1)) {
        fraction.append(static_cast<size_t>(digits + 1) - fraction.size(), '0');
    }

    bool round_up = false;
    char next_digit = fraction.size() > static_cast<size_t>(digits)
        ? fraction[static_cast<size_t>(digits)]
        : '0';
    if (next_digit > '5') {
        round_up = true;
    } else if (next_digit == '5') {
        bool has_nonzero_tail = false;
        for (size_t i = static_cast<size_t>(digits + 1); i < fraction.size(); ++i) {
            if (fraction[i] != '0') {
                has_nonzero_tail = true;
                break;
            }
        }
        char previous_digit = digits == 0
            ? whole.back()
            : fraction[static_cast<size_t>(digits - 1)];
        round_up = has_nonzero_tail || ((previous_digit - '0') % 2 != 0);
    }

    std::string kept_fraction = fraction.substr(0, static_cast<size_t>(digits));
    if (round_up) {
        if (digits == 0) {
            int carry_idx = static_cast<int>(whole.size()) - 1;
            while (carry_idx >= 0 && whole[static_cast<size_t>(carry_idx)] == '9') {
                whole[static_cast<size_t>(carry_idx)] = '0';
                carry_idx -= 1;
            }
            if (carry_idx >= 0) {
                whole[static_cast<size_t>(carry_idx)] += 1;
            } else {
                whole.insert(whole.begin(), '1');
            }
        } else {
            int carry_idx = static_cast<int>(kept_fraction.size()) - 1;
            while (carry_idx >= 0 &&
                   kept_fraction[static_cast<size_t>(carry_idx)] == '9') {
                kept_fraction[static_cast<size_t>(carry_idx)] = '0';
                carry_idx -= 1;
            }
            if (carry_idx >= 0) {
                kept_fraction[static_cast<size_t>(carry_idx)] += 1;
            } else {
                kept_fraction.assign(static_cast<size_t>(digits), '0');
                int whole_idx = static_cast<int>(whole.size()) - 1;
                while (whole_idx >= 0 && whole[static_cast<size_t>(whole_idx)] == '9') {
                    whole[static_cast<size_t>(whole_idx)] = '0';
                    whole_idx -= 1;
                }
                if (whole_idx >= 0) {
                    whole[static_cast<size_t>(whole_idx)] += 1;
                } else {
                    whole.insert(whole.begin(), '1');
                }
            }
        }
    }

    *out = negative ? "-" : "";
    *out += whole;
    if (digits > 0) {
        out->push_back('.');
        *out += kept_fraction;
    }
    return true;
}

bool format_with_fixed_precision_native(double value,
                                        int digits,
                                        bool trim_trailing_zeros,
                                        std::string* out) {
    char format[16];
    char buffer[128];
    if (std::snprintf(format, sizeof(format), "%%.%df", digits) < 0 ||
        std::snprintf(buffer, sizeof(buffer), format, value) < 0) {
        return false;
    }
    *out = buffer;
    if (digits == 0) {
        *out += ".0";
        return true;
    }
    if (!trim_trailing_zeros) {
        return true;
    }
    while (!out->empty() && out->back() == '0') {
        out->pop_back();
    }
    if (!out->empty() && out->back() == '.') {
        out->push_back('0');
    }
    return true;
}

bool rounded_to_string_native(double value, int digits, std::string* out) {
    // Match the Python reference by rounding the binary float directly with
    // fixed-precision formatting, then trimming trailing zeros like str(round()).
    return format_with_fixed_precision_native(
        value, digits, true, out);
}

bool format_fixed_3_native(double value, std::string* out) {
    return format_with_fixed_precision_native(value, 3, false, out);
}

bool base_plus_rounded_native(char base, double value, std::string* out) {
    std::string rounded;
    if (!rounded_to_string_native(value, 3, &rounded)) {
        return false;
    }
    out->clear();
    out->push_back(base);
    *out += rounded;
    return true;
}

bool ensure_directory_exists(const std::string& dir_path, NativeError* error) {
    if (dir_path.empty() || dir_path == ".") {
        return true;
    }

    struct stat st;
    if (stat(dir_path.c_str(), &st) == 0) {
        if (S_ISDIR(st.st_mode)) {
            return true;
        }
        error->type_name = "OSError";
        error->message = "output directory path exists but is not a directory: " + dir_path;
        return false;
    }
    if (errno != ENOENT) {
        error->type_name = "OSError";
        error->message = "failed to stat output directory " + dir_path + ": " + std::strerror(errno);
        return false;
    }

    std::string current;
    if (!dir_path.empty() && dir_path[0] == '/') {
        current = "/";
    }

    size_t start = current.empty() ? 0 : 1;
    while (start <= dir_path.size()) {
        size_t slash = dir_path.find('/', start);
        std::string part = slash == std::string::npos
            ? dir_path.substr(start)
            : dir_path.substr(start, slash - start);
        if (!part.empty()) {
            if (!current.empty() && current.back() != '/') {
                current.push_back('/');
            }
            current += part;
            if (mkdir(current.c_str(), 0777) != 0 && errno != EEXIST) {
                error->type_name = "OSError";
                error->message = "failed to create output directory " + current + ": " + std::strerror(errno);
                return false;
            }
        }
        if (slash == std::string::npos) {
            break;
        }
        start = slash + 1;
    }
    return true;
}

std::string join_strings(const std::vector<std::string>& items,
                         const std::string& sep) {
    std::string out;
    for (size_t i = 0; i < items.size(); ++i) {
        if (i != 0) {
            out += sep;
        }
        out += items[i];
    }
    return out;
}

bool row_is_variant(const BinnedRow& row) {
    return row.genotype == "het" || row.alleles_tumor != ".";
}

void append_row(BinnedWindowState* state, const BinnedRow& row) {
    if (state->is_empty()) {
        state->chromosome = row.chromosome;
        state->start = row.position;
    }
    state->depth_normal_sum += row.depth_normal;
    state->depth_tumor_sum += row.depth_tumor;
    state->depth_ratio_sum += row.depth_ratio;
    state->gc_sum += row.gc;
    state->row_count += 1;
}

bool should_start_new_window(const BinnedWindowState& state,
                             const BinnedRow& row,
                             int window) {
    if (state.is_empty()) {
        return false;
    }
    if (row.chromosome != state.chromosome) {
        return true;
    }
    return (row.position - state.start) > window;
}

bool format_window_text_native(
    const BinnedWindowState& state,
    const std::vector<std::string>& buffered_variant_lines,
    std::string* out,
    NativeError* error) {
    long avg_gc = 0;
    long avg_normal = 0;
    long avg_tumor = 0;
    std::string avg_ratio;
    if (!round_half_even_to_long(
            state.gc_sum / static_cast<double>(state.row_count), 0, &avg_gc) ||
        !round_half_even_to_long(
            state.depth_normal_sum / static_cast<double>(state.row_count), 0, &avg_normal) ||
        !round_half_even_to_long(
            state.depth_tumor_sum / static_cast<double>(state.row_count), 0, &avg_tumor) ||
        !rounded_to_string_native(
            state.depth_ratio_sum / static_cast<double>(state.row_count), 3, &avg_ratio)) {
        error->type_name = "RuntimeError";
        error->message = "failed formatting window summary";
        return false;
    }

    out->clear();
    *out = state.chromosome + "\t" +
           std::to_string(state.start) + "\tN\t" +
           std::to_string(avg_normal) + "\t" +
           std::to_string(avg_tumor) + "\t" +
           avg_ratio + "\t1.0\t0\thom\t" +
           std::to_string(avg_gc) + "\t" +
           std::to_string(state.row_count) + "\tN\t.\t0\n";

    for (const std::string& raw_variant : buffered_variant_lines) {
        std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_variant));
        if (fields.size() != 14) {
            error->type_name = "ValueError";
            error->message = "variant seqz row must have exactly 14 tab-separated fields (got " +
                std::to_string(fields.size()) + ")";
            return false;
        }
        fields[9] = std::to_string(avg_gc);
        *out += join_tabs(fields);
        out->push_back('\n');
    }
    return true;
}

void parse_counts(const std::string& pileup_text,
                  const std::string& quality_text,
                  int depth,
                  char ref,
                  int qlimit,
                  SampleCounts* out) {
    int nucleotides[4] = {0, 0, 0, 0};
    int strands[4] = {0, 0, 0, 0};

    std::string pileup = pileup_text;
    std::string quality = quality_text;
    char* pileup_ptr = pileup.empty() ? nullptr : &pileup[0];
    char* quality_ptr = quality.empty() ? nullptr : &quality[0];

    pileup_parse(nucleotides, strands, pileup_ptr, quality_ptr,
                 depth, ref, qlimit, 0, 0);

    out->sum = 0;
    for (int i = 0; i < 4; ++i) {
        out->counts[i] = nucleotides[i];
        out->strand[i] = strands[i];
        out->sum += nucleotides[i];
    }
}

int first_index_of(const std::array<double, 4>& values, double target, int skip = -1) {
    for (int i = 0; i < 4; ++i) {
        if (i == skip) {
            continue;
        }
        if (values[i] == target) {
            return i;
        }
    }
    return -1;
}

bool append_raw_seqz_to_binner(const std::string& raw_line,
                               int window,
                               BinnedWindowState* state,
                               std::vector<std::string>* buffered_variant_lines,
                               FILE* out_file,
                               const std::string& out_path,
                               PartitionOutputStats* output_stats,
                               NativeError* error) {
    BinnedRow row;
    if (!parse_binned_row_text_native(raw_line, &row, error)) {
        return false;
    }
    if (should_start_new_window(*state, row, window)) {
        std::string flushed;
        if (!format_window_text_native(*state, *buffered_variant_lines, &flushed, error)) {
            return false;
        }
        if (!write_all(out_file, flushed, error, out_path, output_stats)) {
            return false;
        }
        buffered_variant_lines->clear();
        state->reset();
    }
    append_row(state, row);
    if (row_is_variant(row)) {
        buffered_variant_lines->push_back(row.raw);
    }
    return true;
}

bool flush_binner_state(BinnedWindowState* state,
                        std::vector<std::string>* buffered_variant_lines,
                        FILE* out_file,
                        const std::string& out_path,
                        PartitionOutputStats* output_stats,
                        NativeError* error) {
    if (state->is_empty()) {
        return true;
    }
    std::string flushed;
    if (!format_window_text_native(*state, *buffered_variant_lines, &flushed, error)) {
        return false;
    }
    return write_all(out_file, flushed, error, out_path, output_stats);
}

bool compute_seqz_line_text(const RegionTask& task,
                            const PileupRow& normal_row,
                            const PileupRow& tumor_row,
                            int gc_value,
                            std::string* out,
                            NativeError* error) {
    out->clear();
    const std::string normal_label = task.normal_path.empty()
        ? "normal" : task.normal_path;
    const std::string tumor_label = task.tumor_path.empty()
        ? "tumor" : task.tumor_path;
    if (normal_row.chromosome != tumor_row.chromosome ||
        normal_row.position != tumor_row.position) {
        error->type_name = "ReferenceConsistencyError";
        error->message =
            "paired pileup coordinate mismatch: " + normal_label + " has " +
            (normal_row.chromosome.empty() ? "<unknown>" : normal_row.chromosome) +
            ":" + std::to_string(normal_row.position) + ", while " +
            tumor_label + " has " +
            (tumor_row.chromosome.empty() ? "<unknown>" : tumor_row.chromosome) +
            ":" + std::to_string(tumor_row.position);
        return false;
    }
    if (normal_row.ref != tumor_row.ref) {
        error->type_name = "ReferenceConsistencyError";
        const std::string locus = normal_row.chromosome.empty()
            ? std::string("record")
            : normal_row.chromosome + ":" + std::to_string(normal_row.position);
        error->message =
            "normal/tumor reference-base mismatch at " + locus + ": " +
            normal_label + "=" + std::string(1, normal_row.ref) + ", " +
            tumor_label + "=" + std::string(1, tumor_row.ref);
        return false;
    }
    if (normal_row.depth + tumor_row.depth < task.depth_sum) {
        return true;
    }

    SampleCounts normal;
    SampleCounts tumor;
    parse_counts(normal_row.pileup, normal_row.quality,
                 normal_row.depth, normal_row.ref, task.qlimit, &normal);
    parse_counts(tumor_row.pileup, tumor_row.quality,
                 tumor_row.depth, tumor_row.ref, task.qlimit, &tumor);
    if (normal.sum <= 0 || tumor.sum <= 0) {
        return true;
    }

    std::array<double, 4> normal_freq = {0.0, 0.0, 0.0, 0.0};
    std::array<double, 4> tumor_freq = {0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < 4; ++i) {
        normal_freq[i] = static_cast<double>(normal.counts[i]) /
                         static_cast<double>(normal.sum);
        tumor_freq[i] = static_cast<double>(tumor.counts[i]) /
                        static_cast<double>(tumor.sum);
    }

    std::array<double, 4> sorted_normal = normal_freq;
    std::sort(sorted_normal.begin(), sorted_normal.end(), std::greater<double>());
    double major = sorted_normal[0];
    double minor = sorted_normal[1];
    int allele_a = first_index_of(normal_freq, major);
    if (allele_a < 0) {
        return true;
    }

    int allele_b = -1;
    if (major < task.hom_t && minor >= task.het_t) {
        allele_b = first_index_of(normal_freq, minor, allele_a);
        if (allele_b >= 0) {
            double alt_fw_freq = static_cast<double>(normal.strand[allele_b]) /
                                 static_cast<double>(normal.counts[allele_b]);
            if (!(task.het_f < alt_fw_freq && alt_fw_freq < (1.0 - task.het_f))) {
                allele_b = -1;
            }
        }
    }

    *out = normal_row.chromosome + "\t" + std::to_string(normal_row.position) + "\t";
    if (allele_b < 0) {
        std::vector<std::string> no_zero_bases;
        std::vector<std::string> strand_bases;
        for (int i = 0; i < 4; ++i) {
            if (i == allele_a || tumor_freq[i] <= 0.0 || normal.counts[i] != 0) {
                continue;
            }
            std::string base_text;
            std::string strand_text;
            double strand_ratio = static_cast<double>(tumor.strand[i]) /
                                  static_cast<double>(tumor.counts[i]);
            if (!base_plus_rounded_native(BASES[i], tumor_freq[i], &base_text) ||
                !base_plus_rounded_native(BASES[i], strand_ratio, &strand_text)) {
                error->type_name = "RuntimeError";
                error->message = "failed formatting homozygous seqz output";
                return false;
            }
            no_zero_bases.push_back(base_text);
            strand_bases.push_back(strand_text);
        }

        std::string depth_ratio_text;
        std::string af_text;
        if (!rounded_to_string_native(
                static_cast<double>(tumor_row.depth) / static_cast<double>(normal_row.depth),
                3,
                &depth_ratio_text) ||
            !rounded_to_string_native(tumor_freq[allele_a], 3, &af_text)) {
            error->type_name = "RuntimeError";
            error->message = "failed formatting homozygous numeric seqz output";
            return false;
        }
        *out += std::string(1, normal_row.ref) +
                "\t" + std::to_string(normal_row.depth) +
                "\t" + std::to_string(tumor_row.depth) +
                "\t" + depth_ratio_text +
                "\t" + af_text +
                "\t0\thom\t" + std::to_string(gc_value) +
                "\t" + std::to_string(tumor.sum) +
                "\t" + std::string(1, BASES[allele_a]) +
                "\t" + (no_zero_bases.empty() ? "." : join_strings(no_zero_bases, ":")) +
                "\t" + (strand_bases.empty() ? "0" : join_strings(strand_bases, ":")) +
                "\n";
        return true;
    }

    if (tumor_freq[allele_a] < tumor_freq[allele_b]) {
        std::swap(allele_a, allele_b);
    }
    std::string depth_ratio_text;
    std::string af_text;
    std::string bf_text;
    if (!format_fixed_3_native(
            static_cast<double>(tumor_row.depth) / static_cast<double>(normal_row.depth),
            &depth_ratio_text) ||
        !rounded_to_string_native(tumor_freq[allele_a], 3, &af_text) ||
        !rounded_to_string_native(tumor_freq[allele_b], 3, &bf_text)) {
        error->type_name = "RuntimeError";
        error->message = "failed formatting heterozygous numeric seqz output";
        return false;
    }

    std::string genotype;
    genotype.push_back(BASES[allele_a]);
    genotype.push_back(BASES[allele_b]);
    *out += std::string(1, normal_row.ref) +
            "\t" + std::to_string(normal_row.depth) +
            "\t" + std::to_string(tumor_row.depth) +
            "\t" + depth_ratio_text +
            "\t" + af_text +
            "\t" + bf_text +
            "\thet\t" + std::to_string(gc_value) +
            "\t" + std::to_string(tumor.sum) +
            "\t" + genotype +
            "\t.\t0\n";
    return true;
}

bool process_region_task(const RegionTask& task,
                         PartitionOutputStats* output_stats,
                         NativeError* error) {
    *output_stats = PartitionOutputStats{};
    if (!ensure_directory_exists(dirname_of(task.out_path), error)) {
        return false;
    }

    static std::atomic<unsigned long> temp_counter(0);
    std::string temp_path;
    int temp_fd = -1;
    for (int attempt = 0; attempt < 100; ++attempt) {
        temp_path = task.out_path + ".tmp." + std::to_string(static_cast<long>(getpid())) +
                    "." + std::to_string(temp_counter.fetch_add(1));
        temp_fd = open(temp_path.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666);
        if (temp_fd >= 0) {
            break;
        }
        if (errno != EEXIST) {
            break;
        }
    }
    if (temp_fd < 0) {
        error->type_name = "OSError";
        error->message = "failed to create temporary output for " + task.out_path +
                         ": " + std::string(std::strerror(errno));
        return false;
    }

    struct TempOutputGuard {
        std::string path;
        bool committed = false;
        ~TempOutputGuard() {
            if (!committed && !path.empty()) {
                unlink(path.c_str());
            }
        }
    } temp_guard{temp_path, false};

    FILE* out_file = fdopen(temp_fd, "w");
    if (out_file == nullptr) {
        const int saved_errno = errno;
        close(temp_fd);
        error->type_name = "OSError";
        error->message = "failed to open temporary output stream for " + task.out_path +
                         ": " + std::string(std::strerror(saved_errno));
        return false;
    }

    std::string header = "chromosome\tposition\tbase.ref\tdepth.normal\tdepth.tumor\tdepth.ratio\tAf\tBf\tzygosity.normal\tGC.percent\tgood.reads\tAB.normal\tAB.tumor\ttumor.strand\n";
    if (!write_all(out_file, header, error, task.out_path, output_stats)) {
        fclose(out_file);
        return false;
    }

    TabixReader normal_reader;
    TabixReader tumor_reader;
    if (!open_tabix_reader(task.tabix_bin, task.normal_path, task.region_query, &normal_reader, error) ||
        !open_tabix_reader(task.tabix_bin, task.tumor_path, task.region_query, &tumor_reader, error)) {
        if (normal_reader.stream != nullptr || normal_reader.pid >= 0) {
            NativeError ignore;
            close_tabix_reader(&normal_reader, task.normal_path, &ignore);
        }
        if (tumor_reader.stream != nullptr || tumor_reader.pid >= 0) {
            NativeError ignore;
            close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
        }
        fclose(out_file);
        return false;
    }

    PileupRow normal_row;
    PileupRow tumor_row;
    bool has_normal = false;
    bool has_tumor = false;
    bool ok = next_pileup_row(&normal_reader, &normal_row, &has_normal, error) &&
              next_pileup_row(&tumor_reader, &tumor_row, &has_tumor, error);
    if (!ok) {
        NativeError ignore;
        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
        fclose(out_file);
        return false;
    }

    BinnedWindowState state;
    std::vector<std::string> buffered_variant_lines;

    if (has_normal && has_tumor && !task.gc_data.starts.empty()) {
        for (size_t gc_idx = 0; gc_idx < task.gc_data.starts.size(); ++gc_idx) {
            int g_start = task.gc_data.starts[gc_idx];
            int g_end = g_start + task.gc_window;
            int g_value = task.gc_data.values[gc_idx];

            while (has_normal) {
                if (normal_row.chromosome != task.gc_data.chromosome) {
                    error->type_name = "RegionSpecificationError";
                    error->message = "zip_coordinates expects normal pileup rows only from " +
                        task.gc_data.chromosome + "; saw " + normal_row.chromosome;
                    fclose(out_file);
                    NativeError ignore;
                    close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                    close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                    return false;
                }

                int normal_vs_gc = interval_relation(normal_row.position, g_start, g_end);
                if (normal_vs_gc < 0) {
                    if (!next_pileup_row(&normal_reader, &normal_row, &has_normal, error)) {
                        fclose(out_file);
                        NativeError ignore;
                        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                        return false;
                    }
                    continue;
                }
                if (normal_vs_gc > 0) {
                    break;
                }

                while (has_tumor) {
                    if (tumor_row.chromosome != task.gc_data.chromosome) {
                        error->type_name = "RegionSpecificationError";
                        error->message = "zip_coordinates expects tumor pileup rows only from " +
                            task.gc_data.chromosome + "; saw " + tumor_row.chromosome;
                        fclose(out_file);
                        NativeError ignore;
                        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                        return false;
                    }
                    int normal_vs_tumor = interval_relation(
                        normal_row.position, tumor_row.position, tumor_row.position + 1);
                    if (normal_vs_tumor > 0) {
                        if (!next_pileup_row(&tumor_reader, &tumor_row, &has_tumor, error)) {
                            fclose(out_file);
                            NativeError ignore;
                            close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                            close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                            return false;
                        }
                        continue;
                    }
                    if (normal_vs_tumor < 0) {
                        break;
                    }

                    std::string raw_seqz_line;
                    if (!compute_seqz_line_text(task, normal_row, tumor_row, g_value, &raw_seqz_line, error)) {
                        fclose(out_file);
                        NativeError ignore;
                        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                        return false;
                    }
                    if (!raw_seqz_line.empty() &&
                        !append_raw_seqz_to_binner(
                            raw_seqz_line, task.window, &state,
                            &buffered_variant_lines, out_file, task.out_path,
                            output_stats, error)) {
                        fclose(out_file);
                        NativeError ignore;
                        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                        return false;
                    }
                    break;
                }

                if (!has_tumor) {
                    break;
                }
                if (!next_pileup_row(&normal_reader, &normal_row, &has_normal, error)) {
                    fclose(out_file);
                    NativeError ignore;
                    close_tabix_reader(&normal_reader, task.normal_path, &ignore);
                    close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
                    return false;
                }
            }
            if (!has_normal || !has_tumor) {
                break;
            }
        }
    }

    if (!flush_binner_state(
            &state, &buffered_variant_lines, out_file, task.out_path,
            output_stats, error)) {
        fclose(out_file);
        NativeError ignore;
        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
        return false;
    }
    if (fclose(out_file) != 0) {
        error->type_name = "OSError";
        error->message = "failed to close output file " + task.out_path + ": " + std::string(std::strerror(errno));
        NativeError ignore;
        close_tabix_reader(&normal_reader, task.normal_path, &ignore);
        close_tabix_reader(&tumor_reader, task.tumor_path, &ignore);
        return false;
    }
    if (!close_tabix_reader(&normal_reader, task.normal_path, error) ||
        !close_tabix_reader(&tumor_reader, task.tumor_path, error)) {
        return false;
    }
    struct stat output_stat;
    if (stat(temp_path.c_str(), &output_stat) != 0 || output_stat.st_size < 0) {
        error->type_name = "OSError";
        error->message = "failed to stat completed output file " + temp_path +
                         ": " + std::string(std::strerror(errno));
        return false;
    }
    if (rename(temp_path.c_str(), task.out_path.c_str()) != 0) {
        error->type_name = "OSError";
        error->message = "failed to commit output file " + task.out_path +
                         ": " + std::string(std::strerror(errno));
        return false;
    }
    temp_guard.committed = true;
    output_stats->byte_size =
        static_cast<unsigned long long>(output_stat.st_size);
    return true;
}

}  // namespace

bool do_seqz(const PileupRecord& normal,
             const PileupRecord& tumor,
             int gc_value,
             const SeqzConfig& config,
             std::vector<std::string>* fields,
             bool* has_output,
             NativeError* error) {
    fields->clear();
    *has_output = false;

    RegionTask task{};
    task.depth_sum = config.depth_sum;
    task.qlimit = config.qlimit;
    task.hom_t = config.hom_t;
    task.het_t = config.het_t;
    task.het_f = config.het_f;

    std::string raw_line;
    if (!compute_seqz_line_text(task, normal, tumor, gc_value, &raw_line, error)) {
        return false;
    }
    if (raw_line.empty()) {
        return true;
    }

    std::vector<std::string> parsed = split_tabs(strip_trailing_newline(raw_line));
    if (parsed.size() != 14) {
        error->type_name = "RuntimeError";
        error->message = "native do_seqz produced " +
            std::to_string(parsed.size()) + " fields instead of 14";
        return false;
    }
    fields->assign(parsed.begin() + 2, parsed.end());
    *has_output = true;
    return true;
}

bool raw_seqz_lines(const std::vector<std::string>& normal_lines,
                    const std::vector<std::string>& tumor_lines,
                    const GCData& gc_data,
                    const SeqzConfig& config,
                    int gc_window,
                    std::vector<std::string>* out_lines,
                    NativeError* error) {
    out_lines->clear();
    if (normal_lines.empty() || tumor_lines.empty() || gc_data.starts.empty()) {
        return true;
    }

    size_t normal_idx = 0;
    size_t tumor_idx = 0;
    PileupRow normal_row;
    PileupRow tumor_row;
    if (!parse_pileup_row_text_native(normal_lines[normal_idx], &normal_row, error) ||
        !parse_pileup_row_text_native(tumor_lines[tumor_idx], &tumor_row, error)) {
        return false;
    }

    auto advance_normal = [&](bool* has_normal) -> bool {
        ++normal_idx;
        if (normal_idx >= normal_lines.size()) {
            *has_normal = false;
            return true;
        }
        return parse_pileup_row_text_native(normal_lines[normal_idx], &normal_row, error);
    };
    auto advance_tumor = [&](bool* has_tumor) -> bool {
        ++tumor_idx;
        if (tumor_idx >= tumor_lines.size()) {
            *has_tumor = false;
            return true;
        }
        return parse_pileup_row_text_native(tumor_lines[tumor_idx], &tumor_row, error);
    };

    bool has_normal = true;
    bool has_tumor = true;
    RegionTask task{};
    task.depth_sum = config.depth_sum;
    task.qlimit = config.qlimit;
    task.hom_t = config.hom_t;
    task.het_t = config.het_t;
    task.het_f = config.het_f;

    for (size_t gc_idx = 0; gc_idx < gc_data.starts.size(); ++gc_idx) {
        int g_start = gc_data.starts[gc_idx];
        int g_end = g_start + gc_window;
        int g_value = gc_data.values[gc_idx];

        while (has_normal) {
            if (normal_row.chromosome != gc_data.chromosome) {
                error->type_name = "RegionSpecificationError";
                error->message = "zip_coordinates expects normal pileup rows only from " +
                    gc_data.chromosome + "; saw " + normal_row.chromosome;
                return false;
            }

            int normal_vs_gc = interval_relation(normal_row.position, g_start, g_end);
            if (normal_vs_gc < 0) {
                if (!advance_normal(&has_normal)) {
                    return false;
                }
                continue;
            }
            if (normal_vs_gc > 0) {
                break;
            }

            while (has_tumor) {
                if (tumor_row.chromosome != gc_data.chromosome) {
                    error->type_name = "RegionSpecificationError";
                    error->message = "zip_coordinates expects tumor pileup rows only from " +
                        gc_data.chromosome + "; saw " + tumor_row.chromosome;
                    return false;
                }

                int normal_vs_tumor = interval_relation(
                    normal_row.position, tumor_row.position, tumor_row.position + 1);
                if (normal_vs_tumor > 0) {
                    if (!advance_tumor(&has_tumor)) {
                        return false;
                    }
                    continue;
                }
                if (normal_vs_tumor < 0) {
                    break;
                }

                std::string raw_line;
                if (!compute_seqz_line_text(task, normal_row, tumor_row, g_value, &raw_line, error)) {
                    return false;
                }
                if (!raw_line.empty()) {
                    out_lines->push_back(raw_line);
                }
                break;
            }

            if (!has_tumor) {
                return true;
            }
            if (!advance_normal(&has_normal)) {
                return false;
            }
        }

        if (!has_normal) {
            break;
        }
    }

    return true;
}

bool binned_seqz(const std::vector<std::string>& input_lines,
                 int window,
                 std::vector<std::string>* out_chunks,
                 NativeError* error) {
    out_chunks->clear();
    BinnedWindowState state;
    std::vector<std::string> buffered_variant_lines;

    for (const std::string& raw_line : input_lines) {
        if (raw_line.rfind("chromosome", 0) == 0) {
            out_chunks->push_back(raw_line);
            continue;
        }

        BinnedRow row;
        if (!parse_binned_row_text_native(raw_line, &row, error)) {
            return false;
        }

        if (should_start_new_window(state, row, window)) {
            std::string flushed;
            if (!format_window_text_native(state, buffered_variant_lines, &flushed, error)) {
                return false;
            }
            out_chunks->push_back(flushed);
            buffered_variant_lines.clear();
            state.reset();
        }

        append_row(&state, row);
        if (row_is_variant(row)) {
            buffered_variant_lines.push_back(row.raw);
        }
    }

    if (!state.is_empty()) {
        std::string flushed;
        if (!format_window_text_native(state, buffered_variant_lines, &flushed, error)) {
            return false;
        }
        out_chunks->push_back(flushed);
    }
    return true;
}

bool build_gc_windows_for_regions(const std::string& reference_path,
                                  int window,
                                  const std::vector<std::string>& regions,
                                  std::vector<GCData>* gc_windows,
                                  NativeError* error) {
    std::vector<ParsedRegion> parsed;
    parsed.reserve(regions.size());
    for (const std::string& region : regions) {
        parsed.push_back({region, region});
    }
    return build_gc_windows_checked(reference_path, window, parsed, gc_windows, error);
}

bool cleanup_partition_outputs(const std::string& prefix,
                               NativeError* error) {
    return cleanup_partition_outputs_checked(prefix, error);
}

bool tabix_index_pileup(const std::string& tabix_bin,
                        const std::string& file_name,
                        NativeError* error) {
    CommandResult result;
    return run_tabix_command_native(
        tabix_bin,
        {"-f", "-s", "1", "-b", "2", "-e", "2"},
        file_name,
        "index",
        false,
        &result,
        error);
}

bool tabix_list_chromosomes(const std::string& tabix_bin,
                            const std::string& file_name,
                            std::vector<std::string>* chromosomes,
                            NativeError* error) {
    return list_tabix_chromosomes_checked(tabix_bin, file_name, chromosomes, error);
}

bool prepare_parallel_prerequisites(const std::string& tabix_bin,
                                    const std::vector<std::string>& files,
                                    int nproc,
                                    NativeError* error) {
    return prepare_parallel_prerequisites_checked(tabix_bin, files, nproc, error);
}

void filter_auto_regions(const std::vector<std::string>& region_names,
                         bool ignore_nonchr_contigs,
                         std::vector<std::string>* kept,
                         std::vector<std::string>* ignored_noncanonical_chr,
                         std::vector<std::string>* ignored_nonchr) {
    filter_auto_regions_native(
        region_names,
        ignore_nonchr_contigs,
        kept,
        ignored_noncanonical_chr,
        ignored_nonchr);
}

bool parse_region_specs(const std::vector<std::string>& regions,
                        const std::string& source_label,
                        bool require_chr_prefix,
                        std::vector<ParsedRegion>* parsed,
                        NativeError* error) {
    return parse_region_specs_checked(
        regions,
        source_label,
        require_chr_prefix,
        parsed,
        error);
}

bool resolve_region_selection(const std::vector<ParsedRegion>& normal_regions,
                              const std::vector<ParsedRegion>& tumor_regions,
                              const std::string& chromosome_selection,
                              const std::string& normal_label,
                              const std::string& tumor_label,
                              std::vector<ParsedRegion>* resolved,
                              NativeError* error) {
    return resolve_region_selection_checked(
        normal_regions,
        tumor_regions,
        chromosome_selection,
        normal_label,
        tumor_label,
        resolved,
        error);
}

bool write_binned_seqz(const std::vector<RegionTask>& tasks,
                       int nproc,
                       NativeError* error) {
    return run_region_tasks_checked(tasks, nproc, nullptr, error);
}

bool run_mpile2seqz_binning(const RunMpile2SeqzConfig& config,
                            NativeLogger* logger,
                            NativeError* error) {
    return run_mpile2seqz_binning_checked(config, nullptr, logger, error);
}

bool run_mpile2seqz_binning(const RunMpile2SeqzConfig& config,
                            RunMpile2SeqzResult* result,
                            NativeLogger* logger,
                            NativeError* error) {
    return run_mpile2seqz_binning_checked(config, result, logger, error);
}

void emit_logs_to_stderr(const NativeLogger& logger) {
    for (const NativeLogMessage& message : logger.messages) {
        if (message.level == NativeLogLevel::Warning) {
            std::fprintf(stderr, "WARNING: %s\n", message.message.c_str());
        } else if (message.level == NativeLogLevel::Info) {
            std::fprintf(stderr, "INFO: %s\n", message.message.c_str());
        }
    }
}

}  // namespace sequenza_core
