#include "common.h"
#include "parsers.h"
#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cerrno>
#include <exception>
#include <cstring>
#include <dirent.h>
#include <mutex>
#include <sstream>
#include <set>
#include <fstream>
#include <thread>
#include <string>
#include <unordered_map>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>
#include <vector>

static char module_doc[] = "Native seqz compute kernel for sequenza-utils redesign";
static char do_seqz_doc[] = "Compute one seqz row from parsed normal/tumor pileup records";
static char binned_seqz_doc[] = "Bin seqz text rows into windowed seqz output";
static char raw_seqz_lines_doc[] = "Convert normal/tumor pileup iterators plus GC windows into raw seqz text rows";
static char build_gc_windows_doc[] = "Build GC windows for selected regions directly from a FASTA file";
static char cleanup_partition_outputs_doc[] = "Remove per-chromosome partition files for an output prefix";
static char write_binned_seqz_doc[] = "Write per-chromosome binned seqz files using native worker threads";
static char tabix_index_pileup_doc[] = "Index a bgzip-compressed pileup with tabix";
static char tabix_list_chromosomes_doc[] = "List chromosome names from a tabix-indexed pileup";
static char prepare_parallel_prerequisites_doc[] = "Index prerequisite pileup inputs in parallel";
static char filter_auto_regions_doc[] = "Filter auto-discovered region names and return kept/ignored buckets";
static char parse_region_specs_doc[] = "Parse and normalize whole-chromosome region labels";
static char resolve_region_selection_doc[] = "Resolve canonical chromosome selection from parsed normal/tumor regions";
static char run_mpile2seqz_binning_doc[] = "Run the full mpile2seqz_binning preprocessing pipeline natively";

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

struct SeqzInput {
    char ref = 'N';
    int normal_depth = 0;
    int tumor_depth = 0;
    std::string normal_pileup;
    std::string normal_quality;
    std::string tumor_pileup;
    std::string tumor_quality;
    PyObject* gc = nullptr;  // borrowed
};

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

struct PileupRow {
    std::string chromosome;
    int position = 0;
    char ref = 'N';
    int depth = 0;
    std::string pileup;
    std::string quality;
};

struct GCData {
    std::string chromosome;
    std::vector<int> starts;
    std::vector<int> values;
};

struct RegionTask {
    std::string normal_path;
    std::string tumor_path;
    std::string tabix_bin;
    std::string region_query;
    std::string region_chromosome;
    std::string out_path;
    GCData gc_data;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;
    int window = 50;
    int gc_window = 50;
};

struct NativeError {
    std::string type_name;
    std::string message;
};

enum class NativeLogLevel {
    Info,
    Warning,
};

struct NativeLogMessage {
    NativeLogLevel level = NativeLogLevel::Info;
    std::string message;
};

struct NativeLogger {
    bool verbose = false;
    std::vector<NativeLogMessage> messages;

    void info(const std::string& message) {
        if (verbose) {
            messages.push_back({NativeLogLevel::Info, message});
        }
    }

    void warning(const std::string& message) {
        messages.push_back({NativeLogLevel::Warning, message});
    }
};

struct ParsedRegion {
    std::string query;
    std::string chromosome;
};

struct RunMpile2SeqzConfig {
    std::string normal_path;
    std::string tumor_path;
    std::string tabix_bin;
    std::string out_prefix;
    std::string reference_path;
    std::vector<std::string> explicit_regions;
    std::string chromosome_selection = "intersection";
    bool ignore_nonchr_contigs = false;
    int nproc = 1;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;
    int window = 50;
    int gc_window = 50;
};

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
bool process_region_task(const RegionTask& task, NativeError* error);
PyObject* format_window_output(
    const BinnedWindowState& state,
    const std::vector<std::string>& buffered_variant_lines);

PyObject* new_ref(PyObject* obj) {
    Py_INCREF(obj);
    return obj;
}

bool append_owned(PyObject* list_obj, PyObject* item) {
    if (item == nullptr) {
        return false;
    }
    int rc = PyList_Append(list_obj, item);
    Py_DECREF(item);
    return rc == 0;
}

bool unicode_to_string(PyObject* obj, std::string* out) {
    const char* text = PyUnicode_AsUTF8(obj);
    if (text == nullptr) {
        return false;
    }
    *out = text;
    return true;
}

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

PyObject* region_tuple(const std::string& query, const std::string& chromosome) {
    PyObject* tuple = PyTuple_New(2);
    if (tuple == nullptr) {
        return nullptr;
    }
    PyObject* query_obj = PyUnicode_FromStringAndSize(
        query.c_str(), static_cast<Py_ssize_t>(query.size()));
    PyObject* chromosome_obj = PyUnicode_FromStringAndSize(
        chromosome.c_str(), static_cast<Py_ssize_t>(chromosome.size()));
    if (query_obj == nullptr || chromosome_obj == nullptr) {
        Py_XDECREF(query_obj);
        Py_XDECREF(chromosome_obj);
        Py_DECREF(tuple);
        return nullptr;
    }
    PyTuple_SET_ITEM(tuple, 0, query_obj);
    PyTuple_SET_ITEM(tuple, 1, chromosome_obj);
    return tuple;
}

PyObject* builtin_round(double value, int digits) {
    PyObject* builtins = PyEval_GetBuiltins();  // borrowed dict
    PyObject* round_fn = PyDict_GetItemString(builtins, "round");  // borrowed
    if (round_fn == nullptr) {
        PyErr_SetString(PyExc_RuntimeError, "builtins.round is unavailable");
        return nullptr;
    }
    PyObject* py_value = PyFloat_FromDouble(value);
    PyObject* py_digits = PyLong_FromLong(digits);
    if (py_value == nullptr || py_digits == nullptr) {
        Py_XDECREF(py_value);
        Py_XDECREF(py_digits);
        return nullptr;
    }
    PyObject* result = PyObject_CallFunctionObjArgs(round_fn, py_value, py_digits, nullptr);
    Py_DECREF(py_value);
    Py_DECREF(py_digits);
    return result;
}

PyObject* format_fixed_3(double value) {
    PyObject* fmt = PyUnicode_FromString("%.3f");
    PyObject* arg = PyTuple_New(1);
    PyObject* py_value = PyFloat_FromDouble(value);
    if (fmt == nullptr || arg == nullptr || py_value == nullptr) {
        Py_XDECREF(fmt);
        Py_XDECREF(arg);
        Py_XDECREF(py_value);
        return nullptr;
    }
    PyTuple_SET_ITEM(arg, 0, py_value);
    PyObject* result = PyUnicode_Format(fmt, arg);
    Py_DECREF(fmt);
    Py_DECREF(arg);
    return result;
}

PyObject* base_plus_rounded(char base, double value) {
    PyObject* rounded = builtin_round(value, 3);
    if (rounded == nullptr) {
        return nullptr;
    }
    PyObject* rounded_text = PyObject_Str(rounded);
    Py_DECREF(rounded);
    if (rounded_text == nullptr) {
        return nullptr;
    }
    PyObject* base_text = PyUnicode_FromFormat("%c", base);
    if (base_text == nullptr) {
        Py_DECREF(rounded_text);
        return nullptr;
    }
    PyObject* result = PyUnicode_Concat(base_text, rounded_text);
    Py_DECREF(base_text);
    Py_DECREF(rounded_text);
    return result;
}

PyObject* join_with_colon(PyObject* parts) {
    PyObject* sep = PyUnicode_FromString(":");
    if (sep == nullptr) {
        return nullptr;
    }
    PyObject* result = PyUnicode_Join(sep, parts);
    Py_DECREF(sep);
    return result;
}

bool pyobject_to_string(PyObject* obj, std::string* out) {
    PyObject* text = PyObject_Str(obj);
    if (text == nullptr) {
        return false;
    }
    bool ok = unicode_to_string(text, out);
    Py_DECREF(text);
    return ok;
}

bool rounded_to_string(double value, int digits, std::string* out) {
    PyObject* rounded = builtin_round(value, digits);
    if (rounded == nullptr) {
        return false;
    }
    bool ok = pyobject_to_string(rounded, out);
    Py_DECREF(rounded);
    return ok;
}

bool round_to_long(double value, int digits, long* out) {
    PyObject* rounded = builtin_round(value, digits);
    if (rounded == nullptr) {
        return false;
    }
    PyObject* as_long = PyNumber_Long(rounded);
    Py_DECREF(rounded);
    if (as_long == nullptr) {
        return false;
    }
    long converted = PyLong_AsLong(as_long);
    Py_DECREF(as_long);
    if (converted == -1 && PyErr_Occurred()) {
        return false;
    }
    *out = converted;
    return true;
}

bool coerce_int(PyObject* obj, int* out) {
    PyObject* value = PyNumber_Long(obj);
    if (value == nullptr) {
        return false;
    }
    long converted = PyLong_AsLong(value);
    Py_DECREF(value);
    if (converted == -1 && PyErr_Occurred()) {
        return false;
    }
    *out = static_cast<int>(converted);
    return true;
}

bool parse_pileup_text(PyObject* obj, std::string* out) {
    return unicode_to_string(obj, out);
}

bool parse_input(PyObject* data_obj, SeqzInput* out) {
    if (!PyTuple_Check(data_obj) || PyTuple_Size(data_obj) != 3) {
        PyErr_SetString(PyExc_TypeError,
                        "data must be a 3-tuple: (normal_record, tumor_record, gc)");
        return false;
    }

    PyObject* normal_record = PyTuple_GetItem(data_obj, 0);  // borrowed
    PyObject* tumor_record = PyTuple_GetItem(data_obj, 1);    // borrowed
    out->gc = PyTuple_GetItem(data_obj, 2);                   // borrowed

    if (!PyTuple_Check(normal_record) || PyTuple_Size(normal_record) != 4) {
        PyErr_SetString(PyExc_TypeError,
                        "normal_record must be a 4-tuple: (ref, depth, pileup, quality)");
        return false;
    }
    if (!PyTuple_Check(tumor_record) || PyTuple_Size(tumor_record) != 4) {
        PyErr_SetString(PyExc_TypeError,
                        "tumor_record must be a 4-tuple: (ref, depth, pileup, quality)");
        return false;
    }

    PyObject* ref_text = PyObject_Str(PyTuple_GetItem(normal_record, 0));
    if (ref_text == nullptr) {
        return false;
    }
    PyObject* ref_upper = PyObject_CallMethod(ref_text, "upper", nullptr);
    Py_DECREF(ref_text);
    if (ref_upper == nullptr) {
        return false;
    }
    const char* ref_c = PyUnicode_AsUTF8(ref_upper);
    if (ref_c == nullptr) {
        Py_DECREF(ref_upper);
        return false;
    }
    if (ref_c[0] == '\0') {
        Py_DECREF(ref_upper);
        PyErr_SetString(PyExc_ValueError, "reference base must not be empty");
        return false;
    }
    out->ref = ref_c[0];
    Py_DECREF(ref_upper);

    if (!coerce_int(PyTuple_GetItem(normal_record, 1), &out->normal_depth)) {
        return false;
    }
    if (!coerce_int(PyTuple_GetItem(tumor_record, 1), &out->tumor_depth)) {
        return false;
    }

    if (!parse_pileup_text(PyTuple_GetItem(normal_record, 2), &out->normal_pileup)) {
        return false;
    }
    if (!parse_pileup_text(PyTuple_GetItem(normal_record, 3), &out->normal_quality)) {
        return false;
    }
    if (!parse_pileup_text(PyTuple_GetItem(tumor_record, 2), &out->tumor_pileup)) {
        return false;
    }
    if (!parse_pileup_text(PyTuple_GetItem(tumor_record, 3), &out->tumor_quality)) {
        return false;
    }

    return true;
}

bool parse_binned_row_text(const std::string& raw_line, BinnedRow* out) {
    out->raw = raw_line;
    std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_line));
    if (fields.size() != 14) {
        PyErr_Format(PyExc_ValueError,
                     "seqz row must have exactly 14 tab-separated fields (got %zu)",
                     fields.size());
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
        PyErr_SetString(PyExc_ValueError, "failed to parse seqz row fields");
        return false;
    }
    return true;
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

bool parse_pileup_row_text(const std::string& raw_line, PileupRow* out) {
    std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_line));
    if (fields.size() != 6) {
        PyErr_Format(PyExc_ValueError,
                     "pileup row must have exactly 6 tab-separated fields (got %zu)",
                     fields.size());
        return false;
    }
    if (fields[2].empty()) {
        PyErr_SetString(PyExc_ValueError, "pileup reference base must not be empty");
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
        PyErr_SetString(PyExc_ValueError, "failed to parse pileup row fields");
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

bool parse_gc_data(PyObject* data_obj, GCData* out) {
    if (!PyTuple_Check(data_obj) || PyTuple_Size(data_obj) != 3) {
        PyErr_SetString(PyExc_TypeError,
                        "gc_data must be a 3-tuple: (chromosome, starts, values)");
        return false;
    }

    PyObject* chromosome_obj = PyObject_Str(PyTuple_GetItem(data_obj, 0));
    if (chromosome_obj == nullptr) {
        return false;
    }
    bool ok = unicode_to_string(chromosome_obj, &out->chromosome);
    Py_DECREF(chromosome_obj);
    if (!ok) {
        return false;
    }

    PyObject* starts_seq = PySequence_Fast(
        PyTuple_GetItem(data_obj, 1),
        "gc_data starts must be a sequence");
    PyObject* values_seq = PySequence_Fast(
        PyTuple_GetItem(data_obj, 2),
        "gc_data values must be a sequence");
    if (starts_seq == nullptr || values_seq == nullptr) {
        Py_XDECREF(starts_seq);
        Py_XDECREF(values_seq);
        return false;
    }

    Py_ssize_t starts_len = PySequence_Fast_GET_SIZE(starts_seq);
    Py_ssize_t values_len = PySequence_Fast_GET_SIZE(values_seq);
    if (starts_len != values_len) {
        Py_DECREF(starts_seq);
        Py_DECREF(values_seq);
        PyErr_SetString(PyExc_ValueError,
                        "gc_data starts and values must have equal length");
        return false;
    }

    out->starts.clear();
    out->values.clear();
    out->starts.reserve(static_cast<size_t>(starts_len));
    out->values.reserve(static_cast<size_t>(values_len));

    for (Py_ssize_t i = 0; i < starts_len; ++i) {
        int start = 0;
        int value = 0;
        if (!coerce_int(PySequence_Fast_GET_ITEM(starts_seq, i), &start) ||
            !coerce_int(PySequence_Fast_GET_ITEM(values_seq, i), &value)) {
            Py_DECREF(starts_seq);
            Py_DECREF(values_seq);
            return false;
        }
        out->starts.push_back(start);
        out->values.push_back(value);
    }

    Py_DECREF(starts_seq);
    Py_DECREF(values_seq);
    return true;
}

bool parse_gc_window_entry(PyObject* entry_obj,
                           const std::string& chromosome,
                           GCData* out) {
    if (!PyTuple_Check(entry_obj) || PyTuple_Size(entry_obj) != 2) {
        PyErr_SetString(PyExc_TypeError,
                        "gc_windows entries must be 2-tuples: (starts, values)");
        return false;
    }
    out->chromosome = chromosome;
    PyObject* starts_seq = PySequence_Fast(
        PyTuple_GetItem(entry_obj, 0),
        "gc window starts must be a sequence");
    PyObject* values_seq = PySequence_Fast(
        PyTuple_GetItem(entry_obj, 1),
        "gc window values must be a sequence");
    if (starts_seq == nullptr || values_seq == nullptr) {
        Py_XDECREF(starts_seq);
        Py_XDECREF(values_seq);
        return false;
    }
    Py_ssize_t starts_len = PySequence_Fast_GET_SIZE(starts_seq);
    Py_ssize_t values_len = PySequence_Fast_GET_SIZE(values_seq);
    if (starts_len != values_len) {
        Py_DECREF(starts_seq);
        Py_DECREF(values_seq);
        PyErr_SetString(PyExc_ValueError,
                        "gc window starts and values must have equal length");
        return false;
    }
    out->starts.clear();
    out->values.clear();
    out->starts.reserve(static_cast<size_t>(starts_len));
    out->values.reserve(static_cast<size_t>(values_len));
    for (Py_ssize_t i = 0; i < starts_len; ++i) {
        int start = 0;
        int value = 0;
        if (!coerce_int(PySequence_Fast_GET_ITEM(starts_seq, i), &start) ||
            !coerce_int(PySequence_Fast_GET_ITEM(values_seq, i), &value)) {
            Py_DECREF(starts_seq);
            Py_DECREF(values_seq);
            return false;
        }
        out->starts.push_back(start);
        out->values.push_back(value);
    }
    Py_DECREF(starts_seq);
    Py_DECREF(values_seq);
    return true;
}

bool next_pileup_row(PyObject* iterator, PileupRow* out, bool* has_value) {
    PyObject* line_obj = PyIter_Next(iterator);
    if (line_obj == nullptr) {
        if (PyErr_Occurred()) {
            return false;
        }
        *has_value = false;
        return true;
    }

    std::string raw_line;
    bool ok = unicode_to_string(line_obj, &raw_line);
    Py_DECREF(line_obj);
    if (!ok) {
        return false;
    }
    if (!parse_pileup_row_text(raw_line, out)) {
        return false;
    }
    *has_value = true;
    return true;
}

struct TabixReader {
    pid_t pid = -1;
    FILE* stream = nullptr;
    int stderr_fd = -1;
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

int interval_relation(int position, int start, int end) {
    if (position < start) {
        return -1;
    }
    if (position >= end) {
        return 1;
    }
    return 0;
}

bool set_misc_error(const char* class_name, const std::string& message) {
    PyObject* misc_module = PyImport_ImportModule("sequenza.misc");
    if (misc_module == nullptr) {
        return false;
    }
    PyObject* exc_type = PyObject_GetAttrString(misc_module, class_name);
    Py_DECREF(misc_module);
    if (exc_type == nullptr) {
        return false;
    }
    PyErr_SetString(exc_type, message.c_str());
    Py_DECREF(exc_type);
    return false;
}

void emit_native_logs(const NativeLogger& logger) {
    for (const NativeLogMessage& message : logger.messages) {
        if (message.level == NativeLogLevel::Warning) {
            std::fprintf(stderr, "WARNING: %s\n", message.message.c_str());
        } else if (message.level == NativeLogLevel::Info) {
            std::fprintf(stderr, "INFO: %s\n", message.message.c_str());
        }
    }
}

void raise_native_error(const NativeError& error) {
    if (error.type_name == "RegionSpecificationError" ||
        error.type_name == "GCWindowError" ||
        error.type_name == "ChromosomeNamingError" ||
        error.type_name == "ChromosomeSelectionError" ||
        error.type_name == "OutputConfigurationError" ||
        error.type_name == "DependencyError" ||
        error.type_name == "TabixError") {
        set_misc_error(error.type_name.c_str(), error.message);
        return;
    }
    if (error.type_name == "OSError") {
        PyErr_SetString(PyExc_OSError, error.message.c_str());
        return;
    }
    if (error.type_name == "ValueError") {
        PyErr_SetString(PyExc_ValueError, error.message.c_str());
        return;
    }
    PyErr_SetString(PyExc_RuntimeError, error.message.c_str());
}

bool append_py_int(PyObject* list_obj, int value) {
    return append_owned(list_obj, PyLong_FromLong(value));
}

bool write_all(FILE* file,
               const std::string& text,
               NativeError* error,
               const std::string& path) {
    size_t written = fwrite(text.data(), 1, text.size(), file);
    if (written != text.size()) {
        error->type_name = "OSError";
        error->message = "failed to write output file " + path + ": " + std::strerror(errno);
        return false;
    }
    return true;
}

PyObject* build_array_from_ints(const char* typecode,
                                const std::vector<int>& values) {
    PyObject* array_module = PyImport_ImportModule("array");
    if (array_module == nullptr) {
        return nullptr;
    }
    PyObject* array_ctor = PyObject_GetAttrString(array_module, "array");
    Py_DECREF(array_module);
    if (array_ctor == nullptr) {
        return nullptr;
    }
    PyObject* typecode_obj = PyUnicode_FromString(typecode);
    PyObject* values_list = PyList_New(0);
    if (typecode_obj == nullptr || values_list == nullptr) {
        Py_DECREF(array_ctor);
        Py_XDECREF(typecode_obj);
        Py_XDECREF(values_list);
        return nullptr;
    }
    for (int value : values) {
        if (!append_py_int(values_list, value)) {
            Py_DECREF(array_ctor);
            Py_DECREF(typecode_obj);
            Py_DECREF(values_list);
            return nullptr;
        }
    }
    PyObject* result = PyObject_CallFunctionObjArgs(
        array_ctor, typecode_obj, values_list, nullptr);
    Py_DECREF(array_ctor);
    Py_DECREF(typecode_obj);
    Py_DECREF(values_list);
    return result;
}

bool parse_region_queries(PyObject* regions_obj, std::vector<std::string>* out) {
    PyObject* region_seq = PySequence_Fast(
        regions_obj,
        "regions must be a sequence of RegionSpec-like objects");
    if (region_seq == nullptr) {
        return false;
    }

    Py_ssize_t region_len = PySequence_Fast_GET_SIZE(region_seq);
    out->clear();
    out->reserve(static_cast<size_t>(region_len));
    for (Py_ssize_t i = 0; i < region_len; ++i) {
        PyObject* region_obj = PySequence_Fast_GET_ITEM(region_seq, i);
        PyObject* query_obj = PyObject_GetAttrString(region_obj, "query");
        if (query_obj == nullptr) {
            Py_DECREF(region_seq);
            return false;
        }
        PyObject* query_text = PyObject_Str(query_obj);
        Py_DECREF(query_obj);
        if (query_text == nullptr) {
            Py_DECREF(region_seq);
            return false;
        }
        std::string query;
        bool ok = unicode_to_string(query_text, &query);
        Py_DECREF(query_text);
        if (!ok) {
            Py_DECREF(region_seq);
            return false;
        }
        out->push_back(query);
    }

    Py_DECREF(region_seq);
    return true;
}

bool parse_string_sequence(PyObject* seq_obj,
                           const char* error_message,
                           std::vector<std::string>* out) {
    PyObject* seq = PySequence_Fast(seq_obj, error_message);
    if (seq == nullptr) {
        return false;
    }
    Py_ssize_t len = PySequence_Fast_GET_SIZE(seq);
    out->clear();
    out->reserve(static_cast<size_t>(len));
    for (Py_ssize_t i = 0; i < len; ++i) {
        PyObject* item = PySequence_Fast_GET_ITEM(seq, i);
        PyObject* text = PyObject_Str(item);
        if (text == nullptr) {
            Py_DECREF(seq);
            return false;
        }
        std::string value;
        bool ok = unicode_to_string(text, &value);
        Py_DECREF(text);
        if (!ok) {
            Py_DECREF(seq);
            return false;
        }
        out->push_back(value);
    }
    Py_DECREF(seq);
    return true;
}

bool parse_region_pair_sequence(PyObject* seq_obj,
                                const char* error_message,
                                std::vector<ParsedRegion>* out) {
    PyObject* seq = PySequence_Fast(seq_obj, error_message);
    if (seq == nullptr) {
        return false;
    }
    Py_ssize_t len = PySequence_Fast_GET_SIZE(seq);
    out->clear();
    out->reserve(static_cast<size_t>(len));
    for (Py_ssize_t i = 0; i < len; ++i) {
        PyObject* item = PySequence_Fast_GET_ITEM(seq, i);
        if (!PyTuple_Check(item) || PyTuple_Size(item) != 2) {
            Py_DECREF(seq);
            PyErr_SetString(
                PyExc_TypeError,
                "parsed regions must be 2-tuples: (query, chromosome)");
            return false;
        }
        PyObject* query_text = PyObject_Str(PyTuple_GetItem(item, 0));
        PyObject* chromosome_text = PyObject_Str(PyTuple_GetItem(item, 1));
        if (query_text == nullptr || chromosome_text == nullptr) {
            Py_XDECREF(query_text);
            Py_XDECREF(chromosome_text);
            Py_DECREF(seq);
            return false;
        }
        ParsedRegion parsed;
        bool ok =
            unicode_to_string(query_text, &parsed.query) &&
            unicode_to_string(chromosome_text, &parsed.chromosome);
        Py_DECREF(query_text);
        Py_DECREF(chromosome_text);
        if (!ok) {
            Py_DECREF(seq);
            return false;
        }
        out->push_back(parsed);
    }
    Py_DECREF(seq);
    return true;
}

PyObject* build_region_list(const std::vector<ParsedRegion>& regions) {
    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        return nullptr;
    }
    for (const ParsedRegion& region : regions) {
        if (!append_owned(out, region_tuple(region.query, region.chromosome))) {
            Py_DECREF(out);
            return nullptr;
        }
    }
    return out;
}

PyObject* build_string_list(const std::vector<std::string>& items) {
    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        return nullptr;
    }
    for (const std::string& item : items) {
        if (!append_owned(
                out,
                PyUnicode_FromStringAndSize(
                    item.c_str(),
                    static_cast<Py_ssize_t>(item.size())))) {
            Py_DECREF(out);
            return nullptr;
        }
    }
    return out;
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

bool parse_region_specs_native(const std::vector<std::string>& regions,
                               const std::string& source_label,
                               bool require_chr_prefix,
                               std::vector<ParsedRegion>* out) {
    std::set<std::string> seen;
    std::vector<std::string> nonprefixed;
    out->clear();
    out->reserve(regions.size());

    for (const std::string& region : regions) {
        if (region.find(':') != std::string::npos) {
            return set_misc_error(
                "RegionSpecificationError",
                source_label + " contains coordinate region \"" + region +
                "\". Only whole chromosomes are supported (chr1..chr22, chrX, "
                "chrY, or 1..22, X, Y).");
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
            return set_misc_error(
                "RegionSpecificationError",
                "Unsupported chromosome label \"" + region + "\" in " +
                source_label + ". Use canonical chromosomes: chr1..chr22, "
                "chrX, chrY (or 1..22, X, Y).");
        }

        std::string normalized = "chr" + suffix;
        if (!seen.insert(normalized).second) {
            return set_misc_error(
                "RegionSpecificationError",
                "Duplicate chromosome after normalization in " + source_label +
                ": " + normalized);
        }
        out->push_back({query, normalized});
    }

    if (!nonprefixed.empty()) {
        return set_misc_error(
            "ChromosomeNamingError",
            "Detected non-chr chromosome naming in " + source_label + ": " +
            join_strings(nonprefixed, ", ") + ". This workflow requires "
            "chr-prefixed canonical chromosomes (chr1..chr22, chrX, chrY). "
            "Please regenerate/reheader inputs to chr naming.");
    }
    return true;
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

PyObject* resolve_region_selection_native(const std::vector<ParsedRegion>& normal_regions,
                                          const std::vector<ParsedRegion>& tumor_regions,
                                          const std::string& chromosome_selection,
                                          const std::string& normal_label,
                                          const std::string& tumor_label) {
    std::set<std::string> normal_set;
    std::set<std::string> tumor_set;
    for (const ParsedRegion& region : normal_regions) {
        normal_set.insert(region.chromosome);
    }
    for (const ParsedRegion& region : tumor_regions) {
        tumor_set.insert(region.chromosome);
    }

    std::vector<ParsedRegion> resolved;
    if (chromosome_selection == "canonical24") {
        std::vector<std::string> missing;
        std::vector<std::string> missing_normal;
        std::vector<std::string> missing_tumor;
        for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
            std::string value(chromosome);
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
            set_misc_error(
                "ChromosomeSelectionError",
                "chromosome-selection=canonical24 requires all canonical "
                "chr-prefixed chromosomes in every input. " +
                join_strings(missing, " | "));
            return nullptr;
        }
        for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
            resolved.push_back({chromosome, chromosome});
        }
        return build_region_list(resolved);
    }

    for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
        std::string value(chromosome);
        if (normal_set.find(value) != normal_set.end() &&
            tumor_set.find(value) != tumor_set.end()) {
            resolved.push_back({value, value});
        }
    }
    if (resolved.empty()) {
        set_misc_error(
            "ChromosomeSelectionError",
            "No canonical chr-prefixed chromosome intersection found across "
            "inputs. normal=" + normal_label + " tumor=" + tumor_label);
        return nullptr;
    }
    return build_region_list(resolved);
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
        for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
            std::string value(chromosome);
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
                "chromosome-selection=canonical24 requires all canonical "
                "chr-prefixed chromosomes in every input. " +
                join_strings(missing, " | ");
            return false;
        }
        for (const char* chromosome : CANONICAL_CHROMOSOMES_NATIVE) {
            resolved->push_back({chromosome, chromosome});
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
    std::string base = basename_of(prefix) + "_chr";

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
        if (name.compare(0, base.size(), base) != 0) {
            continue;
        }

        std::string path = out_dir;
        if (!path.empty() && path.back() != '/') {
            path.push_back('/');
        }
        path += name;

        struct stat path_stat;
        if (stat(path.c_str(), &path_stat) != 0) {
            if (errno == ENOENT) {
                continue;
            }
            error->type_name = "OSError";
            error->message = "failed to stat partition file " + path + ": " + std::strerror(errno);
            closedir(dir);
            return false;
        }
        if (!S_ISREG(path_stat.st_mode)) {
            continue;
        }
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

        RegionTask task;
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
                              NativeError* error) {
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
            if (!process_region_task(tasks[task_idx], &task_error)) {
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
                                          NativeLogger* logger,
                                          NativeError* error) {
    if (!config.explicit_regions.empty()) {
        return parse_region_specs_checked(
            config.explicit_regions,
            "--chromosome",
            false,
            regions,
            error);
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

    return resolve_region_selection_checked(
        normal_regions,
        tumor_regions,
        config.chromosome_selection,
        config.normal_path,
        config.tumor_path,
        regions,
        error);
}

bool run_mpile2seqz_binning_checked(const RunMpile2SeqzConfig& config,
                                    NativeLogger* logger,
                                    NativeError* error) {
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
    logger->info("Resolving chromosome regions");
    if (!resolve_regions_for_parallel_checked(config, &regions, logger, error)) {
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
    return run_region_tasks_checked(tasks, config.nproc, error);
}

bool parse_region_tasks(PyObject* regions_obj,
                        PyObject* gc_windows_obj,
                        const std::string& normal_path,
                        const std::string& tumor_path,
                        const std::string& tabix_bin,
                        const std::string& out_prefix,
                        int depth_sum,
                        int qlimit,
                        double hom_t,
                        double het_t,
                        double het_f,
                        int window,
                        int gc_window,
                        std::vector<RegionTask>* out) {
    PyObject* region_seq = PySequence_Fast(
        regions_obj,
        "regions must be a sequence of RegionSpec-like objects");
    if (region_seq == nullptr) {
        return false;
    }

    Py_ssize_t region_len = PySequence_Fast_GET_SIZE(region_seq);
    out->clear();
    out->reserve(static_cast<size_t>(region_len));
    for (Py_ssize_t i = 0; i < region_len; ++i) {
        PyObject* region_obj = PySequence_Fast_GET_ITEM(region_seq, i);
        PyObject* query_obj = PyObject_GetAttrString(region_obj, "query");
        PyObject* chromosome_obj = PyObject_GetAttrString(region_obj, "chromosome");
        if (query_obj == nullptr || chromosome_obj == nullptr) {
            Py_XDECREF(query_obj);
            Py_XDECREF(chromosome_obj);
            Py_DECREF(region_seq);
            return false;
        }

        PyObject* query_text = PyObject_Str(query_obj);
        PyObject* chromosome_text = PyObject_Str(chromosome_obj);
        Py_DECREF(query_obj);
        Py_DECREF(chromosome_obj);
        if (query_text == nullptr || chromosome_text == nullptr) {
            Py_XDECREF(query_text);
            Py_XDECREF(chromosome_text);
            Py_DECREF(region_seq);
            return false;
        }

        RegionTask task;
        task.normal_path = normal_path;
        task.tumor_path = tumor_path;
        task.tabix_bin = tabix_bin;
        task.depth_sum = depth_sum;
        task.qlimit = qlimit;
        task.hom_t = hom_t;
        task.het_t = het_t;
        task.het_f = het_f;
        task.window = window;
        task.gc_window = gc_window;
        if (!unicode_to_string(query_text, &task.region_query) ||
            !unicode_to_string(chromosome_text, &task.region_chromosome)) {
            Py_DECREF(query_text);
            Py_DECREF(chromosome_text);
            Py_DECREF(region_seq);
            return false;
        }
        Py_DECREF(query_text);
        Py_DECREF(chromosome_text);
        task.out_path = out_prefix + "_" + task.region_chromosome;

        PyObject* gc_entry = PyDict_GetItemString(gc_windows_obj, task.region_query.c_str());
        if (gc_entry == nullptr) {
            Py_DECREF(region_seq);
            std::vector<std::string> available;
            PyObject* keys = PyDict_Keys(gc_windows_obj);
            if (keys != nullptr) {
                Py_ssize_t key_len = PyList_Size(keys);
                for (Py_ssize_t key_idx = 0; key_idx < key_len; ++key_idx) {
                    PyObject* key = PyList_GetItem(keys, key_idx);
                    std::string text;
                    if (key != nullptr && pyobject_to_string(key, &text)) {
                        available.push_back(text);
                    } else {
                        PyErr_Clear();
                    }
                }
                Py_DECREF(keys);
            } else {
                PyErr_Clear();
            }
            std::sort(available.begin(), available.end());
            std::string preview;
            if (available.size() > 10) {
                preview = join_strings(
                    std::vector<std::string>(available.begin(), available.begin() + 10),
                    ", ") + ", ...";
            } else {
                preview = join_strings(available, ", ");
            }
            set_misc_error(
                "GCWindowError",
                "No in-memory GC windows for chromosome " + task.region_query +
                " (normalized " + task.region_chromosome + "). "
                "This usually means FASTA chromosome names do not match pileup "
                "chromosome names. Available FASTA chromosomes: " + preview);
            return false;
        }
        if (!parse_gc_window_entry(gc_entry, task.region_query, &task.gc_data)) {
            Py_DECREF(region_seq);
            return false;
        }
        out->push_back(task);
    }

    Py_DECREF(region_seq);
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

PyObject* format_window_output(
    const BinnedWindowState& state,
    const std::vector<std::string>& buffered_variant_lines) {
    long avg_gc = 0;
    long avg_normal = 0;
    long avg_tumor = 0;
    std::string avg_ratio;
    if (!round_to_long(state.gc_sum / static_cast<double>(state.row_count), 0, &avg_gc) ||
        !round_to_long(state.depth_normal_sum / static_cast<double>(state.row_count), 0, &avg_normal) ||
        !round_to_long(state.depth_tumor_sum / static_cast<double>(state.row_count), 0, &avg_tumor) ||
        !rounded_to_string(state.depth_ratio_sum / static_cast<double>(state.row_count), 3, &avg_ratio)) {
        return nullptr;
    }

    std::string out = state.chromosome + "\t" +
                      std::to_string(state.start) + "\tN\t" +
                      std::to_string(avg_normal) + "\t" +
                      std::to_string(avg_tumor) + "\t" +
                      avg_ratio + "\t1.0\t0\thom\t" +
                      std::to_string(avg_gc) + "\t" +
                      std::to_string(state.row_count) + "\tN\t.\t0\n";

    for (const std::string& raw_variant : buffered_variant_lines) {
        std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_variant));
        if (fields.size() != 14) {
            PyErr_Format(PyExc_ValueError,
                         "variant seqz row must have exactly 14 tab-separated fields (got %zu)",
                         fields.size());
            return nullptr;
        }
        fields[9] = std::to_string(avg_gc);
        out += join_tabs(fields);
        out.push_back('\n');
    }

    return PyUnicode_FromStringAndSize(out.c_str(), static_cast<Py_ssize_t>(out.size()));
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

PyObject* build_homoz_output(const SampleCounts& normal,
                             const SampleCounts& tumor,
                             const std::array<double, 4>& tumor_freq,
                             int allele_index,
                             int normal_depth,
                             int tumor_depth,
                             char ref,
                             PyObject* gc) {
    PyObject* no_zero_parts = PyList_New(0);
    PyObject* strand_parts = PyList_New(0);
    if (no_zero_parts == nullptr || strand_parts == nullptr) {
        Py_XDECREF(no_zero_parts);
        Py_XDECREF(strand_parts);
        return nullptr;
    }

    for (int i = 0; i < 4; ++i) {
        if (i == allele_index || tumor_freq[i] <= 0.0 || normal.counts[i] != 0) {
            continue;
        }
        if (!append_owned(no_zero_parts, base_plus_rounded(BASES[i], tumor_freq[i]))) {
            Py_DECREF(no_zero_parts);
            Py_DECREF(strand_parts);
            return nullptr;
        }
        double strand_ratio = static_cast<double>(tumor.strand[i]) /
                              static_cast<double>(tumor.counts[i]);
        if (!append_owned(strand_parts, base_plus_rounded(BASES[i], strand_ratio))) {
            Py_DECREF(no_zero_parts);
            Py_DECREF(strand_parts);
            return nullptr;
        }
    }

    PyObject* no_zero_bases = nullptr;
    PyObject* strands_bases = nullptr;
    if (PyList_Size(no_zero_parts) == 0) {
        no_zero_bases = PyUnicode_FromString(".");
        strands_bases = PyUnicode_FromString("0");
    } else {
        no_zero_bases = join_with_colon(no_zero_parts);
        strands_bases = join_with_colon(strand_parts);
    }
    Py_DECREF(no_zero_parts);
    Py_DECREF(strand_parts);
    if (no_zero_bases == nullptr || strands_bases == nullptr) {
        Py_XDECREF(no_zero_bases);
        Py_XDECREF(strands_bases);
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        Py_DECREF(no_zero_bases);
        Py_DECREF(strands_bases);
        return nullptr;
    }

    bool ok =
        append_owned(out, PyUnicode_FromFormat("%c", ref)) &&
        append_owned(out, PyLong_FromLong(normal_depth)) &&
        append_owned(out, PyLong_FromLong(tumor_depth)) &&
        append_owned(out, builtin_round(static_cast<double>(tumor_depth) /
                                        static_cast<double>(normal_depth), 3)) &&
        append_owned(out, builtin_round(tumor_freq[allele_index], 3)) &&
        append_owned(out, PyLong_FromLong(0)) &&
        append_owned(out, PyUnicode_FromString("hom")) &&
        append_owned(out, new_ref(gc)) &&
        append_owned(out, PyLong_FromLong(tumor.sum)) &&
        append_owned(out, PyUnicode_FromFormat("%c", BASES[allele_index])) &&
        append_owned(out, no_zero_bases) &&
        append_owned(out, strands_bases);

    if (!ok) {
        Py_DECREF(out);
        return nullptr;
    }
    return out;
}

PyObject* build_heteroz_output(const std::array<double, 4>& tumor_freq,
                               int allele_a,
                               int allele_b,
                               int normal_depth,
                               int tumor_depth,
                               int sum_tumor,
                               char ref,
                               PyObject* gc) {
    if (tumor_freq[allele_a] < tumor_freq[allele_b]) {
        std::swap(allele_a, allele_b);
    }

    double af = std::max(tumor_freq[allele_a], tumor_freq[allele_b]);
    double bf = std::min(tumor_freq[allele_a], tumor_freq[allele_b]);
    char genotype_chars[3] = {BASES[allele_a], BASES[allele_b], '\0'};

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        return nullptr;
    }

    bool ok =
        append_owned(out, PyUnicode_FromFormat("%c", ref)) &&
        append_owned(out, PyLong_FromLong(normal_depth)) &&
        append_owned(out, PyLong_FromLong(tumor_depth)) &&
        append_owned(out, format_fixed_3(static_cast<double>(tumor_depth) /
                                         static_cast<double>(normal_depth))) &&
        append_owned(out, builtin_round(af, 3)) &&
        append_owned(out, builtin_round(bf, 3)) &&
        append_owned(out, PyUnicode_FromString("het")) &&
        append_owned(out, new_ref(gc)) &&
        append_owned(out, PyLong_FromLong(sum_tumor)) &&
        append_owned(out, PyUnicode_FromString(genotype_chars)) &&
        append_owned(out, PyUnicode_FromString(".")) &&
        append_owned(out, PyUnicode_FromString("0"));

    if (!ok) {
        Py_DECREF(out);
        return nullptr;
    }
    return out;
}

PyObject* do_seqz_from_input(const SeqzInput& input,
                             int depth_sum,
                             int qlimit,
                             double hom_t,
                             double het_t,
                             double het_f) {
    if (input.normal_depth + input.tumor_depth < depth_sum) {
        Py_RETURN_NONE;
    }

    SampleCounts normal;
    SampleCounts tumor;
    parse_counts(input.normal_pileup, input.normal_quality,
                 input.normal_depth, input.ref, qlimit, &normal);
    parse_counts(input.tumor_pileup, input.tumor_quality,
                 input.tumor_depth, input.ref, qlimit, &tumor);

    if (normal.sum <= 0 || tumor.sum <= 0) {
        Py_RETURN_NONE;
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
        Py_RETURN_NONE;
    }

    int allele_b = -1;
    if (major < hom_t && minor >= het_t) {
        allele_b = first_index_of(normal_freq, minor, allele_a);
        if (allele_b >= 0) {
            double alt_fw_freq = static_cast<double>(normal.strand[allele_b]) /
                                 static_cast<double>(normal.counts[allele_b]);
            if (!(het_f < alt_fw_freq && alt_fw_freq < (1.0 - het_f))) {
                allele_b = -1;
            }
        }
    }

    if (allele_b < 0) {
        return build_homoz_output(normal, tumor, tumor_freq, allele_a,
                                  input.normal_depth, input.tumor_depth,
                                  input.ref, input.gc);
    }
    return build_heteroz_output(tumor_freq, allele_a, allele_b,
                                input.normal_depth, input.tumor_depth,
                                tumor.sum, input.ref, input.gc);
}

PyObject* do_seqz_impl(PyObject* data_obj,
                       int depth_sum,
                       int qlimit,
                       double hom_t,
                       double het_t,
                       double het_f) {
    SeqzInput input;
    if (!parse_input(data_obj, &input)) {
        return nullptr;
    }
    return do_seqz_from_input(input, depth_sum, qlimit, hom_t, het_t, het_f);
}

bool append_raw_seqz_to_binner(const std::string& raw_line,
                               int window,
                               BinnedWindowState* state,
                               std::vector<std::string>* buffered_variant_lines,
                               FILE* out_file,
                               const std::string& out_path,
                               NativeError* error) {
    BinnedRow row;
    if (!parse_binned_row_text_native(raw_line, &row, error)) {
        return false;
    }
    if (row_is_variant(row)) {
        buffered_variant_lines->push_back(row.raw);
    }
    if (state->is_empty()) {
        state->chromosome = row.chromosome;
        state->start = row.position;
    }
    if (should_start_new_window(*state, row, window)) {
        std::string flushed;
        if (!format_window_text_native(*state, *buffered_variant_lines, &flushed, error)) {
            return false;
        }
        if (!write_all(out_file, flushed, error, out_path)) {
            return false;
        }
        buffered_variant_lines->clear();
        state->reset();
    }
    append_row(state, row);
    return true;
}

bool flush_binner_state(BinnedWindowState* state,
                        std::vector<std::string>* buffered_variant_lines,
                        FILE* out_file,
                        const std::string& out_path,
                        NativeError* error) {
    if (state->is_empty()) {
        return true;
    }
    std::string flushed;
    if (!format_window_text_native(*state, *buffered_variant_lines, &flushed, error)) {
        return false;
    }
    return write_all(out_file, flushed, error, out_path);
}

bool compute_seqz_line_text(const RegionTask& task,
                            const PileupRow& normal_row,
                            const PileupRow& tumor_row,
                            int gc_value,
                            std::string* out,
                            NativeError* error) {
    out->clear();
    if (normal_row.depth + tumor_row.depth < task.depth_sum) {
        return true;
    }

    SampleCounts normal;
    SampleCounts tumor;
    parse_counts(normal_row.pileup, normal_row.quality,
                 normal_row.depth, normal_row.ref, task.qlimit, &normal);
    parse_counts(tumor_row.pileup, tumor_row.quality,
                 tumor_row.depth, normal_row.ref, task.qlimit, &tumor);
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

bool process_region_task(const RegionTask& task, NativeError* error) {
    if (!ensure_directory_exists(dirname_of(task.out_path), error)) {
        return false;
    }

    FILE* out_file = fopen(task.out_path.c_str(), "w");
    if (out_file == nullptr) {
        error->type_name = "OSError";
        error->message = "failed to open output file " + task.out_path + ": " + std::string(std::strerror(errno));
        return false;
    }

    std::string header = "chromosome\tposition\tbase.ref\tdepth.normal\tdepth.tumor\tdepth.ratio\tAf\tBf\tzygosity.normal\tGC.percent\tgood.reads\tAB.normal\tAB.tumor\ttumor.strand\n";
    if (!write_all(out_file, header, error, task.out_path)) {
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
                            &buffered_variant_lines, out_file, task.out_path, error)) {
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

    if (!flush_binner_state(&state, &buffered_variant_lines, out_file, task.out_path, error)) {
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
    return true;
}

}  // namespace

static PyObject* module_binned_seqz(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"seqz_file",
        (char*)"window",
        nullptr,
    };

    PyObject* seqz_file = nullptr;
    int window = 0;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "Oi", kwlist, &seqz_file, &window)) {
        return nullptr;
    }

    PyObject* input_iter = PyObject_GetIter(seqz_file);
    if (input_iter == nullptr) {
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        Py_DECREF(input_iter);
        return nullptr;
    }

    BinnedWindowState state;
    std::vector<std::string> buffered_variant_lines;
    PyObject* line_obj = nullptr;
    while ((line_obj = PyIter_Next(input_iter)) != nullptr) {
        std::string raw_line;
        if (!unicode_to_string(line_obj, &raw_line)) {
            Py_DECREF(line_obj);
            Py_DECREF(input_iter);
            Py_DECREF(out);
            return nullptr;
        }

        if (raw_line.rfind("chromosome", 0) == 0) {
            if (!append_owned(out, new_ref(line_obj))) {
                Py_DECREF(line_obj);
                Py_DECREF(input_iter);
                Py_DECREF(out);
                return nullptr;
            }
            Py_DECREF(line_obj);
            continue;
        }

        BinnedRow row;
        if (!parse_binned_row_text(raw_line, &row)) {
            Py_DECREF(line_obj);
            Py_DECREF(input_iter);
            Py_DECREF(out);
            return nullptr;
        }

        if (row_is_variant(row)) {
            buffered_variant_lines.push_back(row.raw);
        }
        if (state.is_empty()) {
            state.chromosome = row.chromosome;
            state.start = row.position;
        }
        if (should_start_new_window(state, row, window)) {
            if (!append_owned(out, format_window_output(state, buffered_variant_lines))) {
                Py_DECREF(line_obj);
                Py_DECREF(input_iter);
                Py_DECREF(out);
                return nullptr;
            }
            buffered_variant_lines.clear();
            state.reset();
        }

        append_row(&state, row);
        Py_DECREF(line_obj);
    }

    Py_DECREF(input_iter);
    if (PyErr_Occurred()) {
        Py_DECREF(out);
        return nullptr;
    }

    if (!state.is_empty()) {
        if (!append_owned(out, format_window_output(state, buffered_variant_lines))) {
            Py_DECREF(out);
            return nullptr;
        }
    }

    return out;
}

static PyObject* module_raw_seqz_lines(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"normal_iter",
        (char*)"tumor_iter",
        (char*)"gc_data",
        (char*)"depth_sum",
        (char*)"qlimit",
        (char*)"hom_t",
        (char*)"het_t",
        (char*)"het_f",
        (char*)"gc_window",
        nullptr,
    };

    PyObject* normal_obj = nullptr;
    PyObject* tumor_obj = nullptr;
    PyObject* gc_data_obj = nullptr;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;
    int gc_window = 50;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OOO|iidddi", kwlist,
                                     &normal_obj, &tumor_obj, &gc_data_obj,
                                     &depth_sum, &qlimit, &hom_t,
                                     &het_t, &het_f, &gc_window)) {
        return nullptr;
    }

    PyObject* normal_iter = PyObject_GetIter(normal_obj);
    PyObject* tumor_iter = PyObject_GetIter(tumor_obj);
    if (normal_iter == nullptr || tumor_iter == nullptr) {
        Py_XDECREF(normal_iter);
        Py_XDECREF(tumor_iter);
        return nullptr;
    }

    GCData gc_data;
    if (!parse_gc_data(gc_data_obj, &gc_data)) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        return nullptr;
    }

    PileupRow normal_row;
    PileupRow tumor_row;
    bool has_normal = false;
    bool has_tumor = false;
    if (!next_pileup_row(normal_iter, &normal_row, &has_normal) ||
        !next_pileup_row(tumor_iter, &tumor_row, &has_tumor)) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        Py_DECREF(out);
        return nullptr;
    }
    if (!has_normal || !has_tumor || gc_data.starts.empty()) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        return out;
    }

    for (size_t gc_idx = 0; gc_idx < gc_data.starts.size(); ++gc_idx) {
        int g_start = gc_data.starts[gc_idx];
        int g_end = g_start + gc_window;
        int g_value = gc_data.values[gc_idx];

        while (has_normal) {
            if (normal_row.chromosome != gc_data.chromosome) {
                set_misc_error(
                    "RegionSpecificationError",
                    "zip_coordinates expects normal pileup rows only from " +
                    gc_data.chromosome + "; saw " + normal_row.chromosome);
                Py_DECREF(normal_iter);
                Py_DECREF(tumor_iter);
                Py_DECREF(out);
                return nullptr;
            }

            int normal_vs_gc = interval_relation(normal_row.position, g_start, g_end);
            if (normal_vs_gc < 0) {
                if (!next_pileup_row(normal_iter, &normal_row, &has_normal)) {
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }
                continue;
            }
            if (normal_vs_gc > 0) {
                break;
            }

            while (has_tumor) {
                if (tumor_row.chromosome != gc_data.chromosome) {
                    set_misc_error(
                        "RegionSpecificationError",
                        "zip_coordinates expects tumor pileup rows only from " +
                        gc_data.chromosome + "; saw " + tumor_row.chromosome);
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }

                int normal_vs_tumor = interval_relation(
                    normal_row.position,
                    tumor_row.position,
                    tumor_row.position + 1);
                if (normal_vs_tumor > 0) {
                    if (!next_pileup_row(tumor_iter, &tumor_row, &has_tumor)) {
                        Py_DECREF(normal_iter);
                        Py_DECREF(tumor_iter);
                        Py_DECREF(out);
                        return nullptr;
                    }
                    continue;
                }
                if (normal_vs_tumor < 0) {
                    break;
                }

                RegionTask task;
                task.depth_sum = depth_sum;
                task.qlimit = qlimit;
                task.hom_t = hom_t;
                task.het_t = het_t;
                task.het_f = het_f;
                std::string raw_line;
                NativeError error;
                if (!compute_seqz_line_text(
                        task, normal_row, tumor_row, g_value, &raw_line, &error)) {
                    if (error.type_name == "ValueError") {
                        PyErr_SetString(PyExc_ValueError, error.message.c_str());
                    } else {
                        PyErr_SetString(PyExc_RuntimeError, error.message.c_str());
                    }
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }
                if (!raw_line.empty() &&
                    !append_owned(
                        out,
                        PyUnicode_FromStringAndSize(
                            raw_line.c_str(),
                            static_cast<Py_ssize_t>(raw_line.size())))) {
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }
                break;
            }

            if (!has_tumor) {
                Py_DECREF(normal_iter);
                Py_DECREF(tumor_iter);
                return out;
            }
            if (!next_pileup_row(normal_iter, &normal_row, &has_normal)) {
                Py_DECREF(normal_iter);
                Py_DECREF(tumor_iter);
                Py_DECREF(out);
                return nullptr;
            }
        }

        if (!has_normal) {
            break;
        }
    }

    Py_DECREF(normal_iter);
    Py_DECREF(tumor_iter);
    return out;
}

static PyObject* module_build_gc_windows_for_regions(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"reference",
        (char*)"window",
        (char*)"regions",
        nullptr,
    };

    const char* reference_path = nullptr;
    int window = 0;
    PyObject* regions_obj = nullptr;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "siO", kwlist,
                                     &reference_path, &window, &regions_obj)) {
        return nullptr;
    }

    std::vector<std::string> needed;
    if (!parse_region_queries(regions_obj, &needed)) {
        return nullptr;
    }

    std::vector<GCData> gc_windows(needed.size());
    for (size_t i = 0; i < needed.size(); ++i) {
        gc_windows[i].chromosome = needed[i];
    }

    gzFile fasta = gzopen(reference_path, "rb");
    if (fasta == nullptr) {
        PyErr_Format(PyExc_OSError,
                     "failed to open FASTA: %s",
                     reference_path);
        return nullptr;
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
            if (!flush_gc_windows(chrom, &start, &buffer, window, needed, &gc_windows)) {
                gzclose(fasta);
                return nullptr;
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
        if (!flush_gc_windows(chrom, &start, &buffer, window, needed, &gc_windows)) {
            gzclose(fasta);
            return nullptr;
        }
    }
    gzclose(fasta);

    std::vector<std::string> missing;
    PyObject* out = PyDict_New();
    if (out == nullptr) {
        return nullptr;
    }
    for (const GCData& gc_data : gc_windows) {
        if (gc_data.starts.empty()) {
            missing.push_back(gc_data.chromosome);
            continue;
        }
        PyObject* starts_array = build_array_from_ints("I", gc_data.starts);
        PyObject* values_array = build_array_from_ints("B", gc_data.values);
        PyObject* value_tuple = nullptr;
        if (starts_array != nullptr && values_array != nullptr) {
            value_tuple = PyTuple_New(2);
        }
        if (starts_array == nullptr || values_array == nullptr || value_tuple == nullptr) {
            Py_XDECREF(starts_array);
            Py_XDECREF(values_array);
            Py_XDECREF(value_tuple);
            Py_DECREF(out);
            return nullptr;
        }
        PyTuple_SET_ITEM(value_tuple, 0, starts_array);
        PyTuple_SET_ITEM(value_tuple, 1, values_array);
        if (PyDict_SetItemString(out, gc_data.chromosome.c_str(), value_tuple) != 0) {
            Py_DECREF(value_tuple);
            Py_DECREF(out);
            return nullptr;
        }
        Py_DECREF(value_tuple);
    }

    if (!missing.empty()) {
        std::sort(missing.begin(), missing.end());
        std::string message = "Missing GC windows for chromosomes from FASTA: ";
        for (size_t i = 0; i < missing.size(); ++i) {
            if (i != 0) {
                message += ", ";
            }
            message += missing[i];
        }
        Py_DECREF(out);
        set_misc_error("GCWindowError", message);
        return nullptr;
    }

    return out;
}

static PyObject* module_cleanup_partition_outputs(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"prefix",
        nullptr,
    };

    const char* prefix_c = nullptr;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "s", kwlist, &prefix_c)) {
        return nullptr;
    }

    std::string prefix(prefix_c);
    std::string out_dir = dirname_of(prefix);
    std::string base = basename_of(prefix) + "_chr";

    struct stat out_dir_stat;
    if (stat(out_dir.c_str(), &out_dir_stat) != 0) {
        if (errno == ENOENT) {
            Py_RETURN_NONE;
        }
        return PyErr_SetFromErrnoWithFilename(PyExc_OSError, out_dir.c_str());
    }
    if (!S_ISDIR(out_dir_stat.st_mode)) {
        Py_RETURN_NONE;
    }

    DIR* dir = opendir(out_dir.c_str());
    if (dir == nullptr) {
        return PyErr_SetFromErrnoWithFilename(PyExc_OSError, out_dir.c_str());
    }

    errno = 0;
    while (true) {
        struct dirent* entry = readdir(dir);
        if (entry == nullptr) {
            if (errno != 0) {
                int saved_errno = errno;
                closedir(dir);
                errno = saved_errno;
                return PyErr_SetFromErrnoWithFilename(PyExc_OSError, out_dir.c_str());
            }
            break;
        }

        std::string name(entry->d_name);
        if (name.compare(0, base.size(), base) != 0) {
            continue;
        }

        std::string path = out_dir;
        if (!path.empty() && path.back() != '/') {
            path.push_back('/');
        }
        path += name;

        struct stat path_stat;
        if (stat(path.c_str(), &path_stat) != 0) {
            if (errno == ENOENT) {
                continue;
            }
            int saved_errno = errno;
            closedir(dir);
            errno = saved_errno;
            return PyErr_SetFromErrnoWithFilename(PyExc_OSError, path.c_str());
        }
        if (!S_ISREG(path_stat.st_mode)) {
            continue;
        }
        if (unlink(path.c_str()) != 0 && errno != ENOENT) {
            int saved_errno = errno;
            closedir(dir);
            errno = saved_errno;
            return PyErr_SetFromErrnoWithFilename(PyExc_OSError, path.c_str());
        }
    }

    closedir(dir);
    Py_RETURN_NONE;
}

static PyObject* module_tabix_index_pileup(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"tabix",
        (char*)"file_name",
        nullptr,
    };

    const char* tabix_c = nullptr;
    const char* file_name_c = nullptr;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "ss", kwlist, &tabix_c, &file_name_c)) {
        return nullptr;
    }

    NativeError error;
    CommandResult result;
    if (!run_tabix_command_native(
            tabix_c,
            {"-f", "-s", "1", "-b", "2", "-e", "2"},
            file_name_c,
            "index",
            false,
            &result,
            &error)) {
        if (error.type_name == "DependencyError") {
            set_misc_error("DependencyError", error.message);
        } else if (error.type_name == "TabixError") {
            set_misc_error("TabixError", error.message);
        } else {
            PyErr_SetString(PyExc_OSError, error.message.c_str());
        }
        return nullptr;
    }

    Py_RETURN_NONE;
}

static PyObject* module_tabix_list_chromosomes(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"tabix",
        (char*)"file_name",
        nullptr,
    };

    const char* tabix_c = nullptr;
    const char* file_name_c = nullptr;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "ss", kwlist, &tabix_c, &file_name_c)) {
        return nullptr;
    }

    NativeError error;
    CommandResult result;
    if (!run_tabix_command_native(
            tabix_c,
            {"-l"},
            file_name_c,
            "list",
            true,
            &result,
            &error)) {
        if (error.type_name == "DependencyError") {
            set_misc_error("DependencyError", error.message);
        } else if (error.type_name == "TabixError") {
            set_misc_error("TabixError", error.message);
        } else {
            PyErr_SetString(PyExc_OSError, error.message.c_str());
        }
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        return nullptr;
    }
    std::istringstream stream(result.stdout_text);
    std::string line;
    while (std::getline(stream, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (!append_owned(
                out,
                PyUnicode_FromStringAndSize(line.c_str(), static_cast<Py_ssize_t>(line.size())))) {
            Py_DECREF(out);
            return nullptr;
        }
    }
    return out;
}

static PyObject* module_prepare_parallel_prerequisites(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"tabix",
        (char*)"files",
        (char*)"nproc",
        nullptr,
    };

    const char* tabix_c = nullptr;
    PyObject* files_obj = nullptr;
    int nproc = 0;
    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "sO|i", kwlist, &tabix_c, &files_obj, &nproc)) {
        return nullptr;
    }

    std::vector<std::string> files;
    if (!parse_string_sequence(
            files_obj,
            "files must be a sequence of strings",
            &files)) {
        return nullptr;
    }
    files = unique_strings_preserve_order(files);
    if (files.empty()) {
        Py_RETURN_NONE;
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
            NativeError error;
            if (!run_tabix_command_native(
                    tabix_c,
                    {"-f", "-s", "1", "-b", "2", "-e", "2"},
                    files[file_idx],
                    "index",
                    false,
                    &result,
                    &error)) {
                std::lock_guard<std::mutex> lock(error_mutex);
                if (!failed.exchange(true)) {
                    first_error = error;
                }
                return;
            }
        }
    };

    PyThreadState* save = PyEval_SaveThread();
    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(worker_count));
    for (int i = 0; i < worker_count; ++i) {
        threads.emplace_back(worker);
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    PyEval_RestoreThread(save);

    if (failed.load()) {
        if (first_error.type_name == "DependencyError") {
            set_misc_error("DependencyError", first_error.message);
        } else if (first_error.type_name == "TabixError") {
            set_misc_error("TabixError", first_error.message);
        } else {
            PyErr_SetString(PyExc_OSError, first_error.message.c_str());
        }
        return nullptr;
    }

    Py_RETURN_NONE;
}

static PyObject* module_filter_auto_regions(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"region_names",
        (char*)"ignore_nonchr_contigs",
        nullptr,
    };

    PyObject* region_names_obj = nullptr;
    int ignore_nonchr_contigs = 0;
    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "O|p", kwlist, &region_names_obj, &ignore_nonchr_contigs)) {
        return nullptr;
    }

    std::vector<std::string> region_names;
    if (!parse_string_sequence(
            region_names_obj,
            "region_names must be a sequence of strings",
            &region_names)) {
        return nullptr;
    }

    std::vector<std::string> kept;
    std::vector<std::string> ignored_noncanonical_chr;
    std::vector<std::string> ignored_nonchr;
    filter_auto_regions_native(
        region_names,
        ignore_nonchr_contigs != 0,
        &kept,
        &ignored_noncanonical_chr,
        &ignored_nonchr);

    PyObject* out = PyTuple_New(3);
    if (out == nullptr) {
        return nullptr;
    }
    PyObject* kept_list = build_string_list(kept);
    PyObject* ignored_noncanonical_list = build_string_list(ignored_noncanonical_chr);
    PyObject* ignored_nonchr_list = build_string_list(ignored_nonchr);
    if (kept_list == nullptr || ignored_noncanonical_list == nullptr ||
        ignored_nonchr_list == nullptr) {
        Py_XDECREF(kept_list);
        Py_XDECREF(ignored_noncanonical_list);
        Py_XDECREF(ignored_nonchr_list);
        Py_DECREF(out);
        return nullptr;
    }
    PyTuple_SET_ITEM(out, 0, kept_list);
    PyTuple_SET_ITEM(out, 1, ignored_noncanonical_list);
    PyTuple_SET_ITEM(out, 2, ignored_nonchr_list);
    return out;
}

static PyObject* module_parse_region_specs(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"regions",
        (char*)"source_label",
        (char*)"require_chr_prefix",
        nullptr,
    };

    PyObject* regions_obj = nullptr;
    const char* source_label_c = nullptr;
    int require_chr_prefix = 0;
    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "Osp", kwlist,
            &regions_obj, &source_label_c, &require_chr_prefix)) {
        return nullptr;
    }

    std::vector<std::string> regions;
    if (!parse_string_sequence(
            regions_obj,
            "regions must be a sequence of strings",
            &regions)) {
        return nullptr;
    }

    std::vector<ParsedRegion> parsed;
    if (!parse_region_specs_native(
            regions,
            source_label_c,
            require_chr_prefix != 0,
            &parsed)) {
        return nullptr;
    }
    return build_region_list(parsed);
}

static PyObject* module_resolve_region_selection(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"normal_regions",
        (char*)"tumor_regions",
        (char*)"chromosome_selection",
        (char*)"normal_label",
        (char*)"tumor_label",
        nullptr,
    };

    PyObject* normal_regions_obj = nullptr;
    PyObject* tumor_regions_obj = nullptr;
    const char* chromosome_selection_c = nullptr;
    const char* normal_label_c = nullptr;
    const char* tumor_label_c = nullptr;
    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "OOsss", kwlist,
            &normal_regions_obj, &tumor_regions_obj, &chromosome_selection_c,
            &normal_label_c, &tumor_label_c)) {
        return nullptr;
    }

    std::vector<ParsedRegion> normal_regions;
    std::vector<ParsedRegion> tumor_regions;
    if (!parse_region_pair_sequence(
            normal_regions_obj,
            "normal_regions must be a sequence of (query, chromosome) tuples",
            &normal_regions) ||
        !parse_region_pair_sequence(
            tumor_regions_obj,
            "tumor_regions must be a sequence of (query, chromosome) tuples",
            &tumor_regions)) {
        return nullptr;
    }

    return resolve_region_selection_native(
        normal_regions,
        tumor_regions,
        chromosome_selection_c,
        normal_label_c,
        tumor_label_c);
}

static PyObject* module_run_mpile2seqz_binning(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"normal",
        (char*)"tumor",
        (char*)"tabix",
        (char*)"out_prefix",
        (char*)"reference",
        (char*)"regions",
        (char*)"verbose",
        (char*)"ignore_nonchr_contigs",
        (char*)"chromosome_selection",
        (char*)"nproc",
        (char*)"depth_sum",
        (char*)"qlimit",
        (char*)"hom_t",
        (char*)"het_t",
        (char*)"het_f",
        (char*)"window",
        (char*)"gc_window",
        nullptr,
    };

    const char* normal_c = nullptr;
    const char* tumor_c = nullptr;
    const char* tabix_c = nullptr;
    const char* out_prefix_c = nullptr;
    const char* reference_c = nullptr;
    PyObject* regions_obj = nullptr;
    int verbose = 0;
    int ignore_nonchr_contigs = 0;
    const char* chromosome_selection_c = "intersection";
    int nproc = 1;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;
    int window = 50;
    int gc_window = 50;

    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "sssssO|ppsiiidddii", kwlist,
            &normal_c, &tumor_c, &tabix_c, &out_prefix_c, &reference_c,
            &regions_obj, &verbose, &ignore_nonchr_contigs, &chromosome_selection_c,
            &nproc, &depth_sum, &qlimit, &hom_t, &het_t, &het_f,
            &window, &gc_window)) {
        return nullptr;
    }

    RunMpile2SeqzConfig config;
    config.normal_path = normal_c;
    config.tumor_path = tumor_c;
    config.tabix_bin = tabix_c;
    config.out_prefix = out_prefix_c;
    config.reference_path = reference_c;
    config.ignore_nonchr_contigs = ignore_nonchr_contigs != 0;
    config.chromosome_selection = chromosome_selection_c;
    config.nproc = nproc;
    config.depth_sum = depth_sum;
    config.qlimit = qlimit;
    config.hom_t = hom_t;
    config.het_t = het_t;
    config.het_f = het_f;
    config.window = window;
    config.gc_window = gc_window;
    if (!parse_string_sequence(
            regions_obj,
            "regions must be a sequence of strings",
            &config.explicit_regions)) {
        return nullptr;
    }

    NativeLogger logger;
    logger.verbose = verbose != 0;
    NativeError error;
    PyThreadState* save = PyEval_SaveThread();
    bool ok = run_mpile2seqz_binning_checked(config, &logger, &error);
    PyEval_RestoreThread(save);

    if (!ok) {
        emit_native_logs(logger);
        raise_native_error(error);
        return nullptr;
    }

    emit_native_logs(logger);

    Py_RETURN_NONE;
}

static PyObject* module_write_binned_seqz(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"normal",
        (char*)"tumor",
        (char*)"tabix",
        (char*)"out_prefix",
        (char*)"regions",
        (char*)"gc_windows",
        (char*)"nproc",
        (char*)"depth_sum",
        (char*)"qlimit",
        (char*)"hom_t",
        (char*)"het_t",
        (char*)"het_f",
        (char*)"window",
        (char*)"gc_window",
        nullptr,
    };

    const char* normal_c = nullptr;
    const char* tumor_c = nullptr;
    const char* tabix_c = nullptr;
    const char* out_prefix_c = nullptr;
    PyObject* regions_obj = nullptr;
    PyObject* gc_windows_obj = nullptr;
    int nproc = 1;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;
    int window = 50;
    int gc_window = 50;

    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "ssssOO|iiidddii", kwlist,
            &normal_c, &tumor_c, &tabix_c, &out_prefix_c,
            &regions_obj, &gc_windows_obj, &nproc, &depth_sum, &qlimit,
            &hom_t, &het_t, &het_f, &window, &gc_window)) {
        return nullptr;
    }

    std::vector<RegionTask> tasks;
    if (!parse_region_tasks(
            regions_obj, gc_windows_obj,
            normal_c, tumor_c, tabix_c, out_prefix_c,
            depth_sum, qlimit, hom_t, het_t, het_f,
            window, gc_window, &tasks)) {
        return nullptr;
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
            NativeError error;
            if (!process_region_task(tasks[task_idx], &error)) {
                std::lock_guard<std::mutex> lock(error_mutex);
                if (!failed.exchange(true)) {
                    first_error = error;
                }
                return;
            }
        }
    };

    PyThreadState* save = PyEval_SaveThread();
    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(worker_count));
    for (int i = 0; i < worker_count; ++i) {
        threads.emplace_back(worker);
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    PyEval_RestoreThread(save);

    if (failed.load()) {
        if (first_error.type_name == "RegionSpecificationError" ||
            first_error.type_name == "GCWindowError") {
            set_misc_error(first_error.type_name.c_str(), first_error.message);
        } else if (first_error.type_name == "DependencyError") {
            set_misc_error("DependencyError", first_error.message);
        } else if (first_error.type_name == "TabixError") {
            set_misc_error("TabixError", first_error.message);
        } else if (first_error.type_name == "OSError") {
            PyErr_SetString(PyExc_OSError, first_error.message.c_str());
        } else {
            PyErr_SetString(PyExc_RuntimeError, first_error.message.c_str());
        }
        return nullptr;
    }

    Py_RETURN_NONE;
}

static PyObject* module_do_seqz(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"data",
        (char*)"depth_sum",
        (char*)"qlimit",
        (char*)"hom_t",
        (char*)"het_t",
        (char*)"het_f",
        nullptr,
    };

    PyObject* data_obj = nullptr;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O|iiddd", kwlist,
                                     &data_obj, &depth_sum, &qlimit,
                                     &hom_t, &het_t, &het_f)) {
        return nullptr;
    }
    return do_seqz_impl(data_obj, depth_sum, qlimit, hom_t, het_t, het_f);
}

static PyMethodDef module_methods[] = {
    {
        "run_mpile2seqz_binning",
        (PyCFunction)module_run_mpile2seqz_binning,
        METH_VARARGS | METH_KEYWORDS,
        run_mpile2seqz_binning_doc,
    },
    {
        "prepare_parallel_prerequisites",
        (PyCFunction)module_prepare_parallel_prerequisites,
        METH_VARARGS | METH_KEYWORDS,
        prepare_parallel_prerequisites_doc,
    },
    {
        "resolve_region_selection",
        (PyCFunction)module_resolve_region_selection,
        METH_VARARGS | METH_KEYWORDS,
        resolve_region_selection_doc,
    },
    {
        "parse_region_specs",
        (PyCFunction)module_parse_region_specs,
        METH_VARARGS | METH_KEYWORDS,
        parse_region_specs_doc,
    },
    {
        "filter_auto_regions",
        (PyCFunction)module_filter_auto_regions,
        METH_VARARGS | METH_KEYWORDS,
        filter_auto_regions_doc,
    },
    {
        "tabix_list_chromosomes",
        (PyCFunction)module_tabix_list_chromosomes,
        METH_VARARGS | METH_KEYWORDS,
        tabix_list_chromosomes_doc,
    },
    {
        "tabix_index_pileup",
        (PyCFunction)module_tabix_index_pileup,
        METH_VARARGS | METH_KEYWORDS,
        tabix_index_pileup_doc,
    },
    {
        "write_binned_seqz",
        (PyCFunction)module_write_binned_seqz,
        METH_VARARGS | METH_KEYWORDS,
        write_binned_seqz_doc,
    },
    {
        "cleanup_partition_outputs",
        (PyCFunction)module_cleanup_partition_outputs,
        METH_VARARGS | METH_KEYWORDS,
        cleanup_partition_outputs_doc,
    },
    {
        "build_gc_windows_for_regions",
        (PyCFunction)module_build_gc_windows_for_regions,
        METH_VARARGS | METH_KEYWORDS,
        build_gc_windows_doc,
    },
    {
        "raw_seqz_lines",
        (PyCFunction)module_raw_seqz_lines,
        METH_VARARGS | METH_KEYWORDS,
        raw_seqz_lines_doc,
    },
    {
        "binned_seqz",
        (PyCFunction)module_binned_seqz,
        METH_VARARGS | METH_KEYWORDS,
        binned_seqz_doc,
    },
    {
        "do_seqz",
        (PyCFunction)module_do_seqz,
        METH_VARARGS | METH_KEYWORDS,
        do_seqz_doc,
    },
    {nullptr, nullptr, 0, nullptr},
};

MOD_INIT(c_seqz) {
    PyObject* m;
    MOD_DEF(m, "c_seqz", module_doc, module_methods)
    if (m == nullptr) {
        return MOD_ERROR_VAL;
    }
    return MOD_SUCCESS_VAL(m);
}
