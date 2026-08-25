#pragma once

#include <string>
#include <vector>

namespace sequenza_core {

struct PileupRecord {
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
    int depth_sum;
    int qlimit;
    double hom_t;
    double het_t;
    double het_f;
    int window;
    int gc_window;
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

struct SeqzConfig {
    int depth_sum;
    int qlimit;
    double hom_t;
    double het_t;
    double het_f;
};

struct RunMpile2SeqzConfig {
    std::string normal_path;
    std::string tumor_path;
    std::string tabix_bin;
    std::string samtools_bin;  // Deprecated compatibility field; ignored.
    std::string out_prefix;
    std::string reference_path;
    std::string reference_profile;
    std::vector<std::string> explicit_regions;
    std::string chromosome_selection;
    bool ignore_nonchr_contigs;
    int nproc;
    int depth_sum;
    int qlimit;
    double hom_t;
    double het_t;
    double het_f;
    int window;
    int gc_window;
};

struct RunMpile2SeqzResult {
    std::string selection_mode;
    std::vector<std::string> selected_chromosomes;
    std::vector<std::string> normal_chromosomes;
    std::vector<std::string> tumor_chromosomes;
    std::vector<std::string> ignored_normal_contigs;
    std::vector<std::string> ignored_tumor_contigs;
    std::vector<unsigned long long> partition_data_rows;
    std::vector<unsigned long long> partition_byte_sizes;
};

bool do_seqz(const PileupRecord& normal,
             const PileupRecord& tumor,
             int gc_value,
             const SeqzConfig& config,
             std::vector<std::string>* fields,
             bool* has_output,
             NativeError* error);

bool raw_seqz_lines(const std::vector<std::string>& normal_lines,
                    const std::vector<std::string>& tumor_lines,
                    const GCData& gc_data,
                    const SeqzConfig& config,
                    int gc_window,
                    std::vector<std::string>* out_lines,
                    NativeError* error);

bool binned_seqz(const std::vector<std::string>& input_lines,
                 int window,
                 std::vector<std::string>* out_chunks,
                 NativeError* error);

bool build_gc_windows_for_regions(const std::string& reference_path,
                                  int window,
                                  const std::vector<std::string>& regions,
                                  std::vector<GCData>* gc_windows,
                                  NativeError* error);

bool cleanup_partition_outputs(const std::string& prefix,
                               NativeError* error);

bool tabix_index_pileup(const std::string& tabix_bin,
                        const std::string& file_name,
                        NativeError* error);

bool tabix_list_chromosomes(const std::string& tabix_bin,
                            const std::string& file_name,
                            std::vector<std::string>* chromosomes,
                            NativeError* error);

bool prepare_parallel_prerequisites(const std::string& tabix_bin,
                                    const std::vector<std::string>& files,
                                    int nproc,
                                    NativeError* error);

void filter_auto_regions(const std::vector<std::string>& region_names,
                         bool ignore_nonchr_contigs,
                         std::vector<std::string>* kept,
                         std::vector<std::string>* ignored_noncanonical_chr,
                         std::vector<std::string>* ignored_nonchr);

bool parse_region_specs(const std::vector<std::string>& regions,
                        const std::string& source_label,
                        bool require_chr_prefix,
                        std::vector<ParsedRegion>* parsed,
                        NativeError* error);

bool resolve_region_selection(const std::vector<ParsedRegion>& normal_regions,
                              const std::vector<ParsedRegion>& tumor_regions,
                              const std::string& chromosome_selection,
                              const std::string& normal_label,
                              const std::string& tumor_label,
                              std::vector<ParsedRegion>* resolved,
                              NativeError* error);

bool write_binned_seqz(const std::vector<RegionTask>& tasks,
                       int nproc,
                       NativeError* error);

bool run_mpile2seqz_binning(const RunMpile2SeqzConfig& config,
                            NativeLogger* logger,
                            NativeError* error);

bool run_mpile2seqz_binning(const RunMpile2SeqzConfig& config,
                            RunMpile2SeqzResult* result,
                            NativeLogger* logger,
                            NativeError* error);

void emit_logs_to_stderr(const NativeLogger& logger);

}  // namespace sequenza_core
