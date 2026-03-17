#pragma once

#include <string>
#include <vector>

namespace sequenza_core {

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

bool run_mpile2seqz_binning(const RunMpile2SeqzConfig& config,
                            NativeLogger* logger,
                            NativeError* error);

void emit_logs_to_stderr(const NativeLogger& logger);

}  // namespace sequenza_core
