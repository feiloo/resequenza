#include "sequenza_core/core.hpp"
#include "parsers.h"

#include <iostream>
#include <string>
#include <vector>

struct Case {
    std::string bases;
    std::string qualities;
    int depth;
    bool valid;
};

int main() {
    const std::vector<Case> cases = {
        {".,Aa", "IIII", 4, true},
        {"^].$", "I", 1, true},
        {"^$A", "I", 1, true},
        {".+11ACGTNacgtnA", "I", 1, true},
        {".+1A-1C$", "I", 1, true},
        {".+3A*#", "I", 1, true},
        {"*#><NnAa.,", "IIIIIIIIII", 10, true},
        {"*", "*", 0, true},
        {"", "", 0, true},
        {".", "I\n", 1, true},
        {".", "I\r\n", 1, true},
        // Some old producers report pre-filter depth; quality consumption,
        // rather than an equality to that header count, is the contract.
        {"..", "II", 3, true},
        {"....................", "I", 20, false},
        {".", "II", 1, false},
        {"<A", "I", 2, false},
        {"*A", "I", 2, false},
        {"#A", "I", 2, false},
        {".", "", 1, false},
        {"", "", 1, false},
        {".", "I", -1, false},
        {".", "I", 0, false},
        {"^", "I", 1, false},
        {"^I", "I", 1, false},
        {"^ .", "I", 1, false},
        {"$.", "I", 1, false},
        {".$$", "I", 1, false},
        {"+1A", "I", 1, false},
        {".+", "I", 1, false},
        {".+A", "I", 1, false},
        {".+0", "I", 1, false},
        {".+2A", "I", 1, false},
        {".+999999999999999999999999999A", "I", 1, false},
        {".+1$", "I", 1, false},
        {".-1*", "I", 1, false},
        {"?", "I", 1, false},
        {".", " ", 1, false},
        {"..", "I\nI", 2, false},
        {std::string(".\0A", 3), "III", 3, false},
        {"..", std::string("I\0", 2), 2, false},
    };
    for (size_t i = 0; i < cases.size(); ++i) {
        const auto& test = cases[i];
        const char* error = pileup_validate(test.bases.data(), test.bases.size(),
            test.qualities.data(), test.qualities.size(), test.depth);
        if ((error == nullptr) != test.valid) {
            std::cerr << "grammar case " << i << " failed: "
                      << (error ? error : "invalid record accepted") << '\n';
            return 1;
        }
    }

    // Direct native entry points must reject corruption even below depth_sum.
    sequenza_core::PileupRecord normal{"chr1", 101, 'A', 20, std::string(20, '.'), "I"};
    sequenza_core::PileupRecord tumor = normal;
    tumor.quality = std::string(20, 'I');
    sequenza_core::SeqzConfig config{1000, 53, 0.9, 0.25, -0.2};
    sequenza_core::NativeError error;
    std::vector<std::string> fields;
    bool has_output = false;
    if (sequenza_core::do_seqz(normal, tumor, 50, config, &fields, &has_output, &error) ||
        has_output || error.type_name != "ValueError" ||
        error.message.find("truncated qualities") == std::string::npos) {
        std::cerr << "do_seqz did not reject truncated qualities before filtering\n";
        return 1;
    }
    const std::string bad = "chr1\t101\tA\t20\t" + normal.pileup + "\tI\n";
    const std::string good = "chr1\t101\tA\t20\t" + tumor.pileup + "\t" + tumor.quality + "\n";
    const sequenza_core::GCData gc{"chr1", {100}, {50}};
    if (sequenza_core::raw_seqz_lines({bad}, {good}, gc, config, 100, &fields, &error) ||
        error.type_name != "ValueError") {
        std::cerr << "raw_seqz_lines accepted malformed input\n";
        return 1;
    }
    std::cout << cases.size() << " grammar cases and both native entry points passed\n";
    return 0;
}
