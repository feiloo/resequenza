#include "sequenza_core/core.hpp"

#include <iostream>
#include <string>
#include <vector>

namespace {

std::vector<std::string> autosomes() {
    std::vector<std::string> chromosomes;
    for (int chromosome = 1; chromosome <= 22; ++chromosome) {
        chromosomes.push_back("chr" + std::to_string(chromosome));
    }
    return chromosomes;
}

std::vector<sequenza_core::ParsedRegion> regions(
        const std::vector<std::string>& chromosomes) {
    std::vector<sequenza_core::ParsedRegion> parsed;
    for (const std::string& chromosome : chromosomes) {
        parsed.push_back({chromosome, chromosome});
    }
    return parsed;
}

bool expect_selection(const std::vector<std::string>& normal,
                      const std::vector<std::string>& tumor,
                      const std::vector<std::string>& expected) {
    std::vector<sequenza_core::ParsedRegion> resolved;
    sequenza_core::NativeError error;
    if (!sequenza_core::resolve_region_selection(
            regions(normal),
            regions(tumor),
            "canonical24",
            "normal",
            "tumor",
            &resolved,
            &error)) {
        std::cerr << "unexpected canonical24 failure: " << error.message << '\n';
        return false;
    }
    if (resolved.size() != expected.size()) {
        std::cerr << "resolved " << resolved.size() << " chromosomes; expected "
                  << expected.size() << '\n';
        return false;
    }
    for (size_t i = 0; i < expected.size(); ++i) {
        if (resolved[i].chromosome != expected[i]) {
            std::cerr << "selection mismatch at index " << i << ": got "
                      << resolved[i].chromosome << ", expected " << expected[i]
                      << '\n';
            return false;
        }
    }
    return true;
}

}  // namespace

int main() {
    const std::vector<std::string> autosome_set = autosomes();

    std::vector<std::string> female = autosome_set;
    female.push_back("chrX");
    if (!expect_selection(female, female, female)) {
        return 1;
    }
    if (!expect_selection(autosome_set, autosome_set, autosome_set)) {
        return 1;
    }

    std::vector<std::string> male = female;
    male.push_back("chrY");
    if (!expect_selection(male, male, male)) {
        return 1;
    }
    if (!expect_selection(male, female, female)) {
        return 1;
    }

    std::vector<std::string> missing_autosome = female;
    missing_autosome.erase(missing_autosome.begin() + 21);
    std::vector<sequenza_core::ParsedRegion> resolved;
    sequenza_core::NativeError error;
    if (sequenza_core::resolve_region_selection(
            regions(missing_autosome),
            regions(female),
            "canonical24",
            "normal",
            "tumor",
            &resolved,
            &error)) {
        std::cerr << "canonical24 accepted an input missing chr22\n";
        return 1;
    }
    if (error.type_name != "ChromosomeSelectionError" ||
        error.message.find("chr22") == std::string::npos) {
        std::cerr << "missing-autosome error lacks the expected diagnostic\n";
        return 1;
    }

    return 0;
}
