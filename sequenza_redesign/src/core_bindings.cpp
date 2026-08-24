#include <R.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "sequenza_core/core.hpp"

namespace {

std::string as_cpp_string(SEXP value, const char* name) {
    if (TYPEOF(value) != STRSXP || Rf_length(value) != 1) {
        throw std::invalid_argument(std::string(name) + " must be a scalar character value");
    }
    SEXP item = STRING_ELT(value, 0);
    if (item == NA_STRING) {
        throw std::invalid_argument(std::string(name) + " must not be NA");
    }
    return std::string(CHAR(item));
}

std::vector<std::string> as_cpp_strings(SEXP value, const char* name) {
    if (TYPEOF(value) != STRSXP) {
        throw std::invalid_argument(std::string(name) + " must be a character vector");
    }
    std::vector<std::string> out;
    out.reserve(static_cast<size_t>(Rf_length(value)));
    for (R_xlen_t i = 0; i < XLENGTH(value); ++i) {
        SEXP item = STRING_ELT(value, i);
        if (item == NA_STRING) {
            throw std::invalid_argument(std::string(name) + " must not contain NA");
        }
        out.emplace_back(CHAR(item));
    }
    return out;
}

bool as_cpp_bool(SEXP value, const char* name) {
    if (TYPEOF(value) != LGLSXP || Rf_length(value) != 1 || LOGICAL(value)[0] == NA_LOGICAL) {
        throw std::invalid_argument(std::string(name) + " must be a single TRUE/FALSE value");
    }
    return LOGICAL(value)[0] != 0;
}

int as_cpp_int(SEXP value, const char* name) {
    if (TYPEOF(value) != INTSXP || Rf_length(value) != 1 || INTEGER(value)[0] == NA_INTEGER) {
        throw std::invalid_argument(std::string(name) + " must be a single integer value");
    }
    return INTEGER(value)[0];
}

double as_cpp_double(SEXP value, const char* name) {
    if (TYPEOF(value) != REALSXP || Rf_length(value) != 1 || !R_finite(REAL(value)[0])) {
        throw std::invalid_argument(std::string(name) + " must be a single finite numeric value");
    }
    return REAL(value)[0];
}

SEXP make_character_vector(const std::vector<std::string>& values) {
    SEXP out = PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(values.size())));
    for (R_xlen_t i = 0; i < static_cast<R_xlen_t>(values.size()); ++i) {
        SET_STRING_ELT(out, i, Rf_mkChar(values[static_cast<size_t>(i)].c_str()));
    }
    UNPROTECT(1);
    return out;
}

SEXP make_numeric_vector(const std::vector<unsigned long long>& values) {
    SEXP out = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(values.size())));
    for (R_xlen_t i = 0; i < static_cast<R_xlen_t>(values.size()); ++i) {
        REAL(out)[i] = static_cast<double>(values[static_cast<size_t>(i)]);
    }
    UNPROTECT(1);
    return out;
}

SEXP make_named_list(SEXP info,
                     SEXP warnings,
                     SEXP out_prefix,
                     SEXP selection_mode,
                     SEXP selected_chromosomes,
                     SEXP normal_chromosomes,
                     SEXP tumor_chromosomes,
                     SEXP ignored_normal_contigs,
                     SEXP ignored_tumor_contigs,
                     SEXP partition_data_rows,
                     SEXP partition_byte_sizes) {
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 11));
    SET_VECTOR_ELT(out, 0, info);
    SET_VECTOR_ELT(out, 1, warnings);
    SET_VECTOR_ELT(out, 2, out_prefix);
    SET_VECTOR_ELT(out, 3, selection_mode);
    SET_VECTOR_ELT(out, 4, selected_chromosomes);
    SET_VECTOR_ELT(out, 5, normal_chromosomes);
    SET_VECTOR_ELT(out, 6, tumor_chromosomes);
    SET_VECTOR_ELT(out, 7, ignored_normal_contigs);
    SET_VECTOR_ELT(out, 8, ignored_tumor_contigs);
    SET_VECTOR_ELT(out, 9, partition_data_rows);
    SET_VECTOR_ELT(out, 10, partition_byte_sizes);

    SEXP names = PROTECT(Rf_allocVector(STRSXP, 11));
    SET_STRING_ELT(names, 0, Rf_mkChar("info"));
    SET_STRING_ELT(names, 1, Rf_mkChar("warnings"));
    SET_STRING_ELT(names, 2, Rf_mkChar("out_prefix"));
    SET_STRING_ELT(names, 3, Rf_mkChar("selection_mode"));
    SET_STRING_ELT(names, 4, Rf_mkChar("selected_chromosomes"));
    SET_STRING_ELT(names, 5, Rf_mkChar("normal_chromosomes"));
    SET_STRING_ELT(names, 6, Rf_mkChar("tumor_chromosomes"));
    SET_STRING_ELT(names, 7, Rf_mkChar("ignored_normal_contigs"));
    SET_STRING_ELT(names, 8, Rf_mkChar("ignored_tumor_contigs"));
    SET_STRING_ELT(names, 9, Rf_mkChar("partition_data_rows"));
    SET_STRING_ELT(names, 10, Rf_mkChar("partition_byte_sizes"));
    Rf_setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(2);
    return out;
}

SEXP run_mpile2seqz_binning_impl(
    SEXP normalSEXP,
    SEXP tumorSEXP,
    SEXP tabixSEXP,
    SEXP outPrefixSEXP,
    SEXP referenceSEXP,
    SEXP regionsSEXP,
    SEXP verboseSEXP,
    SEXP ignoreNonchrContigsSEXP,
    SEXP chromosomeSelectionSEXP,
    SEXP nprocSEXP,
    SEXP depthSumSEXP,
    SEXP qlimitSEXP,
    SEXP homTSEXP,
    SEXP hetTSEXP,
    SEXP hetFSEXP,
    SEXP windowSEXP,
    SEXP gcWindowSEXP,
    SEXP samtoolsSEXP,
    SEXP referenceProfileSEXP) {
    sequenza_core::RunMpile2SeqzConfig config{};
    config.normal_path = as_cpp_string(normalSEXP, "normal");
    config.tumor_path = as_cpp_string(tumorSEXP, "tumor");
    config.tabix_bin = as_cpp_string(tabixSEXP, "tabix");
    config.samtools_bin = as_cpp_string(samtoolsSEXP, "samtools");
    config.out_prefix = as_cpp_string(outPrefixSEXP, "out_prefix");
    config.reference_path = as_cpp_string(referenceSEXP, "reference");
    config.reference_profile =
        as_cpp_string(referenceProfileSEXP, "reference_profile");
    config.explicit_regions = as_cpp_strings(regionsSEXP, "regions");
    config.ignore_nonchr_contigs = as_cpp_bool(ignoreNonchrContigsSEXP, "ignore_nonchr_contigs");
    config.chromosome_selection = as_cpp_string(chromosomeSelectionSEXP, "chromosome_selection");
    config.nproc = as_cpp_int(nprocSEXP, "nproc");
    config.depth_sum = as_cpp_int(depthSumSEXP, "depth_sum");
    config.qlimit = as_cpp_int(qlimitSEXP, "qlimit");
    config.hom_t = as_cpp_double(homTSEXP, "hom_t");
    config.het_t = as_cpp_double(hetTSEXP, "het_t");
    config.het_f = as_cpp_double(hetFSEXP, "het_f");
    config.window = as_cpp_int(windowSEXP, "window");
    config.gc_window = as_cpp_int(gcWindowSEXP, "gc_window");

    sequenza_core::NativeLogger logger{};
    logger.verbose = as_cpp_bool(verboseSEXP, "verbose");
    sequenza_core::NativeError native_error;
    sequenza_core::RunMpile2SeqzResult native_result;
    if (!sequenza_core::run_mpile2seqz_binning(
            config, &native_result, &logger, &native_error)) {
        throw std::runtime_error(
            "[" + native_error.type_name + "] " + native_error.message);
    }

    std::vector<std::string> info_messages;
    std::vector<std::string> warning_messages;
    for (const auto& message : logger.messages) {
        if (message.level == sequenza_core::NativeLogLevel::Warning) {
            warning_messages.push_back(message.message);
        } else {
            info_messages.push_back(message.message);
        }
    }

    SEXP info = PROTECT(make_character_vector(info_messages));
    SEXP warnings = PROTECT(make_character_vector(warning_messages));
    SEXP out_prefix = PROTECT(Rf_mkString(config.out_prefix.c_str()));
    SEXP selection_mode = PROTECT(Rf_mkString(native_result.selection_mode.c_str()));
    SEXP selected_chromosomes =
        PROTECT(make_character_vector(native_result.selected_chromosomes));
    SEXP normal_chromosomes =
        PROTECT(make_character_vector(native_result.normal_chromosomes));
    SEXP tumor_chromosomes =
        PROTECT(make_character_vector(native_result.tumor_chromosomes));
    SEXP ignored_normal_contigs =
        PROTECT(make_character_vector(native_result.ignored_normal_contigs));
    SEXP ignored_tumor_contigs =
        PROTECT(make_character_vector(native_result.ignored_tumor_contigs));
    SEXP partition_data_rows =
        PROTECT(make_numeric_vector(native_result.partition_data_rows));
    SEXP partition_byte_sizes =
        PROTECT(make_numeric_vector(native_result.partition_byte_sizes));
    SEXP result = PROTECT(make_named_list(
        info,
        warnings,
        out_prefix,
        selection_mode,
        selected_chromosomes,
        normal_chromosomes,
        tumor_chromosomes,
        ignored_normal_contigs,
        ignored_tumor_contigs,
        partition_data_rows,
        partition_byte_sizes));
    UNPROTECT(12);
    return result;
}

}  // namespace

extern "C" SEXP _sequenza_sequenza_core_run_mpile2seqz_binning(
    SEXP normalSEXP,
    SEXP tumorSEXP,
    SEXP tabixSEXP,
    SEXP outPrefixSEXP,
    SEXP referenceSEXP,
    SEXP regionsSEXP,
    SEXP verboseSEXP,
    SEXP ignoreNonchrContigsSEXP,
    SEXP chromosomeSelectionSEXP,
    SEXP nprocSEXP,
    SEXP depthSumSEXP,
    SEXP qlimitSEXP,
    SEXP homTSEXP,
    SEXP hetTSEXP,
    SEXP hetFSEXP,
    SEXP windowSEXP,
    SEXP gcWindowSEXP,
    SEXP samtoolsSEXP,
    SEXP referenceProfileSEXP) {
    SEXP result = R_NilValue;
    bool failed = false;
    char error_message[4096] = {0};

    try {
        result = run_mpile2seqz_binning_impl(
            normalSEXP,
            tumorSEXP,
            tabixSEXP,
            outPrefixSEXP,
            referenceSEXP,
            regionsSEXP,
            verboseSEXP,
            ignoreNonchrContigsSEXP,
            chromosomeSelectionSEXP,
            nprocSEXP,
            depthSumSEXP,
            qlimitSEXP,
            homTSEXP,
            hetTSEXP,
            hetFSEXP,
            windowSEXP,
            gcWindowSEXP,
            samtoolsSEXP,
            referenceProfileSEXP);
    } catch (const std::exception& exc) {
        std::snprintf(error_message, sizeof(error_message), "%s", exc.what());
        failed = true;
    } catch (...) {
        std::snprintf(
            error_message,
            sizeof(error_message),
            "%s",
            "unknown C++ error in sequenza_core_run_mpile2seqz_binning");
        failed = true;
    }

    // No non-trivial C++ objects are alive when R performs its non-local jump.
    if (failed) {
        Rf_error("%s", error_message);
    }
    return result;
}

static const R_CallMethodDef call_methods[] = {
    {
        "_sequenza_sequenza_core_run_mpile2seqz_binning",
        reinterpret_cast<DL_FUNC>(&_sequenza_sequenza_core_run_mpile2seqz_binning),
        19
    },
    {nullptr, nullptr, 0}
};

extern "C" void R_init_sequenza(DllInfo* dll) {
    R_registerRoutines(dll, nullptr, call_methods, nullptr, nullptr);
    R_useDynamicSymbols(dll, FALSE);
}
