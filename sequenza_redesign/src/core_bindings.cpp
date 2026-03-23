#include <R.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

#include <string>
#include <vector>

#include "sequenza_core/core.hpp"

namespace {

std::string as_cpp_string(SEXP value, const char* name) {
    if (TYPEOF(value) != STRSXP || Rf_length(value) != 1) {
        Rf_error("%s must be a scalar character value", name);
    }
    SEXP item = STRING_ELT(value, 0);
    if (item == NA_STRING) {
        Rf_error("%s must not be NA", name);
    }
    return std::string(CHAR(item));
}

std::vector<std::string> as_cpp_strings(SEXP value, const char* name) {
    if (TYPEOF(value) != STRSXP) {
        Rf_error("%s must be a character vector", name);
    }
    std::vector<std::string> out;
    out.reserve(static_cast<size_t>(Rf_length(value)));
    for (R_xlen_t i = 0; i < XLENGTH(value); ++i) {
        SEXP item = STRING_ELT(value, i);
        if (item == NA_STRING) {
            Rf_error("%s must not contain NA", name);
        }
        out.emplace_back(CHAR(item));
    }
    return out;
}

bool as_cpp_bool(SEXP value, const char* name) {
    if (TYPEOF(value) != LGLSXP || Rf_length(value) != 1 || LOGICAL(value)[0] == NA_LOGICAL) {
        Rf_error("%s must be a single TRUE/FALSE value", name);
    }
    return LOGICAL(value)[0] != 0;
}

int as_cpp_int(SEXP value, const char* name) {
    if (TYPEOF(value) != INTSXP || Rf_length(value) != 1 || INTEGER(value)[0] == NA_INTEGER) {
        Rf_error("%s must be a single integer value", name);
    }
    return INTEGER(value)[0];
}

double as_cpp_double(SEXP value, const char* name) {
    if (TYPEOF(value) != REALSXP || Rf_length(value) != 1 || !R_finite(REAL(value)[0])) {
        Rf_error("%s must be a single finite numeric value", name);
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

SEXP make_named_list(SEXP info, SEXP warnings, SEXP out_prefix) {
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(out, 0, info);
    SET_VECTOR_ELT(out, 1, warnings);
    SET_VECTOR_ELT(out, 2, out_prefix);

    SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_STRING_ELT(names, 0, Rf_mkChar("info"));
    SET_STRING_ELT(names, 1, Rf_mkChar("warnings"));
    SET_STRING_ELT(names, 2, Rf_mkChar("out_prefix"));
    Rf_setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(2);
    return out;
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
    SEXP gcWindowSEXP) {
    try {
        sequenza_core::RunMpile2SeqzConfig config{};
        config.normal_path = as_cpp_string(normalSEXP, "normal");
        config.tumor_path = as_cpp_string(tumorSEXP, "tumor");
        config.tabix_bin = as_cpp_string(tabixSEXP, "tabix");
        config.out_prefix = as_cpp_string(outPrefixSEXP, "out_prefix");
        config.reference_path = as_cpp_string(referenceSEXP, "reference");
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
        if (!sequenza_core::run_mpile2seqz_binning(config, &logger, &native_error)) {
            Rf_error("[%s] %s", native_error.type_name.c_str(), native_error.message.c_str());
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
        SEXP result = PROTECT(make_named_list(info, warnings, out_prefix));
        UNPROTECT(4);
        return result;
    } catch (const std::exception& exc) {
        Rf_error("%s", exc.what());
    } catch (...) {
        Rf_error("unknown C++ error in sequenza_core_run_mpile2seqz_binning");
    }
    return R_NilValue;
}

static const R_CallMethodDef call_methods[] = {
    {
        "_sequenza_sequenza_core_run_mpile2seqz_binning",
        reinterpret_cast<DL_FUNC>(&_sequenza_sequenza_core_run_mpile2seqz_binning),
        17
    },
    {nullptr, nullptr, 0}
};

extern "C" void R_init_sequenza(DllInfo* dll) {
    R_registerRoutines(dll, nullptr, call_methods, nullptr, nullptr);
    R_useDynamicSymbols(dll, FALSE);
}
