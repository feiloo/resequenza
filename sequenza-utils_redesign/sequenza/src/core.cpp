#include "core.hpp"
#include "core_internal.hpp"

#include <cstdio>

bool run_mpile2seqz_binning_core(const RunMpile2SeqzConfig& config,
                                 NativeLogger* logger,
                                 NativeError* error) {
    return run_mpile2seqz_binning_impl(config, logger, error);
}

void emit_native_logs_to_stderr(const NativeLogger& logger) {
    for (const NativeLogMessage& message : logger.messages) {
        if (message.level == NativeLogLevel::Warning) {
            std::fprintf(stderr, "WARNING: %s\n", message.message.c_str());
        } else if (message.level == NativeLogLevel::Info) {
            std::fprintf(stderr, "INFO: %s\n", message.message.c_str());
        }
    }
}
