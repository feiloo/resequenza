#ifndef __parsers_h_
#define __parsers_h_

#include <stddef.h>

// Validate the standard six-column mpileup base/quality grammar before counting
// or applying coverage filters. Returns a static diagnostic, or NULL on success.
const char* pileup_validate(const char* pileup, size_t pileup_len,
    const char* quality, size_t quality_len, int depth);

void pileup_parse(int nucleot_list[4], int strand_list[4], char* pileup,
    char* quality, int depth, char reference, int qlimit,
    int noend, int nostart);

#endif
