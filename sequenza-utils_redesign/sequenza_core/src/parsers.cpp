#include "parsers.h"
#include <limits.h>
#include <string.h>

namespace {

bool is_nucleotide(char base) {
    return base == 'A' || base == 'C' || base == 'G' || base == 'T' ||
           base == 'N' || base == 'a' || base == 'c' || base == 'g' ||
           base == 't' || base == 'n';
}

bool is_quality(char value) {
    return value >= '!' && value <= '~';
}

}  // namespace

const char* pileup_validate(const char* pileup, size_t pileup_len,
    const char* quality, size_t quality_len, int depth)
{
    if (pileup == NULL || quality == NULL || depth < 0) {
        return "invalid pileup bases, qualities, or negative depth";
    }
    // The Python API historically accepts the last column straight from a
    // text line. Strip only a terminal line ending, never quality characters.
    if (quality_len > 0 && quality[quality_len - 1] == '\n') --quality_len;
    if (quality_len > 0 && quality[quality_len - 1] == '\r') --quality_len;
    if (pileup_len > INT_MAX || quality_len > INT_MAX) {
        return "pileup record exceeds the supported parser length";
    }
    if (depth == 0) {
        if ((pileup_len == 0 && quality_len == 0) ||
            (pileup_len == 1 && pileup[0] == '*' &&
             quality_len == 1 && quality[0] == '*')) {
            return NULL;
        }
        return "zero-depth pileup must have empty fields or '*' placeholders";
    }
    if (pileup_len == 0) {
        return "nonzero-depth pileup has no base observations";
    }

    size_t n = 0;
    size_t observations = 0;
    while (n < pileup_len) {
        if (pileup[n] == '^') {
            if (pileup_len - n < 3 || !is_quality(pileup[n + 1])) {
                return "invalid or truncated pileup read-start marker";
            }
            n += 2;  // Read-start mapping quality does not consume a base quality.
        }
        const char base = pileup[n++];
        if (!is_nucleotide(base) && base != '.' && base != ',' &&
            base != '<' && base != '>' && base != '*' && base != '#') {
            return "invalid pileup base or misplaced read/indel marker";
        }
        if (observations >= quality_len) {
            return "pileup base-quality count mismatch: truncated qualities";
        }
        if (!is_quality(quality[observations++])) {
            return "invalid pileup base-quality character";
        }

        while (n < pileup_len && (pileup[n] == '+' || pileup[n] == '-')) {
            const bool insertion = pileup[n++] == '+';
            const size_t digits_start = n;
            size_t length = 0;
            while (n < pileup_len && pileup[n] >= '0' && pileup[n] <= '9') {
                const size_t digit = static_cast<size_t>(pileup[n++] - '0');
                // Bound before multiplication: even an overflowing or enormous
                // declared indel must fail, never wrap or be silently truncated.
                if (length > pileup_len / 10 ||
                    (length == pileup_len / 10 && digit > pileup_len % 10)) {
                    return "pileup indel length exceeds the available bases";
                }
                length = length * 10 + digit;
            }
            if (n == digits_start || length == 0 || length > pileup_len - n) {
                return "invalid or truncated pileup indel length/payload";
            }
            for (size_t end = n + length; n < end; ++n) {
                if (!is_nucleotide(pileup[n]) &&
                    !(insertion && (pileup[n] == '*' || pileup[n] == '#'))) {
                    return "invalid pileup indel payload";
                }
            }
        }
        if (n < pileup_len && pileup[n] == '$') ++n;
    }
    if (observations != quality_len) {
        return "pileup base-quality count mismatch: excess qualities";
    }
    // Do not equate depth with high-quality nucleotide counts: skips, deletions,
    // and ambiguous bases consume qualities too, and old producers may report
    // depth before filtering. The bases/qualities themselves must agree exactly.
    return NULL;
}

int get_index(char a)
{
    int i = -1;
    if (a == 'A') {
        i = 0;
    } else if (a == 'C') {
        i = 1;
    } else if (a == 'G') {
        i = 2;
    } else if (a == 'T') {
        i = 3;
    } else if (a == 'a') {
        i = 4;
    } else if (a == 'c') {
        i = 5;
    } else if (a == 'g') {
        i = 6;
    } else if (a == 't') {
        i = 7;
    } else if (a == '$') {
        i = 8;
    } else if (a == '*' || a == '#') {
        i = 9;
    } else if (a == 'N') {
        i = 10;
    } else if (a == 'n') {
        i = 11;
    } else if (a == '-') {
        i = 12;
    } else if (a == '+') {
        i = 13;
    }
    return i;
}

char get_lower(char nt) {
    if (nt == 'A') {
        nt = 'a';
    } else if (nt == 'C') {
        nt = 'c';
    } else if (nt == 'G') {
        nt = 'g';
    } else if (nt == 'T') {
        nt = 't';
    } else if (nt == 'N') {
        nt = 'n';
    }
   return nt;
}

int is_number (char a) {
    int i = 0;
    if (a == '0') {
        i = 1;
    } else if (a == '1') {
        i = 1;
    } else if (a == '2') {
        i = 1;
    } else if (a == '3') {
        i = 1;
    } else if (a == '4') {
        i = 1;
    } else if (a == '5') {
        i = 1;
    } else if (a == '6') {
        i = 1;
    } else if (a == '7') {
        i = 1;
    } else if (a == '8') {
        i = 1;
    } else if (a == '9') {
        i = 1;
    }
    return i;
}

void pileup_parse(int nucleot_list[4], int strand_list[4],
    char* pileup, char* quality, int depth, char reference,
    int qlimit, int noend, int nostart)
{
    (void)depth;

    if (pileup == NULL || quality == NULL) {
        return;
    }

    char rev_reference;
    int n, q, last_base, offset, indel, step;
    int pileup_len = (int)strlen(pileup);
    int quality_len = (int)strlen(quality);
    n = 0;
    q = 0;
    last_base = -1;

   rev_reference = get_lower(reference);

    while (n < pileup_len) {
        char base = pileup[n];
        if (base == '^') {
            if (nostart == 0) {
                if (n + 2 >= pileup_len) {
                    break;
                }
                n += 2;
                base = pileup[n];
            } else {
                n += 3;
                if (q < quality_len) {
                    q += 1;
                }
                continue;
            }
        }
        if (base == '.') {
            base = reference;
        } else if( base == ',') {
            base = rev_reference;
        }
        if (base == '<' || base == '>') {
            // Reference skips carry a quality value but are not nucleotide calls.
            last_base = -1;
            n += 1;
            if (q < quality_len) {
                q += 1;
            }
            continue;
        }
        int index = get_index(base);
        int qual = -1;
        if (q < quality_len) {
            qual = (unsigned char)quality[q];
        }
        if (index < 0) {
            n += 1;
        } else if (index < 4){
            if (qual >= qlimit) {
                last_base = index;
                nucleot_list[index] += 1;
                strand_list[index] += 1;
            } else {
                last_base = -1;
            }
            n += 1;
            if (q < quality_len) {
                q += 1;
            }
        } else if (index < 8) {
            if (qual >= qlimit) {
                last_base = index;
                nucleot_list[index - 4] += 1;
            } else {
                last_base = -1;
            }
            n += 1;
            if (q < quality_len) {
                q += 1;
            }
        } else if (index == 8) {
            if (noend == 1) {
                if (last_base > -1) {
                    if (last_base < 4) {
                        nucleot_list[last_base] -= 1;
                        strand_list[last_base]  -= 1;
                    } else {
                        nucleot_list[last_base - 4] -= 1;
                    }
                }
            }
            last_base = -1;
            n += 1;
        } else if (index >= 9 && index <= 11) {
            last_base = -1;
            n += 1;
            if (q < quality_len) {
                q += 1;
            }
        } else if (index > 11) {
            offset = n + 1;
            indel = 0;
            step = 0;
            for(;;) {
                if (offset >= pileup_len) {
                    break;
                }
                if (is_number(pileup[offset])) {
                    if (indel == 0) {
                        step = pileup[offset] - '0';
                    } else {
                        step = (step * 10) + (int)(pileup[offset] - '0');
                    }
                    indel += 1;
                    offset += 1;
                } else {
                    break;
                }
            }
            if (indel == 0) {
                n += 1;
                continue;
            }
            n = step + offset;
            if (n > pileup_len) {
                n = pileup_len;
            }
            indel = 0;
        }
    }
}
