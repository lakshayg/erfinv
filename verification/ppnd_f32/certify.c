/*
 * Certify binary32 probabilities p in (0, 1).
 *
 * Let Phi be the exact standard normal CDF and q* its inverse at p.
 * Phi is increasing, so comparing Phi(y) with p tells us which side of
 * q* the candidate y lies on. Start at ppnd_f32(p), then visit adjacent
 * floats toward q* until we reach or cross it. The original result and
 * the last candidate enclose q*; save both plus the number of steps.
 *
 * This program handles chunk files and resuming itself. Each completed
 * chunk is a headerless binary file. See CERTIFY.md for commands and format.
 */
#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <mpfr.h>
#include "ppnd.h"

#define UNLIKELY(x) __builtin_expect(!!(x), 0)

_Static_assert(sizeof(float) == 4 && FLT_RADIX == 2 && FLT_MANT_DIG == 24 &&
               FLT_MIN_EXP == -125 && FLT_MAX_EXP == 128,
               "IEEE binary32 required");

/* The upper bits of each positive input select its chunk: bits >> 20.
 * Valid indices are 0x000 through 0x3f7. Only the first chunk is short,
 * because the zero input is excluded. One fixed buffer holds a full chunk.
 */
enum {
    CHUNK_BITS = 20,
    CHUNK_COUNT = 0x3f8,
    CHUNK_CAPACITY = 1 << CHUNK_BITS
};

/* Write these records directly. Assertions make the on-disk layout explicit
 * without nonstandard packed structs or unaligned float fields.
 */
struct record {
    float input;
    float output;
    float endpoint;
    uint32_t steps;
};

_Static_assert(sizeof(struct record) == 16, "Records must have no padding");
_Static_assert(offsetof(struct record, input) == 0, "Unexpected input offset");
_Static_assert(offsetof(struct record, output) == 4, "Unexpected output offset");
_Static_assert(offsetof(struct record, endpoint) == 8, "Unexpected endpoint offset");
_Static_assert(offsetof(struct record, steps) == 12, "Unexpected steps offset");
_Static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__,
               "Direct record writes require little-endian storage");

static const mpfr_prec_t precisions[] = {
    96, 192
};
enum { PRECISION_COUNT = sizeof precisions / sizeof precisions[0] };

/* Reusable MPFR scratch values:
 * c_lo, c_hi: precomputed bounds on sqrt(1/2), one pair per precision.
 * a:          exact -y (also used to construct the exact constant 1/2).
 * lo, hi:     first bounds on -y/sqrt(2), then bounds on Phi(y).
 * target:     exact input probability p.
 */
struct context {
    mpfr_t c_lo[PRECISION_COUNT];
    mpfr_t c_hi[PRECISION_COUNT];
    mpfr_t lo;
    mpfr_t hi;
    mpfr_t a;
    mpfr_t target;
};

/* Precompute each constant at its destination precision. The source 1/2
 * is exact even at the initial scratch precision, so both square-root
 * bounds are rigorous at every precision in the table.
 */
static void context_init(struct context *c) {
    mpfr_inits2(precisions[0], c->lo, c->hi, c->a, c->target, (mpfr_ptr)0);
    mpfr_set_ui_2exp(c->a, 1, -1, MPFR_RNDN);
    for (int i = 0; i < PRECISION_COUNT; ++i) {
        mpfr_init2(c->c_lo[i], precisions[i]);
        mpfr_init2(c->c_hi[i], precisions[i]);
        mpfr_sqrt(c->c_lo[i], c->a, MPFR_RNDD);
        mpfr_sqrt(c->c_hi[i], c->a, MPFR_RNDU);
    }
}

static void context_clear(struct context *c) {
    for (int i = 0; i < PRECISION_COUNT; ++i) {
        mpfr_clear(c->c_lo[i]);
        mpfr_clear(c->c_hi[i]);
    }
    mpfr_clears(c->lo, c->hi, c->a, c->target, (mpfr_ptr)0);
}

/*
 * Return -1, 0, or +1 for the sign of the EXACT Phi(y)-p.
 * Return 2 if we cannot certify the comparison; this is never an answer.
 *
 * Evaluate Phi(y) = erfc(-y / sqrt(2)) / 2 directly, enclosing every
 * operation with directed rounding. RNDD rounds downward, RNDU upward,
 * and RNDN to nearest. All binary32 inputs are exact at these precisions.
 */
static int compare(struct context *c, float y, float p) {
    if (UNLIKELY(isinf(y))) return y > 0 ? 1 : -1;
    if (UNLIKELY(isnan(y))) return 2;
    /* If the interval overlaps p, recompute at twice the precision.
     * Overlap is inconclusive, not evidence of equality.
     */
    for (int i = 0; i < PRECISION_COUNT; ++i) {
        mpfr_prec_t prec = precisions[i];
        /* set_prec discards old values; rebuild every value below. */
        mpfr_set_prec(c->lo, prec);
        mpfr_set_prec(c->hi, prec);
        mpfr_set_prec(c->a, prec);
        mpfr_set_prec(c->target, prec);

        mpfr_set_flt(c->a, -y, MPFR_RNDN);
        mpfr_set_flt(c->target, p, MPFR_RNDN);

        /* Bound the argument z = (-y)*c. Multiplication by a negative
         * number reverses inequalities, so it swaps which bound on c
         * supplies the lower and upper product. This is just interval
         * multiplication; the CDF formula is the same for every y.
         */
        if (mpfr_sgn(c->a) < 0) {
            mpfr_mul(c->lo, c->a, c->c_hi[i], MPFR_RNDD);
            mpfr_mul(c->hi, c->a, c->c_lo[i], MPFR_RNDU);
        } else {
            mpfr_mul(c->lo, c->a, c->c_lo[i], MPFR_RNDD);
            mpfr_mul(c->hi, c->a, c->c_hi[i], MPFR_RNDU);
        }

        /* erfc decreases: the upper argument gives the lower CDF bound.
         * Swap the argument endpoints, then round erfc and division
         * outward. The resulting lo <= Phi(y) <= hi is certified.
         */
        mpfr_swap(c->lo, c->hi);
        mpfr_erfc(c->lo, c->lo, MPFR_RNDD);
        mpfr_div_2ui(c->lo, c->lo, 1, MPFR_RNDD);
        /* A lower bound above p proves Phi(y)>p by itself. Avoid the
         * second erfc evaluation unless the upper bound is needed.
         */
        if (mpfr_cmp(c->lo, c->target) > 0) return 1;

        mpfr_erfc(c->hi, c->hi, MPFR_RNDU);
        mpfr_div_2ui(c->hi, c->hi, 1, MPFR_RNDU);

        if (mpfr_cmp(c->hi, c->target) < 0) return -1;
        /* Equality is proved only when both bounds equal p exactly.
         * In particular y=0 gives erfc(0)/2 = 1/2 exactly.
         */
        if (mpfr_equal_p(c->lo, c->target) &&
            mpfr_equal_p(c->hi, c->target)) return 0;
    }
    return 2; /* Never accept an unresolved comparison. */
}

/* Populate the record buffer. Return zero only if every input is certified.
 * File creation and publication are the caller's responsibility.
 */
static int certify_chunk(struct context *c, uint32_t start, uint32_t stop,
                         struct record *records) {
    int status = 0;
    for (uint32_t bits = start; bits < stop; ++bits) {
        /* C union type punning reinterprets the enumerated binary32 bits;
         * an integer-to-float cast would instead change the numeric value.
         */
        union {
            uint32_t bits;
            float value;
        } input = {.bits = bits};
        float p = input.value;
        /* Keep the implementation output unchanged as one endpoint. */
        float output = ppnd_f32(p);
        float endpoint = output;
        uint32_t steps = 0;
        int initial = compare(c, output, p);
        int sign = initial;
        if (!isfinite(output) || sign == 2) goto failed;
        /* initial>0 means output is above q*, so step downward; otherwise
         * step upward. Continue while the candidate remains on the original
         * side. Stop at exact equality or the first crossing. This counts
         * adjacent-float steps, not distance from a rounded reference:
         * even a correctly rounded result will usually take one step.
         */
        while (sign != 0 && sign == initial) {
            if (steps == UINT32_MAX) goto failed;
            endpoint = nextafterf(endpoint, initial > 0 ? -INFINITY : INFINITY);
            ++steps;
            sign = compare(c, endpoint, p);
            if (sign == 2) goto failed;
        }
        /* q* is now between output and endpoint (either ordering).
         * The floats retain their exact binary32 representations on disk.
         */
        struct record *record = &records[bits - start];
        record->input = p;
        record->output = output;
        record->endpoint = endpoint;
        record->steps = steps;
        continue;
failed:
        /* No unresolved comparison may enter a completed certificate. */
        fprintf(stderr, "Certification failed at input 0x%08" PRIx32 "\n", bits);
        status = 1;
        break;
    }
    return status;
}

int main(int argc, char **argv) {
    if (argc != 2 || strcmp(argv[1], "--help") == 0) {
        fprintf(stderr, "Usage: %s HEX_PREFIX\n"
                "Certify one prefix (0x000 through 0x3f7) into HEX_PREFIX.bin\n"
                "in the current directory. The optional 0x prefix is accepted.\n",
                argv[0]);
        return argc == 2 ? 0 : 2;
    }
    /* The prefix is the first 12 bits of the 32-bit input pattern.
     * All prefixes are parsed as hexadecimal, with or without leading 0x.
     */
    char *end;
    errno = 0;
    unsigned long parsed = strtoul(argv[1], &end, 16);
    if (!isxdigit((unsigned char)argv[1][0]) || errno != 0 ||
        *end != '\0' || parsed >= CHUNK_COUNT) {
        fputs("Expected a hexadecimal prefix from 0x000 through 0x3f7\n", stderr);
        return 2;
    }
    uint32_t chunk = (uint32_t)parsed;
    char path[sizeof "0x000.bin"];
    char temporary[sizeof "0x000.bin.tmp"];
    snprintf(path, sizeof path, "0x%03" PRIx32 ".bin", chunk);
    snprintf(temporary, sizeof temporary, "%s.tmp", path);

    /* Completed filenames are trusted: no manifest or build checks.
     * Distinct prefixes have distinct output and temporary filenames.
     */
    struct stat info;
    if (stat(path, &info) == 0) {
        if (!S_ISREG(info.st_mode)) {
            fprintf(stderr, "Not a regular file: %s\n", path);
            return 1;
        }
        fprintf(stderr, "Skipping %s\n", path);
        return 0;
    }
    if (errno != ENOENT) {
        perror(path);
        return 1;
    }

    /* Each prefix covers 2^20 consecutive input patterns. Exclude zero
     * from prefix 0; prefix 0x3f7 ends at 1.0f (exclusive).
     */
    uint32_t first = chunk << CHUNK_BITS;
    uint32_t last = (chunk + 1) << CHUNK_BITS;
    if (first == 0) first = 1;
    /* A full chunk is 16 MiB: use static storage rather than the stack. */
    static struct record records[CHUNK_CAPACITY];
    struct context c;
    context_init(&c);
    fprintf(stderr, "Certifying %s\n", path);
    int status = certify_chunk(&c, first, last, records);
    context_clear(&c);
    /* Publish the buffer only after successful certification. The temporary
     * name prevents an interrupted write from looking like a completed file.
     */
    size_t output_size = (size_t)(last - first) * sizeof(struct record);
    if (status == 0) {
        FILE *file = fopen(temporary, "wb");
        if (file == NULL) {
            perror(temporary);
            status = 1;
        } else {
            /* One write for all little-endian records; there is no header. */
            if (fwrite(records, 1, output_size, file) != output_size) {
                perror("Writing chunk");
                status = 1;
            }
            if (fclose(file) != 0) {
                perror("Closing chunk");
                status = 1;
            }
            if (status == 0 && rename(temporary, path) != 0) {
                perror("Renaming chunk");
                status = 1;
            }
        }
    }
    if (status != 0) unlink(temporary);
    return status;
}
