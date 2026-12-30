// sfgen.c -- check points of the shared fractions, written to a file for gpp2 (see "shared fractions" there).
//
// For a prime p with M = n div p cofactors, the cofactor sums are the reduction modulo p of fixed Gaussian
// fractions that depend on M alone, not on the position n. gpp2 builds them itself for M up to 65,536, at every
// start. Beyond that a prime starts from the last check point at or below its M and takes the remaining steps
// one at a time; this program computes check points for larger M once and saves them, so that the work per
// prime just above sqrt(n) drops from M steps to M/18 multiplications plus the few steps from the check point
// to M. A file that starts at 4,224 also replaces gpp2's own check points, and with them the building at start.
//
// A check point at c holds, for each class s = 0 .. 3, the state of gpp2's step-by-step loop after j = c:
//     T(c, s) = sum over j <= c, j = s mod 4, of beta^(j' - j) / j       (j' the last j of the class up to c),
// built by T <- beta^4 T + 1/j for the j of that class, as eight integers (real and imaginary numerators over
// the denominator L = lcm(1 .. c)), cut into 48-bit pieces, top piece first, stored as doubles: exactly the
// layout gpp2 uses in memory, so it maps the file and uses it in place.
//
//   cc -O3 -o sfgen sfgen.c
//   sfgen first last shift out.bin      check points at c = first, then c += c >> 5 below 65,536 (gpp2's own
//                                       spacing there) and c += c >> shift from 65,536 on, while c <= last
//   (for positions up to 1.08 * 10^13:  sfgen 4224 3300000 4 sf_deep.bin   -- about 200 MB, half an hour)
//
// File (little-endian, IEEE doubles): header of 8 words: "GPPSFDK1", number of check points, offset of the
// directory, first, last, shift, 0, 0. Directory: per check point 14 words: M, K, KD, offset of the numerators
// (8 K doubles, piece t of numerator c at [8 t + c]), offset of the denominator (KD doubles), checksum, and the
// eight signs as doubles (-1, 0, 1).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef __int128 i128;
static size_t nw64(u64 M){ return (size_t)((2.7 * (double)M + 64) / 64) + 4; }     // limbs for a numerator at M
static size_t lw64(u64 M){ return (size_t)((1.5 * (double)M + 64) / 64) + 4; }     // limbs for lcm(1 .. M)
static void die(const char *what, u64 M){ fprintf(stderr, "sfgen: %s at M = %llu\n", what, (unsigned long long)M); exit(1); }
static double get48(const u64 *a, size_t len, size_t w){            // 48-bit piece number w of a (piece 0 = lowest)
    const size_t o = 48 * w, i = o >> 6; const int sh = (int)(o & 63);
    u64 v = i < len ? a[i] >> sh : 0;
    if (sh > 16 && i + 1 < len) v |= a[i + 1] << (64 - sh);
    return (double)(v & (((u64)1 << 48) - 1));
}
static size_t bits_of(const u64 *a, size_t len){ size_t top = len; while (top > 0 && !a[top - 1]) top--; return top ? 64 * (top - 1) + 64 - (size_t)__builtin_clzll(a[top - 1]) : 0; }
static u64 fnv(u64 h, u64 w){ return (h ^ w) * 0x100000001b3ull; }
static u64 step(u64 c, int shift){ const u64 d = c >> (c < 65536 ? 5 : shift); return d ? d : 1; }   // to the next check point
int main(int argc, char **argv){
    if (argc < 5) { fprintf(stderr, "usage: sfgen first last shift out.bin\n"); return 1; }
    const u64 first = strtoull(argv[1], 0, 10), last = strtoull(argv[2], 0, 10); const int shift = atoi(argv[3]);
    if (first < 2 || last < first || last > 60000000 || shift < 1 || shift > 12) { fprintf(stderr, "sfgen: need 2 <= first <= last <= 60000000 and 1 <= shift <= 12\n"); return 1; }
    const size_t NW = nw64(last), LW = lw64(last);
    u64 *N = calloc(8 * NW, 8), *L = calloc(LW, 8), *Q = malloc(LW * 8), *mag = malloc(NW * 8);
    uint32_t *spf = calloc(last + 1, 4);                           // smallest prime factor
    if (!N || !L || !Q || !mag || !spf) die("out of memory", last);
    for (u64 i = 2; i <= last; i++) if (!spf[i]) for (u64 j = i; j <= last; j += i) if (!spf[j]) spf[j] = (uint32_t)i;
    u64 nck = 0; for (u64 c = first; c <= last; c += step(c, shift)) nck++;
    u64 *dir = calloc(nck * 14, 8); double *buf = malloc((8 * (NW * 64 / 48 + 2) + LW * 64 / 48 + 2) * 8);
    char *tmp = malloc(strlen(argv[4]) + 8); if (!tmp) die("out of memory", 0);
    sprintf(tmp, "%s.part", argv[4]);                              // the file gets its name only when it is complete
    FILE *fo = fopen(tmp, "wb"); if (!fo || !dir || !buf) die("cannot write the output", 0);
    u64 head[8] = {0}; fwrite(head, 8, 8, fo); u64 off = 64, ick = 0, nextck = first;
    L[0] = 1; size_t cur = nw64(1), lcur = lw64(1);
    for (u64 M = 1; M <= last; M++) {                              // N holds T(M, s) L(M), two's complement, 64-bit limbs
        const size_t need = nw64(M), ln = lw64(M);
        if (need > cur) { for (int c = 0; c < 8; c++) { u64 *X = N + (size_t)c * NW; const u64 fill = (X[cur - 1] >> 63) ? ~(u64)0 : 0; for (size_t i = cur; i < need; i++) X[i] = fill; } cur = need; }
        if (ln > lcur) lcur = ln;
        u64 q = 1;                                                 // L(M) / L(M - 1): the prime of a prime power, else 1
        if (M > 1) { const u64 r = spf[M]; u64 t = M; while (t % r == 0) t /= r; if (t == 1) q = r; }
        if (q > 1) {
            u64 c = 0; for (size_t i = 0; i < lcur; i++) { const u128 t = (u128)L[i] * q + c; L[i] = (u64)t; c = (u64)(t >> 64); }
            if (c) die("denominator overflow", M);
            for (int k = 0; k < 8; k++) { u64 *X = N + (size_t)k * NW; u64 cc = 0; for (size_t i = 0; i < cur; i++) { const u128 t = (u128)X[i] * q + cc; X[i] = (u64)t; cc = (u64)(t >> 64); } }
        }
        {                                                          // the class of j = M: T <- beta^4 T + 1/M, beta^4 = -7 - 24 i
            u64 *A = N + (size_t)(2 * (M & 3)) * NW, *B = A + NW; i128 ca = 0, cb = 0;
            for (size_t i = 0; i < cur; i++) {
                const u64 a = A[i], b = B[i];
                ca += (i128)((u128)b * 24) - (i128)((u128)a * 7); cb -= (i128)((u128)a * 24) + (i128)((u128)b * 7);
                A[i] = (u64)ca; B[i] = (u64)cb; ca >>= 64; cb >>= 64;
            }
            const int e = __builtin_ctzll(M); const u64 m = M >> e;  // Q = L / M, exactly: by the odd part with its inverse mod 2^64, then a shift
            u64 inv = m; for (int i = 0; i < 5; i++) inv *= 2 - m * inv;
            u64 c = 0;
            for (size_t i = 0; i < lcur; i++) { const u64 s = L[i], l = s - c, b = s < c, x = l * inv; Q[i] = x; c = (u64)(((u128)x * m) >> 64) + b; }
            if (c) die("L is not divisible by M", M);
            if (e) for (size_t i = 0; i < lcur; i++) Q[i] = (Q[i] >> e) | (i + 1 < lcur ? Q[i + 1] << (64 - e) : 0);
            u64 cy = 0;
            for (size_t i = 0; i < cur; i++) { const u128 t = (u128)A[i] + (i < lcur ? Q[i] : 0) + cy; A[i] = (u64)t; cy = (u64)(t >> 64); }
        }
        if (M == nextck) {                                         // write the check point
            u64 *d = dir + ick * 14; size_t K = 1; double sgn[8];
            for (int c = 0; c < 8; c++) {                          // first pass: the largest numerator decides K
                const u64 *X = N + (size_t)c * NW; const int neg = (int)(X[cur - 1] >> 63);
                if (X[cur - 1] != (neg ? ~(u64)0 : 0)) die("numerator overflow", M);
                if (neg) { u64 cy = 1; for (size_t i = 0; i < cur; i++) { const u64 y = ~X[i] + cy; cy = cy && !y; mag[i] = y; } } else memcpy(mag, X, cur * 8);
                const size_t b = bits_of(mag, cur), k = b ? (b + 47) / 48 : 1; if (k > K) K = k;
                sgn[c] = b ? (neg ? -1.0 : 1.0) : 0.0;
            }
            for (int c = 0; c < 8; c++) {
                const u64 *X = N + (size_t)c * NW; const int neg = (int)(X[cur - 1] >> 63);
                if (neg) { u64 cy = 1; for (size_t i = 0; i < cur; i++) { const u64 y = ~X[i] + cy; cy = cy && !y; mag[i] = y; } } else memcpy(mag, X, cur * 8);
                for (size_t t = 0; t < K; t++) buf[t * 8 + (size_t)c] = get48(mag, cur, K - 1 - t);
            }
            const size_t lb = bits_of(L, lcur), KD = (lb + 47) / 48; double *dl = buf + 8 * K;
            for (size_t t = 0; t < KD; t++) dl[t] = get48(L, lcur, KD - 1 - t);
            u64 h = 0xcbf29ce484222325ull; h = fnv(h, M); h = fnv(h, K); h = fnv(h, KD);
            for (int c = 0; c < 8; c++) { u64 w; memcpy(&w, &sgn[c], 8); h = fnv(h, w); }
            for (size_t i = 0; i < 8 * K + KD; i++) { u64 w; memcpy(&w, &buf[i], 8); h = fnv(h, w); }
            d[0] = M; d[1] = K; d[2] = KD; d[3] = off; d[4] = off + 64 * K; d[5] = h; memcpy(&d[6], sgn, 64);
            if (fwrite(buf, 8, 8 * K + KD, fo) != 8 * K + KD) die("write failed", M);
            off += 8 * (8 * K + KD); ick++; nextck += step(nextck, shift);
            fprintf(stderr, "check point %llu of %llu at M = %llu (%.1f MB so far)\n", (unsigned long long)ick, (unsigned long long)nck, (unsigned long long)M, (double)off / 1048576.0); fflush(stderr);
            if (ick == nck) break;                                 // nothing is wanted beyond the last check point
        }
    }
    if (ick != nck) die("check point count", ick);
    if (fwrite(dir, 8, nck * 14, fo) != nck * 14) die("write failed", 0);
    memcpy(head, "GPPSFDK1", 8); head[1] = nck; head[2] = off; head[3] = first; head[4] = last; head[5] = (u64)shift;
    if (fseek(fo, 0, SEEK_SET) || fwrite(head, 8, 8, fo) != 8 || fclose(fo)) die("write failed", 0);
    if (rename(tmp, argv[4])) die("cannot rename the output", 0);
    printf("%llu check points from %llu to %llu, %llu bytes\n", (unsigned long long)nck, (unsigned long long)first, (unsigned long long)dir[(nck - 1) * 14], (unsigned long long)(off + nck * 112));
    return 0;
}
