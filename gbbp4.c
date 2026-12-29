// gbbp4: digit extraction for pi in the Gaussian-integer base beta = -2 + i (faster successor of gbbp3).
//
// For a position D and a range of k it prints
//     H1 = sum of [ c_k * beta^(D-1-k) mod k ] / k      (the head for position D-1)
//     H0 = beta * H1                                    (the head for position D, without the term k = D)
// each modulo Z[i], as two 128-bit fixed-point fractions (hex).
//
//   mode pi : c_k = 0, -6+2i, -4i, 6+2i  for k mod 4 = 0,1,2,3   -> S = pi
//   mode mix: c_k = i^k - (-1)^k                                 -> S = -log(2)/2 - i*pi/4
//
// Usage: gbbp4 D 2 threads mode [k_lo k_hi [ref]]      (default range: 1 .. D-1 inclusive)
// Output: D 2 mode k_lo k_hi  H0x H0y  H1x H1y  seconds build          (same layout as gbbp3)
// Ranges are independent: a long job can be split across runs or machines and the hex sums added mod 2^128.
// With "ref" as the last argument the whole range is done by the slow reference routine below, which
// shares no arithmetic with the fast one; it is there for checking.
//
// Three builds from this one file, all for D below 2^44 (above that the reference routine does everything):
//   * with AVX-512 IFMA (gcc -O3 -march=native on such a processor): 24 values of k at once in 52-bit
//     integer arithmetic;
//   * on ARM, for example Apple silicon (gcc or clang -O3): 12 values of k at once in double-precision
//     arithmetic with fused multiply-adds, vectorised by the compiler;
//   * otherwise: 6 values of k interleaved in 64-bit integer arithmetic.
//   -DGBBP_FP forces the second build and -DGBBP_SCALAR the third.
// What makes it faster than gbbp3:
//   * k is grouped by k mod 4. For k = 1, 3 mod 4 the modulus is k; for k = 2 mod 4 it is k/2, because
//     c_k is even there; k = 0 mod 4 has c_k = 0. So there is no power-of-two part, the three groups are
//     plain arithmetic progressions, and c_k is applied once, to the three group totals, at the very end.
//   * the fraction x/m is accumulated straight from the Montgomery residue with five multiply-adds, using a
//     104-bit reciprocal of m (no conversion out of Montgomery form, no division per term).
//   * the leading bits of the exponent, the same for all k of a batch, are taken from a table of exact
//     powers beta^j (j up to 44), which saves five or six squarings.
//   * no reductions inside the squaring loop, and where all k of a batch share an exponent bit the
//     multiplication by beta needs no masks and its offsets ride along in the multiply-adds.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128; typedef __int128 i128;

static const int C2[4][2]   = {{0,0},{1,1},{-2,0},{1,-1}};
static const int C2PI[4][2] = {{0,0},{-6,2},{0,-4},{6,2}};
static const int (*ctab)[2];
typedef struct { u64 D, k0, k1; int ref; u128 hx, hy; } job;
#define DFAST ((u64)1 << 44)                // the fast parts need D below 2^44
#define JMIN 1024                          // the fast parts start at k = 4096

// ---- reference routine: one k at a time, plain arithmetic modulo k ---------------------------------------
static inline u64 addm(u64 a, u64 b, u64 k){ u64 s = a + b; return s >= k ? s - k : s; }       // a, b < k < 2^63
static inline u64 subm(u64 a, u64 b, u64 k){ return a >= b ? a - b : a + k - b; }
static inline u64 mulm(u64 a, u64 b, u64 k){ return (u64)((u128)a * b % k); }
static inline u64 mulc(int c, u64 x, u64 k){ u64 r = (u64)((u128)(u64)(c < 0 ? -c : c) * x % k); return c < 0 && r ? k - r : r; }
static inline u128 frac128(u64 x, u64 k){                                                       // x/k, x < k
    u128 n = (u128)x << 64; u64 hi = (u64)(n / k), r = (u64)(n % k);
    return ((u128)hi << 64) | (u64)(((u128)r << 64) / k);
}
static void ref_term(u64 k, u64 D, u128 *hx, u128 *hy){
    const int c0 = ctab[k & 3][0], c1 = ctab[k & 3][1];
    if (k < 2 || !(c0 | c1)) return;
    const u64 e = D - 1 - k; u64 x = 1, y = 0;
    for (int t = 63 - __builtin_clzll(e | 1); t >= 0; t--) {
        u64 nx = mulm(addm(x, y, k), subm(x, y, k), k), ny = mulm(addm(x, x, k), y, k); x = nx; y = ny;
        if ((e >> t) & 1) {                                                                    // times -2 + i
            nx = subm(0, addm(addm(x, x, k), y, k), k); ny = subm(x, addm(y, y, k), k); x = nx; y = ny;
        }
    }
    *hx += frac128(subm(mulc(c0, x, k), mulc(c1, y, k), k), k);
    *hy += frac128(addm(mulc(c1, x, k), mulc(c0, y, k), k), k);
}

#if defined(__AVX512IFMA__) && defined(__AVX512DQ__) && !defined(GBBP_SCALAR) && !defined(GBBP_FP)
// ---- AVX-512 IFMA part -------------------------------------------------------------------------------
#include <immintrin.h>
#define BUILD "avx512-ifma-v4"
#ifndef JB
#define JB 1                               // blocks of 8 consecutive j per batch; each block is 3 vectors
#endif
#define NF (3 * JB)
#define BLK (8 * JB)
typedef __m512i V; typedef __mmask8 K;
#define Z _mm512_setzero_si512()
#define S1(x) _mm512_set1_epi64((long long)(x))
#define M52 (((u64)1 << 52) - 1)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MLO _mm512_madd52lo_epu64
#define MHI _mm512_madd52hi_epu64
static i64 BX[45], BY[45];                 // beta^j = BX[j] + i BY[j], exact, below 2^52 in size
// a*b/2^52 mod m, in (h, h+m] where h = floor(a*b/2^52); mi = 1/m mod 2^52. No carry to fix: q*m and a*b
// have the same low half.
static inline V vmonts(V a, V b, V m, V mi){
    V lo = MLO(Z, a, b), hi = MHI(m, a, b);
    return SUB(hi, MHI(Z, MLO(Z, lo, mi), m));
}
static inline void vstep(V x, V m, __m512d invd, V *q, V *r){                                    // x*2^52 = q*m + r, x < m
    __m512d pd = _mm512_mul_pd(_mm512_mul_pd(_mm512_cvtepu64_pd(x), invd), _mm512_set1_pd(4503599627370496.0));
    V qq = _mm512_min_epu64(_mm512_cvttpd_epu64(pd), S1(M52));
    V rr = SUB(_mm512_slli_epi64(SUB(x, MHI(Z, qq, m)), 52), MLO(Z, qq, m));
    for (int i = 0; i < 2; i++) { K ng = _mm512_cmplt_epi64_mask(rr, Z); rr = _mm512_mask_add_epi64(rr, ng, rr, m); qq = _mm512_mask_sub_epi64(qq, ng, qq, S1(1)); }
    for (int i = 0; i < 2; i++) { K ge = _mm512_cmpge_epi64_mask(rr, m); rr = _mm512_mask_sub_epi64(rr, ge, rr, m); qq = _mm512_mask_add_epi64(qq, ge, qq, S1(1)); }
    *q = qq; *r = rr;
}
// per group c (k = 1, 2, 3 mod 4) and component (0 real, 1 imaginary): limbs of the running sum of x/m
typedef struct { V t[3][2], a1[3][2], a2[3][2], a3[3][2]; u128 s[3][2]; int pending; } fstate;
static u128 hsum(V v){ u64 b[8] __attribute__((aligned(64))); _mm512_store_si512((void *)b, v); u128 s = 0; for (int l = 0; l < 8; l++) s += b[l]; return s; }
static void fflush4(fstate *st){
    for (int c = 0; c < 3; c++) for (int p = 0; p < 2; p++) {
        // x/m = (a1 - t)/2^52 + a2/2^104 + a3/2^156  (mod 1)
        st->s[c][p] += ((hsum(st->a1[c][p]) - hsum(st->t[c][p])) << 76) + (hsum(st->a2[c][p]) << 24) + (hsum(st->a3[c][p]) >> 28);
        st->t[c][p] = st->a1[c][p] = st->a2[c][p] = st->a3[c][p] = Z;
    }
    st->pending = 0;
}
// one batch: j = j0 .. j0 + 8*JB - 1, that is k = 4*j0 .. 4*(j0 + 8*JB) - 1. Adds beta^(D-1-k)/m_k per group.
static inline __attribute__((always_inline)) void batch(u64 j0, u64 D, fstate *st){
    V M[NF], MI[NF], E[NF], A[NF], B[NF], KM[NF], MN[NF], U2[NF], U1[NF], M3[NF], RR[NF];
    const V lane = _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0);
    const u64 emax = D - 2 - 4 * j0, emin = D - 4 - 4 * (j0 + 8 * JB - 1);
    int sh = 64 - __builtin_clzll(emax | 1); u64 jp = 0;                 // default: start from 1, use every bit
    if (sh >= 6) {
        int s2 = sh - 6; u64 j2 = emax >> s2;
        if (j2 > 44) { s2 = sh - 5; j2 = emax >> s2; }
        if ((emin >> s2) == j2) { sh = s2; jp = j2; }                    // all exponents of the batch start with jp
    }
    const u64 ax = (u64)(BX[jp] < 0 ? -BX[jp] : BX[jp]), ay = (u64)(BY[jp] < 0 ? -BY[jp] : BY[jp]);
    for (int b = 0; b < JB; b++) {
        const V J = ADD(S1(j0 + 8 * b), lane), K4 = _mm512_slli_epi64(J, 2);
        for (int c = 0; c < 3; c++) {
            const int v = 3 * b + c;
            const V m = c == 1 ? ADD(ADD(J, J), S1(1)) : ADD(K4, S1(c == 0 ? 1 : 3));
            M[v] = m; E[v] = SUB(S1(D - 2 - c), K4);
            V inv = _mm512_xor_si512(ADD(m, ADD(m, m)), S1(2));           // 5 correct bits of 1/m mod 2^52
            for (int i = 0; i < 4; i++) inv = MLO(Z, inv, SUB(S1(2), MLO(Z, m, inv)));
            MI[v] = inv;
            const __m512d invd = _mm512_div_pd(_mm512_set1_pd(1.0), _mm512_cvtepu64_pd(m));
            V q = _mm512_cvttpd_epu64(_mm512_mul_pd(_mm512_set1_pd(4503599627370496.0), invd));
            V r = SUB(S1((u64)1 << 52), _mm512_mullo_epi64(q, m));        // 2^52 = q*m + r
            for (int i = 0; i < 2; i++) { K ng = _mm512_cmplt_epi64_mask(r, Z); r = _mm512_mask_add_epi64(r, ng, r, m); q = _mm512_mask_sub_epi64(q, ng, q, S1(1)); }
            for (int i = 0; i < 2; i++) { K ge = _mm512_cmpge_epi64_mask(r, m); r = _mm512_mask_sub_epi64(r, ge, r, m); q = _mm512_mask_add_epi64(q, ge, q, S1(1)); }
            V r2; U2[v] = q; vstep(r, m, invd, &U1[v], &r2);              // 2^104/m = U2*2^52 + U1 + r2/m; r2 = 2^104 mod m
            KM[v] = ADD(_mm512_slli_epi64(m, 2), ADD(m, m)); MN[v] = _mm512_slli_epi64(m, 2); M3[v] = ADD(m, ADD(m, m)); RR[v] = r;
            V a = vmonts(S1(ax), r2, m, inv), bb = vmonts(S1(ay), r2, m, inv);      // Montgomery form of beta^jp
            A[v] = BX[jp] < 0 ? SUB(KM[v], a) : a; B[v] = BY[jp] < 0 ? SUB(KM[v], bb) : bb;
        }
    }
    // Above bit tu every exponent of the batch has the same bit, so there the multiplication by beta is either
    // done for all lanes or skipped, without masks. In that stretch the loop carries S = A+B, Dd = A-B (+ a
    // multiple of m), A2 = 2A and B, and the multiples of m that keep everything positive ride along in the
    // multiply-adds: with P = S*Dd/2^52 and Q = A2*B/2^52 (mod m, each in (-m, m) before the offsets),
    //   bit 0:  A = P + 3m,          B = Q + m
    //   bit 1:  A = -2P - Q + 9m,    B = P - 2Q + 3m           (times -2+i)
    // so S < 18m, Dd in (0, 10m), A2 < 24m, B < 6m, and both products stay below m*2^52 for m < 2^44.
    const int tu = 64 - __builtin_clzll((emax ^ emin) | 1);
    int t = sh - 1;
    if (t >= tu) {
        V S[NF], Dd[NF], A2[NF];
        for (int v = 0; v < NF; v++) { S[v] = ADD(A[v], B[v]); Dd[v] = SUB(ADD(A[v], KM[v]), B[v]); A2[v] = ADD(A[v], A[v]); }
        for (; t >= tu; t--) {
            if ((emax >> t) & 1) {
                for (int v = 0; v < NF; v++) {
                    const V m = M[v], lp = MLO(Z, S[v], Dd[v]), lq = MLO(Z, A2[v], B[v]);
                    const V dp = SUB(MHI(Z, S[v], Dd[v]), MHI(M3[v], MLO(Z, lp, MI[v]), m));      //  P - 3m
                    const V nq = SUB(MHI(M3[v], MLO(Z, lq, MI[v]), m), MHI(Z, A2[v], B[v]));      // -Q + 3m
                    const V a = SUB(nq, ADD(dp, dp)), b = ADD(dp, ADD(nq, nq));
                    S[v] = ADD(a, b); Dd[v] = SUB(a, b); A2[v] = ADD(a, a); B[v] = b;
                }
            } else {
                for (int v = 0; v < NF; v++) {
                    const V m = M[v], lp = MLO(Z, S[v], Dd[v]), lq = MLO(Z, A2[v], B[v]);
                    const V x1 = SUB(MHI(M3[v], S[v], Dd[v]), MHI(Z, MLO(Z, lp, MI[v]), m));      //  P + 3m
                    const V x2 = SUB(MHI(m, A2[v], B[v]), MHI(Z, MLO(Z, lq, MI[v]), m));          //  Q + m
                    S[v] = ADD(x1, x2); Dd[v] = SUB(x1, x2); A2[v] = ADD(x1, x1); B[v] = x2;
                }
            }
        }
        for (int v = 0; v < NF; v++) A[v] = vmonts(_mm512_srli_epi64(A2[v], 1), RR[v], M[v], MI[v]);   // A back into (0, 2m]
    }
    // The low bits differ from lane to lane: masked multiplication by beta. Residues stay in [0, 6m].
    for (; t >= 0; t--) {
        const V bit = S1((u64)1 << t);
        for (int v = 0; v < NF; v++) {
            const V m = M[v];
            V na = vmonts(ADD(A[v], B[v]), SUB(ADD(A[v], KM[v]), B[v]), m, MI[v]);
            V nb = vmonts(ADD(A[v], A[v]), B[v], m, MI[v]);
            K mk = _mm512_test_epi64_mask(E[v], bit);
            A[v] = _mm512_mask_sub_epi64(na, mk, KM[v], ADD(ADD(na, na), nb));     // times -2+i: -(2 na + nb)
            B[v] = _mm512_mask_sub_epi64(nb, mk, ADD(na, MN[v]), ADD(nb, nb));     //              na - 2 nb
        }
    }
    // x = A/2^52 mod m:  x/m = A/(2^52 m) - (A/m mod 2^52)/2^52  (mod 1), and 1/m comes from U2, U1
    for (int v = 0; v < NF; v++) {
        const int c = v % 3;
        for (int p = 0; p < 2; p++) {
            const V a = p ? B[v] : A[v];
            st->t[c][p]  = MLO(st->t[c][p], a, MI[v]);
            st->a1[c][p] = MHI(st->a1[c][p], a, U2[v]);
            st->a2[c][p] = MHI(MLO(st->a2[c][p], a, U2[v]), a, U1[v]);
            st->a3[c][p] = MLO(st->a3[c][p], a, U1[v]);
        }
    }
    if (++st->pending >= 256) fflush4(st);
}
static void fast_range(u64 jlo, u64 nb, u64 D, u128 *hx, u128 *hy){
    fstate st; memset(&st, 0, sizeof st);
    for (int c = 0; c < 3; c++) for (int p = 0; p < 2; p++) st.t[c][p] = st.a1[c][p] = st.a2[c][p] = st.a3[c][p] = Z;
    for (u64 i = 0; i < nb; i++) batch(jlo + i * 8 * JB, D, &st);
    fflush4(&st);
    for (int c = 0; c < 3; c++) {                                         // apply c_k: k = 1, 2, 3 mod 4; half of it for k = 2
        const int d = c == 1 ? 2 : 1; const i128 cx = ctab[c + 1][0] / d, cy = ctab[c + 1][1] / d;
        *hx += (u128)cx * st.s[c][0] - (u128)cy * st.s[c][1];
        *hy += (u128)cy * st.s[c][0] + (u128)cx * st.s[c][1];
    }
}
static int fast_ok(u64 D){ return D < DFAST && !(ctab[0][0] | ctab[0][1]) && !((ctab[2][0] | ctab[2][1]) & 1); }
static void init_fast(void){ BX[0] = 1; BY[0] = 0; for (int j = 1; j <= 44; j++) { BX[j] = -2 * BX[j-1] - BY[j-1]; BY[j] = BX[j-1] - 2 * BY[j-1]; } }
#elif (defined(__aarch64__) && !defined(GBBP_SCALAR)) || defined(GBBP_FP)
// ---- floating-point part: residues are signed doubles and every product is reduced exactly with fused
// multiply-adds, which the compiler turns into vector instructions (NEON on ARM). This is the build for
// Apple silicon; it needs hardware FMA. -DGBBP_FP forces it elsewhere, -DGBBP_SCALAR the integer build below.
#define BUILD "fp-fma-v4"
#ifndef NJ
#define NJ 4                               // consecutive j per batch; each j is 3 values of k
#endif
#define BLK NJ
#define NL (3 * NJ)
static double BXd[45], BYd[45];
typedef struct { u128 s[3][2]; } fstate;
#define FMA __builtin_fma
#define RINT __builtin_rint
// a*b mod m, exact, within 0.57 m of zero: h + l is the exact product (l from a fused multiply-add),
// q the nearest multiple of m, and h - q*m + l is a small integer, so nothing is rounded.
static inline double mm(double a, double b, double m, double im){
    const double h = a * b, l = FMA(a, b, -h), q = RINT(h * im);
    return FMA(-q, m, h) + l;
}
static inline __attribute__((always_inline)) void batch(u64 j0, u64 D, fstate *st){
    double A[NL], B[NL], Md[NL], IM[NL], RD[NL]; u64 MI[NL], E[NL];
    const u64 emax = D - 2 - 4 * j0, emin = D - 4 - 4 * (j0 + NJ - 1);
    int sh = 64 - __builtin_clzll(emax | 1); u64 jp = 0;
    if (sh >= 6) {
        int s2 = sh - 6; u64 j2 = emax >> s2;
        if (j2 > 44) { s2 = sh - 5; j2 = emax >> s2; }
        if ((emin >> s2) == j2) { sh = s2; jp = j2; }
    }
    const double x0 = BXd[jp], y0 = BYd[jp];
    for (int b = 0; b < NJ; b++) for (int c = 0; c < 3; c++) {
        const int v = 3 * b + c; const u64 j = j0 + b;
        const u64 m = c == 1 ? 2 * j + 1 : 4 * j + (c == 0 ? 1 : 3);
        E[v] = D - 2 - c - 4 * j;
        u64 inv = (3 * m) ^ 2; for (int i = 0; i < 4; i++) inv *= 2 - m * inv;
        MI[v] = inv;
        const u64 q = ((u64)0 - m) / m + 1, r = (u64)0 - q * m;
        const double md = (double)m, im = 1.0 / md;
        Md[v] = md; IM[v] = im; RD[v] = (double)r;
        A[v] = FMA(-RINT(x0 * im), md, x0); B[v] = FMA(-RINT(y0 * im), md, y0);
    }
    const int tu = 64 - __builtin_clzll((emax ^ emin) | 1);
    int t = sh - 1;
    for (; t >= tu; t--) {
        if ((emax >> t) & 1) {
            for (int v = 0; v < NL; v++) {
                const double P = mm(A[v] + B[v], A[v] - B[v], Md[v], IM[v]), Q = mm(A[v] + A[v], B[v], Md[v], IM[v]);
                A[v] = FMA(-2.0, P, -Q); B[v] = FMA(-2.0, Q, P);
            }
        } else {
            for (int v = 0; v < NL; v++) {
                const double P = mm(A[v] + B[v], A[v] - B[v], Md[v], IM[v]), Q = mm(A[v] + A[v], B[v], Md[v], IM[v]);
                A[v] = P; B[v] = Q;
            }
        }
    }
    for (; t >= 0; t--) {
        for (int v = 0; v < NL; v++) {
            const double P = mm(A[v] + B[v], A[v] - B[v], Md[v], IM[v]), Q = mm(A[v] + A[v], B[v], Md[v], IM[v]);
            const double ca = FMA(-2.0, P, -Q), cb = FMA(-2.0, Q, P);
            const int bit = (int)((E[v] >> t) & 1);
            A[v] = bit ? ca : P; B[v] = bit ? cb : Q;
        }
    }
    // x/m to 128 bits: w = x*2^64 mod m, then x/m = w/(2^64 m) - (w/m mod 2^64)/2^64  (mod 1)
    for (int v = 0; v < NL; v++) {
        const int c = v % 3;
        const double a2 = mm(A[v], RD[v], Md[v], IM[v]), b2 = mm(B[v], RD[v], Md[v], IM[v]);
        for (int p = 0; p < 2; p++) {
            const double w = p ? b2 : a2; const i64 wi = (i64)w; const u64 tq = (u64)wi * MI[v];
            const i64 vv = (i64)RINT(w * IM[v] * 4611686018427387904.0);
            st->s[c][p] += ((u128)(i128)vv << 2) - ((u128)tq << 64);
        }
    }
}
static void fast_range(u64 jlo, u64 nb, u64 D, u128 *hx, u128 *hy){
    fstate st; memset(&st, 0, sizeof st);
    for (u64 i = 0; i < nb; i++) batch(jlo + i * NJ, D, &st);
    for (int c = 0; c < 3; c++) {
        const int d = c == 1 ? 2 : 1; const i128 cx = ctab[c + 1][0] / d, cy = ctab[c + 1][1] / d;
        *hx += (u128)cx * st.s[c][0] - (u128)cy * st.s[c][1];
        *hy += (u128)cy * st.s[c][0] + (u128)cx * st.s[c][1];
    }
}
static int fast_ok(u64 D){ return D < DFAST && !(ctab[0][0] | ctab[0][1]) && !((ctab[2][0] | ctab[2][1]) & 1); }
static void init_fast(void){
    i64 x = 1, y = 0; BXd[0] = 1; BYd[0] = 0;
    for (int j = 1; j <= 44; j++) { const i64 nx = -2 * x - y, ny = x - 2 * y; x = nx; y = ny; BXd[j] = (double)x; BYd[j] = (double)y; }
}
#else
// ---- portable part: the same method with 64-bit Montgomery arithmetic, 6 values of k interleaved --------
// (any 64-bit compiler with __int128; this is the build for Apple silicon and other ARM processors)
#define BUILD "portable-v4"
#define NJ 2                               // consecutive j per batch; each j is 3 values of k
#define BLK NJ
#define NL (3 * NJ)
static i64 BX[45], BY[45];
static inline u64 mulhi(u64 a, u64 b){ return (u64)(((u128)a * b) >> 64); }
static inline u64 monts(u64 a, u64 b, u64 m, u64 mi){ u128 p = (u128)a * b; return (u64)(p >> 64) + m - mulhi((u64)p * mi, m); }
typedef struct { u128 s[3][2]; } fstate;
static inline __attribute__((always_inline)) void batch(u64 j0, u64 D, fstate *st){
    u64 M[NL], MI[NL], E[NL], A[NL], B[NL], KM[NL], MN[NL], UH[NL], UL[NL], M3[NL], RR[NL];
    const u64 emax = D - 2 - 4 * j0, emin = D - 4 - 4 * (j0 + NJ - 1);
    int sh = 64 - __builtin_clzll(emax | 1); u64 jp = 0;
    if (sh >= 6) {
        int s2 = sh - 6; u64 j2 = emax >> s2;
        if (j2 > 44) { s2 = sh - 5; j2 = emax >> s2; }
        if ((emin >> s2) == j2) { sh = s2; jp = j2; }
    }
    const u64 ax = (u64)(BX[jp] < 0 ? -BX[jp] : BX[jp]), ay = (u64)(BY[jp] < 0 ? -BY[jp] : BY[jp]);
    for (int b = 0; b < NJ; b++) for (int c = 0; c < 3; c++) {
        const int v = 3 * b + c; const u64 j = j0 + b;
        const u64 m = c == 1 ? 2 * j + 1 : 4 * j + (c == 0 ? 1 : 3);
        M[v] = m; E[v] = D - 2 - c - 4 * j;
        u64 inv = (3 * m) ^ 2; for (int i = 0; i < 4; i++) inv *= 2 - m * inv;
        MI[v] = inv;
        const u64 q = ((u64)0 - m) / m + 1, r = (u64)0 - q * m;
        const double invd = 1.0 / (double)m;
        const u128 p = (u128)r * r; const u64 q2 = (u64)((double)r * (double)r * invd);
        i64 r2 = (i64)((u64)p - q2 * m);
        while (r2 < 0) r2 += (i64)m;
        while ((u64)r2 >= m) r2 -= (i64)m;
        const double ul = (double)r * 18446744073709551616.0 * invd;
        UH[v] = q; UL[v] = ul >= 18446744073709549568.0 ? ~(u64)0 : (u64)ul;
        KM[v] = 6 * m; MN[v] = 4 * m; M3[v] = 3 * m; RR[v] = r;
        const u64 a = monts(ax, (u64)r2, m, inv), bb = monts(ay, (u64)r2, m, inv);
        A[v] = BX[jp] < 0 ? KM[v] - a : a; B[v] = BY[jp] < 0 ? KM[v] - bb : bb;
    }
    const int tu = 64 - __builtin_clzll((emax ^ emin) | 1);
    int t = sh - 1;
    if (t >= tu) {
        u64 S[NL], Dd[NL], A2[NL];
        for (int v = 0; v < NL; v++) { S[v] = A[v] + B[v]; Dd[v] = A[v] + KM[v] - B[v]; A2[v] = 2 * A[v]; }
        for (; t >= tu; t--) {
            if ((emax >> t) & 1) {
                for (int v = 0; v < NL; v++) {
                    const u64 m = M[v]; const u128 pp = (u128)S[v] * Dd[v], pq = (u128)A2[v] * B[v];
                    const u64 dp = (u64)(pp >> 64) - (M3[v] + mulhi((u64)pp * MI[v], m));
                    const u64 nq = M3[v] + mulhi((u64)pq * MI[v], m) - (u64)(pq >> 64);
                    const u64 a = nq - 2 * dp, b = dp + 2 * nq;
                    S[v] = a + b; Dd[v] = a - b; A2[v] = 2 * a; B[v] = b;
                }
            } else {
                for (int v = 0; v < NL; v++) {
                    const u64 m = M[v]; const u128 pp = (u128)S[v] * Dd[v], pq = (u128)A2[v] * B[v];
                    const u64 x1 = M3[v] + (u64)(pp >> 64) - mulhi((u64)pp * MI[v], m);
                    const u64 x2 = m + (u64)(pq >> 64) - mulhi((u64)pq * MI[v], m);
                    S[v] = x1 + x2; Dd[v] = x1 - x2; A2[v] = 2 * x1; B[v] = x2;
                }
            }
        }
        for (int v = 0; v < NL; v++) A[v] = monts(A2[v] >> 1, RR[v], M[v], MI[v]);
    }
    for (; t >= 0; t--) {
        for (int v = 0; v < NL; v++) {
            const u64 m = M[v];
            const u64 na = monts(A[v] + B[v], A[v] + KM[v] - B[v], m, MI[v]), nb = monts(2 * A[v], B[v], m, MI[v]);
            const u64 mk = (u64)0 - ((E[v] >> t) & 1);
            const u64 ca = KM[v] - (2 * na + nb), cb = na + MN[v] - 2 * nb;
            A[v] = na ^ ((na ^ ca) & mk); B[v] = nb ^ ((nb ^ cb) & mk);
        }
    }
    for (int v = 0; v < NL; v++) {
        const int c = v % 3;
        for (int p = 0; p < 2; p++) {
            const u64 a = p ? B[v] : A[v]; const u128 pr = (u128)a * UH[v];
            st->s[c][p] += ((u128)((u64)(pr >> 64) - a * MI[v]) << 64) + (u64)pr + mulhi(a, UL[v]);
        }
    }
}
static void fast_range(u64 jlo, u64 nb, u64 D, u128 *hx, u128 *hy){
    fstate st; memset(&st, 0, sizeof st);
    for (u64 i = 0; i < nb; i++) batch(jlo + i * NJ, D, &st);
    for (int c = 0; c < 3; c++) {
        const int d = c == 1 ? 2 : 1; const i128 cx = ctab[c + 1][0] / d, cy = ctab[c + 1][1] / d;
        *hx += (u128)cx * st.s[c][0] - (u128)cy * st.s[c][1];
        *hy += (u128)cy * st.s[c][0] + (u128)cx * st.s[c][1];
    }
}
static int fast_ok(u64 D){ return D < DFAST && !(ctab[0][0] | ctab[0][1]) && !((ctab[2][0] | ctab[2][1]) & 1); }
static void init_fast(void){ BX[0] = 1; BY[0] = 0; for (int j = 1; j <= 44; j++) { BX[j] = -2 * BX[j-1] - BY[j-1]; BY[j] = BX[j-1] - 2 * BY[j-1]; } }
#endif

static void *work(void *v){
    job *j = v; const u64 D = j->D; u64 a = j->k1, b = j->k1;             // [a, b) in k goes to the fast part
    if (!j->ref && fast_ok(D)) {
        u64 jlo = (j->k0 + 2) / 4, jhi = j->k1 / 4;                       // blocks 4j+1 .. 4j+3 wholly inside [k0, k1)
        if (jlo < JMIN) jlo = JMIN;
        if (jhi > jlo && (jhi - jlo) / BLK) {
            const u64 nb = (jhi - jlo) / BLK;
            a = 4 * jlo; b = 4 * (jlo + nb * BLK);
            fast_range(jlo, nb, D, &j->hx, &j->hy);
        }
    }
    for (u64 k = j->k0; k < a && k < j->k1; k++) ref_term(k, D, &j->hx, &j->hy);
    for (u64 k = b; k < j->k1; k++) ref_term(k, D, &j->hx, &j->hy);
    return 0;
}
static void hex128(u128 v){ printf("%016llx%016llx", (unsigned long long)(v >> 64), (unsigned long long)v); }
int main(int argc, char **argv){
    if (argc < 5) { fprintf(stderr, "usage: gbbp4 D 2 threads mode(pi|mix) [k_lo k_hi [ref]]\n"); return 1; }
    const u64 D = strtoull(argv[1], 0, 10); const int n = atoi(argv[2]); int th = atoi(argv[3]);
    const int pi = !strcmp(argv[4], "pi");
    if (n != 2 || (!pi && strcmp(argv[4], "mix"))) { fprintf(stderr, "gbbp4 does base -2+i only (modes pi, mix); use gbbp3 for base -3+i\n"); return 1; }
    if (D < 2 || D >= ((u64)1 << 62)) { fprintf(stderr, "D out of range\n"); return 1; }
    ctab = pi ? C2PI : C2; init_fast();
    u64 lo = argc > 6 ? strtoull(argv[5], 0, 10) : 1, hi = argc > 6 ? strtoull(argv[6], 0, 10) : D;
    const int ref = argc > 7 && !strcmp(argv[7], "ref");
    if (lo < 1) lo = 1;
    if (hi > D) hi = D;
    if (th < 1) th = 1;
    if (th > 256) th = 256;
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    pthread_t tid[256]; job jobs[256]; u128 hx = 0, hy = 0;
    const u64 span = hi > lo ? hi - lo : 0;
    for (int i = 0; i < th; i++) {
        jobs[i].D = D; jobs[i].ref = ref; jobs[i].hx = jobs[i].hy = 0;
        jobs[i].k0 = lo + (u64)((u128)span * i / th); jobs[i].k1 = lo + (u64)((u128)span * (i + 1) / th);
        pthread_create(&tid[i], 0, work, &jobs[i]);
    }
    for (int i = 0; i < th; i++) { pthread_join(tid[i], 0); hx += jobs[i].hx; hy += jobs[i].hy; }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    printf("%llu 2 %s %llu %llu ", (unsigned long long)D, argv[4], (unsigned long long)lo, (unsigned long long)hi);
    hex128((u128)0 - 2 * hx - hy); printf(" "); hex128(hx - 2 * hy); printf(" "); hex128(hx); printf(" "); hex128(hy);   // H0 = (-2+i) H1
    printf(" %.1f %s\n", (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec), ref ? "reference" : BUILD);
    return 0;
}
