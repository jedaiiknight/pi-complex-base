// gbbp3: digit extraction in the Gaussian-integer base beta = -n + i, two neighbouring positions in one pass.
//
// For a position D it prints, for the range of k given,
//     H0 = sum of [ c_k * beta^(D-k)   mod k ] / k      (the head for position D,   without the term k = D)
//     H1 = sum of [ c_k * beta^(D-1-k) mod k ] / k      (the head for position D-1)
// each modulo Z[i], as two 128-bit fixed-point fractions (hex). Both come from one modular power per k,
// since beta^(D-k) = beta * beta^(D-1-k). The term k = D of H0 is c_D / D; the caller adds it.
//
//   mode pi  (n = 2): c_k = 0, -6+2i, -4i, 6+2i  for k mod 4 = 0,1,2,3   -> S = pi
//   mode mix (n = 2): c_k = i^k - (-1)^k                                 -> S = -log(2)/2 - i*pi/4
//   mode mix (n = 3): c_k = 2 i^k - (-1)^k                               -> S = log(5*sqrt(2)/9) - i*pi/4
//
// Usage: gbbp3 D n threads mode [k_lo k_hi]        (default range: 1 .. D-1 inclusive)
// Output: D n mode k_lo k_hi  H0x H0y  H1x H1y  seconds build
// Ranges are independent: a long job can be split across runs or machines and the hex sums added mod 2^128.
//
// Method per k = 2^s * m (m odd):  x/k = (x * 2^-s mod m)/m + (x * m^-1 mod 2^s)/2^s  (mod 1).
//   * the part mod m is a Montgomery square-and-multiply on Gaussian integers;
//   * the part mod 2^s is skipped when 2^s divides c_k, and is cheap otherwise: beta is a unit there with
//     order dividing 2^(2s-1) when n is even, and beta^(2s) = 0 mod 2^s when n is odd.
// Two builds from this one file:
//   * with AVX-512 IFMA (gcc -O3 -march=native on such a processor): 16 values of k at once in 52-bit
//     arithmetic; D below 2^50, with a shorter inner loop when D is below 2^46 and a still shorter one,
//     with a table-driven finish and 104-bit fractions, when D is below 2^44;
//   * otherwise (any 64-bit compiler with __int128, e.g. on Apple silicon): 4 values of k at once in
//     64-bit arithmetic, D below 2^62.   Add -DGBBP_SCALAR to force this build.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;

static const int C3[4][2]   = {{1,0},{1,2},{-3,0},{1,-2}};
static const int C2[4][2]   = {{0,0},{1,1},{-2,0},{1,-1}};
static const int C2PI[4][2] = {{0,0},{-6,2},{0,-4},{6,2}};
static const int (*ctab)[2]; static u64 nn;
typedef struct { u64 D, k0, k1; u128 sx[2], sy[2]; } job;

// ---- the part modulo 2^s for one position (scalar, both builds); e = position - k -----------------------
static inline void two_adic(u64 k, u64 e, int s, u64 m, u64 n, u128 *sx, u128 *sy){
    u64 x = 1, y = 0;
    if (n & 1) {                                        // beta not a unit modulo 2
        if (e >= (u64)(2 * s)) return;
        for (u64 i = 0; i < e; i++) { u64 nx = (u64)0 - (n * x + y), ny = x - n * y; x = nx; y = ny; }
    } else {
        int bits = 2 * s - 1; if (bits < 64) e &= ((u64)1 << bits) - 1;
        for (int t = 63 - __builtin_clzll(e | 1); t >= 0; t--) {
            u64 nx = (x + y) * (x - y), ny = 2 * x * y; x = nx; y = ny;
            if ((e >> t) & 1) { nx = (u64)0 - (n * x + y); ny = x - n * y; x = nx; y = ny; }
        }
    }
    u64 inv = m; for (int i = 0; i < 5; i++) inv *= 2 - m * inv;            // m^-1 mod 2^64
    const int c0 = ctab[k & 3][0], c1 = ctab[k & 3][1];
    u64 X2 = ((u64)(i64)c0 * x - (u64)(i64)c1 * y) * inv, Y2 = ((u64)(i64)c1 * x + (u64)(i64)c0 * y) * inv;
    *sx += (u128)X2 << (128 - s); *sy += (u128)Y2 << (128 - s);            // low s bits become the fraction
}
static inline int needs_two_adic(u64 k, int s){
    if (!s) return 0;
    if (s >= 4) return 1;
    const int c0 = ctab[k & 3][0], c1 = ctab[k & 3][1], msk = (1 << s) - 1;
    return ((c0 & msk) | (c1 & msk)) != 0;              // two's complement: low bits of negative values are right
}

#if defined(__AVX512IFMA__) && defined(__AVX512DQ__) && !defined(GBBP_SCALAR)
// ---- AVX-512 IFMA build ------------------------------------------------------------------------------
#include <immintrin.h>
#define BUILD "avx512-ifma"
#define DMAX ((u64)1 << 50)
#define DLAZY ((u64)1 << 46)
#ifndef NV
#define NV 4
#endif
#define LANES (8 * NV)
typedef __m512i V; typedef __mmask8 K;
#define Z _mm512_setzero_si512()
#define S1(x) _mm512_set1_epi64((long long)(x))
#define M52 (((u64)1 << 52) - 1)
static inline V vred(V x, V m){ return _mm512_min_epu64(x, _mm512_sub_epi64(x, m)); }           // [0,2m) -> [0,m)
static inline V vaddm(V a, V b, V m){ return vred(_mm512_add_epi64(a, b), m); }
static inline V vsubm(V a, V b, V m){ V d = _mm512_sub_epi64(a, b); return _mm512_min_epu64(d, _mm512_add_epi64(d, m)); }
static inline V vnegm(V a, V m){ return vred(_mm512_sub_epi64(m, a), m); }
static inline V vmontl(V a, V b, V m, V mp){                                                     // a*b/2^52 mod m, below 2m
    V lo = _mm512_madd52lo_epu64(Z, a, b), hi = _mm512_madd52hi_epu64(Z, a, b);
    V q = _mm512_madd52lo_epu64(Z, lo, mp);
    V r = _mm512_madd52hi_epu64(hi, q, m);
    return _mm512_mask_add_epi64(r, _mm512_test_epi64_mask(lo, lo), r, S1(1));                   // carry out of the low half
}
static inline V vmont(V a, V b, V m, V mp){ return vred(vmontl(a, b, m, mp), m); }
static inline void vstep(V x, V m, __m512d invd, V *q, V *r){                                    // x*2^52 = q*m + r
    __m512d pd = _mm512_mul_pd(_mm512_mul_pd(_mm512_cvtepu64_pd(x), invd), _mm512_set1_pd(4503599627370496.0));
    V qq = _mm512_min_epu64(_mm512_cvttpd_epu64(pd), S1(M52));
    V hi = _mm512_madd52hi_epu64(Z, qq, m), lo = _mm512_madd52lo_epu64(Z, qq, m);
    V rr = _mm512_sub_epi64(_mm512_slli_epi64(_mm512_sub_epi64(x, hi), 52), lo);
    for (int i = 0; i < 2; i++) { K ng = _mm512_cmplt_epi64_mask(rr, Z); rr = _mm512_mask_add_epi64(rr, ng, rr, m); qq = _mm512_mask_sub_epi64(qq, ng, qq, S1(1)); }
    for (int i = 0; i < 2; i++) { K ge = _mm512_cmpge_epi64_mask(rr, m); rr = _mm512_mask_sub_epi64(rr, ge, rr, m); qq = _mm512_mask_add_epi64(qq, ge, qq, S1(1)); }
    *q = qq; *r = rr;
}
typedef __int128 i128;
typedef struct { V ax[2][3], ay[2][3]; u128 tx[2][3], ty[2][3], sx2[2], sy2[2];
                 V fx[2][2], fy[2][2]; u128 gx1[2], gy1[2]; i128 gx2[2], gy2[2]; int pending; } vstate;
static void vflush(vstate *st){
    u64 buf[8] __attribute__((aligned(64)));
    for (int p = 0; p < 2; p++) for (int j = 0; j < 3; j++) {
        _mm512_store_si512((void *)buf, st->ax[p][j]); for (int l = 0; l < 8; l++) st->tx[p][j] += buf[l]; st->ax[p][j] = Z;
        _mm512_store_si512((void *)buf, st->ay[p][j]); for (int l = 0; l < 8; l++) st->ty[p][j] += buf[l]; st->ay[p][j] = Z;
    }
    for (int p = 0; p < 2; p++) {                                      // fast path: unsigned high limb, signed low limb
        _mm512_store_si512((void *)buf, st->fx[p][0]); for (int l = 0; l < 8; l++) st->gx1[p] += buf[l]; st->fx[p][0] = Z;
        _mm512_store_si512((void *)buf, st->fy[p][0]); for (int l = 0; l < 8; l++) st->gy1[p] += buf[l]; st->fy[p][0] = Z;
        _mm512_store_si512((void *)buf, st->fx[p][1]); for (int l = 0; l < 8; l++) st->gx2[p] += (i64)buf[l]; st->fx[p][1] = Z;
        _mm512_store_si512((void *)buf, st->fy[p][1]); for (int l = 0; l < 8; l++) st->gy2[p] += (i64)buf[l]; st->fy[p][1] = Z;
    }
    st->pending = 0;
}
// ---- fast path for D below 2^44: no reductions inside the loop, table-driven finish, 104-bit fractions ----
#define DFAST ((u64)1 << 44)
#define HAVE_TABLES 1
static u64 TAX[2][8] __attribute__((aligned(64))), TAY[2][8] __attribute__((aligned(64)));
static u64 TNX[2][8] __attribute__((aligned(64))), TNY[2][8] __attribute__((aligned(64)));
static int mode_two_adic;
static void make_tables(void){
    for (int pos = 0; pos < 2; pos++) for (int r = 0; r < 8; r++) {
        int cx = ctab[r & 3][0], cy = ctab[r & 3][1];
        if (pos == 0) { int tx = -(int)nn * cx - cy, ty = cx - (int)nn * cy; cx = tx; cy = ty; }   // c * beta for position D
        TAX[pos][r] = (u64)(cx < 0 ? -cx : cx); TAY[pos][r] = (u64)(cy < 0 ? -cy : cy);
        TNX[pos][r] = cx < 0; TNY[pos][r] = cy < 0;
    }
    mode_two_adic = (ctab[0][0] || ctab[0][1]) || ((ctab[2][0] | ctab[2][1]) & 1);
}
// adds x/m mod 1 for x in (0, 64m): high limb q1 (52 bits, unsigned) and low limb q2 (signed, rounded)
static inline void vfrac(V x, V m, __m512d invd, V *a1, V *a2){
    const __m512d two52 = _mm512_set1_pd(4503599627370496.0);
    V q0 = _mm512_cvttpd_epu64(_mm512_mul_pd(_mm512_cvtepu64_pd(x), invd));
    V r = _mm512_sub_epi64(x, _mm512_madd52lo_epu64(Z, q0, m));                        // x mod m, up to one m off
    r = _mm512_mask_add_epi64(r, _mm512_cmplt_epi64_mask(r, Z), r, m);
    r = _mm512_mask_sub_epi64(r, _mm512_cmpge_epi64_mask(r, m), r, m);
    V q1 = _mm512_min_epu64(_mm512_cvttpd_epu64(_mm512_mul_pd(_mm512_mul_pd(_mm512_cvtepu64_pd(r), invd), two52)), S1(M52));
    V hi = _mm512_madd52hi_epu64(Z, q1, m), lo = _mm512_madd52lo_epu64(Z, q1, m);
    V r1 = _mm512_sub_epi64(_mm512_slli_epi64(_mm512_sub_epi64(r, hi), 52), lo);       // r*2^52 - q1*m, small and signed
    V q2 = _mm512_cvtpd_epi64(_mm512_mul_pd(_mm512_mul_pd(_mm512_cvtepi64_pd(r1), invd), two52));
    *a1 = _mm512_add_epi64(*a1, q1); *a2 = _mm512_add_epi64(*a2, q2);
}
static inline __attribute__((always_inline)) void vfast(const u64 *kk, u64 D, int top, vstate *st, const u64 n){
    V M[NV], E[NV], MP[NV], A[NV], B[NV], IDX[NV], SV[NV], KM[NV], MN[NV]; __m512d INVD[NV];
    for (int v = 0; v < NV; v++) {
        V Kv = _mm512_load_si512((const void *)(kk + 8 * v));
        SV[v] = _mm512_sub_epi64(S1(63), _mm512_lzcnt_epi64(_mm512_and_si512(Kv, _mm512_sub_epi64(Z, Kv))));   // trailing zeros
        M[v] = _mm512_srlv_epi64(Kv, SV[v]); E[v] = _mm512_sub_epi64(S1(D - 1), Kv); IDX[v] = _mm512_and_si512(Kv, S1(3));
        V inv = M[v];
        for (int i = 0; i < 5; i++) {
            V t = _mm512_madd52lo_epu64(Z, M[v], inv);
            inv = _mm512_madd52lo_epu64(Z, inv, _mm512_and_si512(_mm512_sub_epi64(S1(2), t), S1(M52)));
        }
        MP[v] = _mm512_and_si512(_mm512_sub_epi64(Z, inv), S1(M52));
        INVD[v] = _mm512_div_pd(_mm512_set1_pd(1.0), _mm512_cvtepu64_pd(M[v]));
        V q = _mm512_cvttpd_epu64(_mm512_mul_pd(_mm512_set1_pd(4503599627370496.0), INVD[v]));
        V r = _mm512_sub_epi64(S1((u64)1 << 52), _mm512_mullo_epi64(q, M[v]));
        for (int i = 0; i < 3; i++) { K ng = _mm512_cmplt_epi64_mask(r, Z); r = _mm512_mask_add_epi64(r, ng, r, M[v]); }
        for (int i = 0; i < 3; i++) { K ge = _mm512_cmpge_epi64_mask(r, M[v]); r = _mm512_mask_sub_epi64(r, ge, r, M[v]); }
        A[v] = r; B[v] = Z;
        KM[v] = _mm512_mullo_epi64(M[v], S1(2 * n + 2)); MN[v] = _mm512_mullo_epi64(M[v], S1(2 * n));
    }
    if (mode_two_adic) for (int l = 0; l < LANES; l++) {
        u64 k = kk[l]; int s = __builtin_ctzll(k);
        if (needs_two_adic(k, s)) {
            two_adic(k, D - k, s, k >> s, n, &st->sx2[0], &st->sy2[0]);
            two_adic(k, D - 1 - k, s, k >> s, n, &st->sx2[1], &st->sy2[1]);
        }
    }
    // values stay in [0, (2n+2)m]; the products then keep each Montgomery result below 2m (m < 2^44)
    for (int t = top; t >= 0; t--) {
        const V bit = S1((u64)1 << t);
        for (int v = 0; v < NV; v++) {
            const V m = M[v];
            V na = vmontl(_mm512_add_epi64(A[v], B[v]), _mm512_sub_epi64(_mm512_add_epi64(A[v], KM[v]), B[v]), m, MP[v]);
            V nb = vmontl(_mm512_add_epi64(A[v], A[v]), B[v], m, MP[v]);
            V ta = na, tb = nb;
            for (u64 i = 1; i < n; i++) { ta = _mm512_add_epi64(ta, na); tb = _mm512_add_epi64(tb, nb); }
            V ca = _mm512_sub_epi64(KM[v], _mm512_add_epi64(ta, nb));                  // -(n na + nb)
            V cb = _mm512_sub_epi64(_mm512_add_epi64(na, MN[v]), tb);                  //  na - n nb
            K mk = _mm512_test_epi64_mask(E[v], bit);
            A[v] = _mm512_mask_mov_epi64(na, mk, ca); B[v] = _mm512_mask_mov_epi64(nb, mk, cb);
        }
    }
    for (int v = 0; v < NV; v++) {
        const V m = M[v];
        V P = vred(vmontl(A[v], S1(1), m, MP[v]), m), Q = vred(vmontl(B[v], S1(1), m, MP[v]), m);   // out of Montgomery form
        for (int j = 0; ; j++) {                                                       // divide by 2^s modulo m
            K mk = _mm512_cmpgt_epu64_mask(SV[v], S1(j));
            if (!mk) break;
            V tp = _mm512_srli_epi64(_mm512_mask_add_epi64(P, _mm512_test_epi64_mask(P, S1(1)), P, m), 1);
            V tq = _mm512_srli_epi64(_mm512_mask_add_epi64(Q, _mm512_test_epi64_mask(Q, S1(1)), Q, m), 1);
            P = _mm512_mask_mov_epi64(P, mk, tp); Q = _mm512_mask_mov_epi64(Q, mk, tq);
        }
        const V OFF = _mm512_slli_epi64(m, 5);
        for (int pos = 0; pos < 2; pos++) {
            V AX = _mm512_permutexvar_epi64(IDX[v], _mm512_load_si512((const void *)TAX[pos]));
            V AY = _mm512_permutexvar_epi64(IDX[v], _mm512_load_si512((const void *)TAY[pos]));
            V nx = _mm512_permutexvar_epi64(IDX[v], _mm512_load_si512((const void *)TNX[pos]));
            V ny = _mm512_permutexvar_epi64(IDX[v], _mm512_load_si512((const void *)TNY[pos]));
            K NX = _mm512_test_epi64_mask(nx, nx), NY = _mm512_test_epi64_mask(ny, ny), PX = (K)~NX, PY = (K)~NY;
            V xp = _mm512_madd52lo_epu64(Z, AX, P), yq = _mm512_madd52lo_epu64(Z, AY, Q);
            V yp = _mm512_madd52lo_epu64(Z, AY, P), xq = _mm512_madd52lo_epu64(Z, AX, Q);
            V t = _mm512_mask_sub_epi64(OFF, NX, OFF, xp); t = _mm512_mask_add_epi64(t, PX, t, xp);     // offset + cx P
            V X = _mm512_mask_add_epi64(t, NY, t, yq); X = _mm512_mask_sub_epi64(X, PY, X, yq);          //        - cy Q
            t = _mm512_mask_sub_epi64(OFF, NY, OFF, yp); t = _mm512_mask_add_epi64(t, PY, t, yp);        // offset + cy P
            V Y = _mm512_mask_sub_epi64(t, NX, t, xq); Y = _mm512_mask_add_epi64(Y, PX, Y, xq);          //        + cx Q
            vfrac(X, m, INVD[v], &st->fx[pos][0], &st->fx[pos][1]);
            vfrac(Y, m, INVD[v], &st->fy[pos][0], &st->fy[pos][1]);
        }
    }
    if (++st->pending >= 256) vflush(st);
}
// |c0|*x and |c1|*x mod m for small per-lane constants, sharing the doublings
static inline void vsmul2(V x, V c0, V c1, V m, V *r0, V *r1){
    V a0 = Z, a1 = Z, p = x;
    for (int j = 0; j < 3; j++) {
        a0 = _mm512_mask_mov_epi64(a0, _mm512_test_epi64_mask(c0, S1(1 << j)), vaddm(a0, p, m));
        a1 = _mm512_mask_mov_epi64(a1, _mm512_test_epi64_mask(c1, S1(1 << j)), vaddm(a1, p, m));
        if (j < 2) p = vaddm(p, p, m);
    }
    *r0 = a0; *r1 = a1;
}
static inline __attribute__((always_inline)) void vprocess(const u64 *kk, int cnt, u64 D, int top, vstate *st, const u64 n, const int lazy){
    u64 mm[LANES] __attribute__((aligned(64))), ee[LANES] __attribute__((aligned(64))), ss[LANES] __attribute__((aligned(64)));
    u64 c0a[LANES] __attribute__((aligned(64))), c1a[LANES] __attribute__((aligned(64)));
    K n0[NV], n1[NV]; int maxs = 0;
    for (int v = 0; v < NV; v++) { n0[v] = n1[v] = 0; }
    for (int l = 0; l < LANES; l++) {
        if (l < cnt) {
            u64 k = kk[l]; int s = __builtin_ctzll(k), c0 = ctab[k & 3][0], c1 = ctab[k & 3][1];
            mm[l] = k >> s; ee[l] = D - 1 - k; ss[l] = (u64)s; if (s > maxs) maxs = s;
            c0a[l] = (u64)(c0 < 0 ? -c0 : c0); c1a[l] = (u64)(c1 < 0 ? -c1 : c1);
            if (c0 < 0) n0[l >> 3] |= (K)(1 << (l & 7));
            if (c1 < 0) n1[l >> 3] |= (K)(1 << (l & 7));
            if (needs_two_adic(k, s)) {
                two_adic(k, D - k, s, mm[l], n, &st->sx2[0], &st->sy2[0]);
                two_adic(k, D - 1 - k, s, mm[l], n, &st->sx2[1], &st->sy2[1]);
            }
        } else { mm[l] = 3; ee[l] = 0; ss[l] = 0; c0a[l] = c1a[l] = 0; }      // padding: contributes 0
    }
    V M[NV], E[NV], MP[NV], A[NV], B[NV]; __m512d INVD[NV];
    for (int v = 0; v < NV; v++) {
        M[v] = _mm512_load_si512((const void *)(mm + 8 * v)); E[v] = _mm512_load_si512((const void *)(ee + 8 * v));
        V inv = M[v];                                                         // m^-1 mod 2^52 by Newton
        for (int i = 0; i < 5; i++) {
            V t = _mm512_madd52lo_epu64(Z, M[v], inv);
            inv = _mm512_madd52lo_epu64(Z, inv, _mm512_and_si512(_mm512_sub_epi64(S1(2), t), S1(M52)));
        }
        MP[v] = _mm512_and_si512(_mm512_sub_epi64(Z, inv), S1(M52));
        __m512d md = _mm512_cvtepu64_pd(M[v]);
        INVD[v] = _mm512_div_pd(_mm512_set1_pd(1.0), md);
        V q = _mm512_cvttpd_epu64(_mm512_mul_pd(_mm512_set1_pd(4503599627370496.0), INVD[v]));  // 2^52 mod m
        V r = _mm512_sub_epi64(S1((u64)1 << 52), _mm512_mullo_epi64(q, M[v]));
        for (int i = 0; i < 3; i++) { K ng = _mm512_cmplt_epi64_mask(r, Z); r = _mm512_mask_add_epi64(r, ng, r, M[v]); }
        for (int i = 0; i < 3; i++) { K ge = _mm512_cmpge_epi64_mask(r, M[v]); r = _mm512_mask_sub_epi64(r, ge, r, M[v]); }
        A[v] = r; B[v] = Z;                                                   // 1 in Montgomery form
    }
    if (lazy) {
        // values stay in [0, 4m]; products of two values below 8m keep the Montgomery result below 2m (m < 2^46)
        V M4[NV], MK[NV], MN[NV];
        for (int v = 0; v < NV; v++) {
            M4[v] = _mm512_slli_epi64(M[v], 2);
            MK[v] = _mm512_mullo_epi64(M[v], S1(2 * n + 2)); MN[v] = _mm512_mullo_epi64(M[v], S1(2 * n));
        }
        for (int t = top; t >= 0; t--) {
            const V bit = S1((u64)1 << t);
            for (int v = 0; v < NV; v++) {
                const V m = M[v];
                V na = vmontl(_mm512_add_epi64(A[v], B[v]), _mm512_sub_epi64(_mm512_add_epi64(A[v], M4[v]), B[v]), m, MP[v]);
                V nb = vmontl(_mm512_add_epi64(A[v], A[v]), B[v], m, MP[v]);                    // (a+bi)^2, both below 2m
                V ta = na, tb = nb;
                for (u64 i = 1; i < n; i++) { ta = _mm512_add_epi64(ta, na); tb = _mm512_add_epi64(tb, nb); }
                V ca = _mm512_sub_epi64(MK[v], _mm512_add_epi64(ta, nb));                       // -(n na + nb)  in (0, (2n+2)m]
                V cb = _mm512_sub_epi64(_mm512_add_epi64(na, MN[v]), tb);                       //  na - n nb    in (0, (2n+2)m)
                ca = _mm512_min_epu64(ca, _mm512_sub_epi64(ca, M4[v]));                         // back into [0, 4m]
                cb = _mm512_min_epu64(cb, _mm512_sub_epi64(cb, M4[v]));
                K mk = _mm512_test_epi64_mask(E[v], bit);
                A[v] = _mm512_mask_mov_epi64(na, mk, ca); B[v] = _mm512_mask_mov_epi64(nb, mk, cb);
            }
        }
        for (int v = 0; v < NV; v++) {                                                           // full reduction
            V m2 = _mm512_add_epi64(M[v], M[v]);
            A[v] = vred(vred(vred(A[v], m2), M[v]), M[v]); B[v] = vred(vred(vred(B[v], m2), M[v]), M[v]);
        }
    } else {
        for (int t = top; t >= 0; t--) {
            const V bit = S1((u64)1 << t);
            for (int v = 0; v < NV; v++) {
                const V m = M[v];
                V na = vmont(vaddm(A[v], B[v], m), vsubm(A[v], B[v], m), m, MP[v]);
                V nb = vmont(vaddm(A[v], A[v], m), B[v], m, MP[v]);
                V ta = na, tb = nb;
                for (u64 i = 1; i < n; i++) { ta = vaddm(ta, na, m); tb = vaddm(tb, nb, m); }
                V ca = vnegm(vaddm(ta, nb, m), m), cb = vsubm(na, tb, m);
                K mk = _mm512_test_epi64_mask(E[v], bit);
                A[v] = _mm512_mask_mov_epi64(na, mk, ca); B[v] = _mm512_mask_mov_epi64(nb, mk, cb);
            }
        }
    }
    for (int v = 0; v < NV; v++) {
        const V m = M[v];
        V P = vmont(A[v], S1(1), m, MP[v]), Q = vmont(B[v], S1(1), m, MP[v]);         // out of Montgomery form
        V Sv = _mm512_load_si512((const void *)(ss + 8 * v));
        for (int j = 0; j < maxs; j++) {                                               // divide by 2^s modulo m
            K mk = _mm512_cmpgt_epu64_mask(Sv, S1(j));
            V tp = _mm512_srli_epi64(_mm512_mask_add_epi64(P, _mm512_test_epi64_mask(P, S1(1)), P, m), 1);
            V tq = _mm512_srli_epi64(_mm512_mask_add_epi64(Q, _mm512_test_epi64_mask(Q, S1(1)), Q, m), 1);
            P = _mm512_mask_mov_epi64(P, mk, tp); Q = _mm512_mask_mov_epi64(Q, mk, tq);
        }
        V C0 = _mm512_load_si512((const void *)(c0a + 8 * v)), C1 = _mm512_load_si512((const void *)(c1a + 8 * v));
        for (int pos = 1; pos >= 0; pos--) {                                           // position D-1, then D
            V p0, p1, q0, q1;
            vsmul2(P, C0, C1, m, &p0, &p1); vsmul2(Q, C0, C1, m, &q0, &q1);
            p0 = _mm512_mask_mov_epi64(p0, n0[v], vnegm(p0, m)); q0 = _mm512_mask_mov_epi64(q0, n0[v], vnegm(q0, m));   // c0*P, c0*Q
            p1 = _mm512_mask_mov_epi64(p1, n1[v], vnegm(p1, m)); q1 = _mm512_mask_mov_epi64(q1, n1[v], vnegm(q1, m));   // c1*P, c1*Q
            V X = vsubm(p0, q1, m), Y = vaddm(p1, q0, m);                              // (c0 + c1 i)(P + Q i)
            V q, r;                                                                    // X/m, Y/m to 156 bits
            vstep(X, m, INVD[v], &q, &r); st->ax[pos][0] = _mm512_add_epi64(st->ax[pos][0], q);
            vstep(r, m, INVD[v], &q, &r); st->ax[pos][1] = _mm512_add_epi64(st->ax[pos][1], q);
            vstep(r, m, INVD[v], &q, &r); st->ax[pos][2] = _mm512_add_epi64(st->ax[pos][2], q);
            vstep(Y, m, INVD[v], &q, &r); st->ay[pos][0] = _mm512_add_epi64(st->ay[pos][0], q);
            vstep(r, m, INVD[v], &q, &r); st->ay[pos][1] = _mm512_add_epi64(st->ay[pos][1], q);
            vstep(r, m, INVD[v], &q, &r); st->ay[pos][2] = _mm512_add_epi64(st->ay[pos][2], q);
            if (pos) {                                                                 // times (-n + i) for position D
                V tp = P, tq = Q;
                for (u64 i = 1; i < n; i++) { tp = vaddm(tp, P, m); tq = vaddm(tq, Q, m); }
                V np = vnegm(vaddm(tp, Q, m), m), nq = vsubm(P, tq, m);
                P = np; Q = nq;
            }
        }
    }
    if (++st->pending >= 256) vflush(st);
}
static void *work(void *v){
    job *j = v; const u64 D = j->D; const int top = 63 - __builtin_clzll((D - 1) | 1); const int lazy = D < DLAZY;
#ifdef GBBP_NOFAST
    const int fast = 0;
#else
    const int fast = D < DFAST;
#endif
    vstate st; memset(&st, 0, sizeof st);
    for (int p = 0; p < 2; p++) {
        for (int i = 0; i < 3; i++) { st.ax[p][i] = Z; st.ay[p][i] = Z; }
        for (int i = 0; i < 2; i++) { st.fx[p][i] = Z; st.fy[p][i] = Z; }
    }
    u64 kk[LANES] __attribute__((aligned(64))); int cnt = 0;
#define CALL() do { if (fast && cnt == LANES) { if (nn == 2) vfast(kk, D, top, &st, 2); else vfast(kk, D, top, &st, 3); } \
                    else if (nn == 2) { if (lazy) vprocess(kk, cnt, D, top, &st, 2, 1); else vprocess(kk, cnt, D, top, &st, 2, 0); } \
                    else              { if (lazy) vprocess(kk, cnt, D, top, &st, 3, 1); else vprocess(kk, cnt, D, top, &st, 3, 0); } cnt = 0; } while (0)
    for (u64 k = j->k0; k < j->k1; k++) {
        if (k < 2 || !(ctab[k & 3][0] || ctab[k & 3][1])) continue;
        kk[cnt++] = k;
        if (cnt == LANES) CALL();
    }
    if (cnt) CALL();
    vflush(&st);
    for (int p = 0; p < 2; p++) {                                                      // q1/2^52 + q2/2^104 + q3/2^156
        j->sx[p] = (st.tx[p][0] << 76) + (st.tx[p][1] << 24) + (st.tx[p][2] >> 28) + st.sx2[p] + (st.gx1[p] << 76) + ((u128)st.gx2[p] << 24);
        j->sy[p] = (st.ty[p][0] << 76) + (st.ty[p][1] << 24) + (st.ty[p][2] >> 28) + st.sy2[p] + (st.gy1[p] << 76) + ((u128)st.gy2[p] << 24);
    }
    return 0;
}
#else
// ---- portable 64-bit build ---------------------------------------------------------------------------
#define BUILD "scalar"
#define DMAX ((u64)1 << 62)
#define L 4
static inline u64 addm(u64 a, u64 b, u64 m){ u64 s = a + b; return s >= m ? s - m : s; }      // a,b < m < 2^63
static inline u64 subm(u64 a, u64 b, u64 m){ return a >= b ? a - b : a + m - b; }
static inline u64 negm(u64 a, u64 m){ return a ? m - a : 0; }
static inline u64 mont(u64 a, u64 b, u64 m, u64 mp){                                           // a*b/2^64 mod m
    u128 t = (u128)a * b; u64 q = (u64)t * mp; u64 r = (u64)((t + (u128)q * m) >> 64);
    return r >= m ? r - m : r;
}
static inline u64 smul(u64 v, int c, u64 m){                                                   // c * v mod m, |c| <= 8
    int ac = c < 0 ? -c : c; u64 r = 0; for (int i = 0; i < ac; i++) r = addm(r, v, m);
    return c < 0 ? negm(r, m) : r;
}
static inline u128 frac128(u64 r, u64 m){                                                      // floor(2^128 r/m), r < m
#if defined(__x86_64__)
    u64 q1, r1, q2, r2;
    __asm__("divq %4" : "=a"(q1), "=d"(r1) : "a"((u64)0), "d"(r), "r"(m) : "cc");
    __asm__("divq %4" : "=a"(q2), "=d"(r2) : "a"((u64)0), "d"(r1), "r"(m) : "cc");
    (void)r2; return ((u128)q1 << 64) | q2;
#else
    u128 t = (u128)r << 64; u64 hi = (u64)(t / m); u64 rem = (u64)(t % m);
    return ((u128)hi << 64) | (u64)(((u128)rem << 64) / m);
#endif
}
static inline __attribute__((always_inline)) void process(const u64 *kk, int cnt, u64 D, int top, job *j, const u64 n){
    u64 m[L], mp[L], e[L], a[L], b[L]; int s[L];
    for (int l = 0; l < L; l++) {
        u64 k = l < cnt ? kk[l] : 3;
        s[l] = __builtin_ctzll(k); m[l] = k >> s[l];
        u64 inv = m[l]; for (int i = 0; i < 5; i++) inv *= 2 - m[l] * inv;
        mp[l] = (u64)0 - inv; e[l] = l < cnt ? D - 1 - k : 0;
        a[l] = ((u64)0 - m[l]) % m[l]; b[l] = 0;                                 // 1 in Montgomery form
    }
    for (int t = top; t >= 0; t--) {
        for (int l = 0; l < L; l++) {
            const u64 M = m[l];
            u64 na = mont(addm(a[l], b[l], M), subm(a[l], b[l], M), M, mp[l]);
            u64 nb = mont(addm(a[l], a[l], M), b[l], M, mp[l]);
            u64 ta = na, tb = nb;
            for (u64 i = 1; i < n; i++) { ta = addm(ta, na, M); tb = addm(tb, nb, M); }
            u64 ca = negm(addm(ta, nb, M), M), cb = subm(na, tb, M);
            u64 mask = (u64)0 - ((e[l] >> t) & 1);
            a[l] = (ca & mask) | (na & ~mask); b[l] = (cb & mask) | (nb & ~mask);
        }
    }
    for (int l = 0; l < cnt; l++) {
        const u64 M = m[l], k = kk[l]; const int c0 = ctab[k & 3][0], c1 = ctab[k & 3][1];
        if (M > 1) {
            u64 P = mont(a[l], 1, M, mp[l]), Q = mont(b[l], 1, M, mp[l]);
            for (int i = 0; i < s[l]; i++) { P = (P & 1) ? (P + M) >> 1 : P >> 1; Q = (Q & 1) ? (Q + M) >> 1 : Q >> 1; }
            for (int pos = 1; pos >= 0; pos--) {
                u64 X = addm(smul(P, c0, M), smul(Q, -c1, M), M), Y = addm(smul(P, c1, M), smul(Q, c0, M), M);
                j->sx[pos] += frac128(X, M); j->sy[pos] += frac128(Y, M);
                if (pos) {
                    u64 tp = P, tq = Q;
                    for (u64 i = 1; i < n; i++) { tp = addm(tp, P, M); tq = addm(tq, Q, M); }
                    u64 np = negm(addm(tp, Q, M), M), nq = subm(P, tq, M); P = np; Q = nq;
                }
            }
        }
        if (needs_two_adic(k, s[l])) {
            two_adic(k, D - k, s[l], M, n, &j->sx[0], &j->sy[0]);
            two_adic(k, D - 1 - k, s[l], M, n, &j->sx[1], &j->sy[1]);
        }
    }
}
static void *work(void *v){
    job *j = v; const u64 D = j->D; const int top = 63 - __builtin_clzll((D - 1) | 1);
    u64 kk[L]; int cnt = 0;
    for (u64 k = j->k0; k < j->k1; k++) {
        if (k < 2 || !(ctab[k & 3][0] || ctab[k & 3][1])) continue;
        kk[cnt++] = k;
        if (cnt == L) { if (nn == 2) process(kk, cnt, D, top, j, 2); else process(kk, cnt, D, top, j, 3); cnt = 0; }
    }
    if (cnt) { if (nn == 2) process(kk, cnt, D, top, j, 2); else process(kk, cnt, D, top, j, 3); }
    return 0;
}
#endif

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
static void hex128(u128 v){ printf(" %016llx%016llx", (unsigned long long)(v >> 64), (unsigned long long)v); }

int main(int argc, char **argv){
    if (argc < 5) { fprintf(stderr, "usage: gbbp3 D n threads mode(pi|mix) [k_lo k_hi]     (%s build)\n", BUILD); return 2; }
    u64 D = strtoull(argv[1], 0, 10); nn = strtoull(argv[2], 0, 10); int nt = atoi(argv[3]);
    int pi = !strcmp(argv[4], "pi");
    if (nn != 2 && nn != 3) { fprintf(stderr, "n must be 2 or 3\n"); return 2; }
    if (pi && nn != 2) { fprintf(stderr, "mode pi needs n = 2\n"); return 2; }
    if (D < 2 || D >= DMAX) { fprintf(stderr, "D out of range for the %s build\n", BUILD); return 2; }
    ctab = pi ? C2PI : (nn == 3 ? C3 : C2);
#ifdef HAVE_TABLES
    make_tables();
#endif
    u64 lo = argc > 6 ? strtoull(argv[5], 0, 10) : 1, hi = argc > 6 ? strtoull(argv[6], 0, 10) : D;
    if (hi > D) hi = D;                                  // k = D belongs to position D only; the caller adds c_D / D
    if (lo > hi) lo = hi;
    if (nt < 1) nt = 1;
    if (nt > 256) nt = 256;
    double t0 = now(); pthread_t th[256]; static job jb[256];
    for (int i = 0; i < nt; i++) {
        memset(&jb[i], 0, sizeof(job));
        jb[i].D = D; jb[i].k0 = lo + (u64)((u128)(hi - lo) * i / nt); jb[i].k1 = lo + (u64)((u128)(hi - lo) * (i + 1) / nt);
        pthread_create(&th[i], 0, work, &jb[i]);
    }
    u128 sx[2] = {0, 0}, sy[2] = {0, 0};
    for (int i = 0; i < nt; i++) { pthread_join(th[i], 0); for (int p = 0; p < 2; p++) { sx[p] += jb[i].sx[p]; sy[p] += jb[i].sy[p]; } }
    printf("%llu %llu %s %llu %llu", (unsigned long long)D, (unsigned long long)nn, argv[4], (unsigned long long)lo, (unsigned long long)hi);
    hex128(sx[0]); hex128(sy[0]); hex128(sx[1]); hex128(sy[1]);
    printf(" %.1f %s\n", now() - t0, BUILD);
    return 0;
}
