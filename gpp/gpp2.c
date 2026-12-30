// gpp2: digit-extraction sums for the Gaussian-integer base beta = -2 + i, grouped by prime powers.
// Fast version of gpp1: primes above sqrt(n) are handled NL at a time in double-precision arithmetic with
// fused multiply-adds (every product is reduced exactly, as in gbbp4's floating-point build); everything else
// uses gpp1's exact integer routines. -DGPP_NOFP switches the fast path off (the result is then gpp1's).
//
// For a position parameter n it computes the four class sums
//     G_r(n) = sum over 1 <= k <= n, k = r mod 4, of  beta^(n-k) / k        (mod Z[i]),   r = 0, 1, 2, 3,
// restricted to the prime powers q = p^a (a >= 1) with p in [p_lo, p_hi). Summed over all primes p <= n this is
// the whole sum, because 1/k splits into fractions over the prime powers dividing k (partial fractions, mod 1).
// Any series sum c_(k mod 4) / (k beta^k) with Gaussian-integer c is then a combination of the four G_r:
//     pi:             c = 0, -6+2i, -4i, 6+2i      (k mod 4 = 0, 1, 2, 3)
//     log 2:          c = 0, -1+i, 2, -1-i
//     log 5:          c = 1, -3+2i, 1, -3-2i
//     2 arctan(1/2):  c = i, -2+i, i, 2+i
// gbbp4's H1 for position D is  sum_r c_r G_r(D-1).
//
// The grouping of a digit-extraction sum by prime powers is due to Robert Smith (2026) and Prajay Basu (2026)
// for binary BBP-type series; this file carries it to Z[i]. What replaces their Euler-criterion step here is
// the Frobenius map: modulo a prime p (not 2 or 5), beta^p = beta if p = 1 mod 4 and conj(beta) if p = 3 mod 4,
// so for k = p*j all the powers beta^(n - p*j) come from the single power beta^(n mod p).
//
// Speed notes: at position 10^13 about half of the primes lie in the top half of the range, where each prime
// costs one modular power and almost nothing else; there the prime sieve itself was the largest cost until it
// was rewritten (patterns for the primes up to 61, cache-sized segments, one sweep for the large primes) and
// then packed to 8 bits for every 30 numbers ("the packed sieve" below).
//
// Range: n < 2^47 (about 1.4 x 10^14). Below 2^44 the power loop is the plain one; from 2^44 on it reduces once
// more after each multiplication by beta, so that its residues stay below 0.57 p (see ERROR_BOUNDS.md).
//
// Usage: gpp2 n [threads [p_lo p_hi]]        (default: all primes up to n)
// Output: n p_lo p_hi  G0re G0im G1re G1im G2re G2im G3re G3im  primes steps seconds build
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <time.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128; typedef __int128 i128;
#ifdef GPP_NOFP
#define BUILD "gpp2-exact-c"
#else
#ifndef GPP_KPOW
#if defined(__AVX512F__)
#define GPP_KPOW 1
#else
#define GPP_KPOW 2
#endif
#endif
#define KP_STR2(x) #x
#define KP_STR(x) KP_STR2(x)
#ifdef GPP_FAULTS
#define BUILD "gpp2-fp-j" KP_STR(GPP_KPOW) "-FAULTS"
#else
#define BUILD "gpp2-fp-j" KP_STR(GPP_KPOW)
#endif
#endif

typedef struct { u64 x, y; } gz;                                  // a Gaussian residue x + i y
typedef struct { u128 g[4][2]; u64 nprime, npow, steps, nsf, nchk; } acc;

static inline u64 addm(u64 a, u64 b, u64 m){ u64 s = a + b; return s >= m ? s - m : s; }       // a, b < m < 2^63
static inline u64 subm(u64 a, u64 b, u64 m){ return a >= b ? a - b : a + m - b; }
static inline u128 frac128(u64 x, u64 k){                                                       // floor(x 2^128 / k), x < k
    u128 n = (u128)x << 64; u64 hi = (u64)(n / k), r = (u64)(n % k);
    return ((u128)hi << 64) | (u64)(((u128)r << 64) / k);
}

// ---- Montgomery arithmetic modulo an odd m < 2^62 ----------------------------------------------------------
typedef struct { u64 m, mi, r1, r2; double im; } mc;
static inline void mc_init(mc *c, u64 m){
    c->m = m; u64 inv = m; for (int i = 0; i < 6; i++) inv *= 2 - m * inv;
    c->mi = (u64)0 - inv; c->r1 = ((u64)0 - m) % m; c->r2 = (u64)((u128)c->r1 * c->r1 % m); c->im = 1.0 / (double)m;
}
static inline u64 mmul(const mc *c, u64 a, u64 b){                 // a b / 2^64 mod m
    u128 t = (u128)a * b; u64 q = (u64)t * c->mi; u64 r = (u64)((t + (u128)q * c->m) >> 64);
    return r >= c->m ? r - c->m : r;
}
static inline u64 redsmall(i64 v, u64 m, double im){               // v mod m for |v| < 2^52
    i64 q = (i64)floor((double)v * im), r = v - q * (i64)m;
    while (r < 0) r += (i64)m;
    while (r >= (i64)m) r -= (i64)m;
    return (u64)r;
}
static inline gz gsqr(const mc *c, gz a){ gz r; r.x = mmul(c, addm(a.x, a.y, c->m), subm(a.x, a.y, c->m)); r.y = mmul(c, addm(a.x, a.x, c->m), a.y); return r; }
static inline gz gmul(const mc *c, gz a, gz b){
    gz r; r.x = subm(mmul(c, a.x, b.x), mmul(c, a.y, b.y), c->m); r.y = addm(mmul(c, a.x, b.y), mmul(c, a.y, b.x), c->m); return r;
}
static inline gz gadd(const mc *c, gz a, gz b){ gz r; r.x = addm(a.x, b.x, c->m); r.y = addm(a.y, b.y, c->m); return r; }
static inline gz gmb(const mc *c, gz a, int s){                    // times -2 + s i   (s = +1: beta, s = -1: conj(beta))
    const u64 m = c->m, x2 = addm(a.x, a.x, m), y2 = addm(a.y, a.y, m); gz r;
    if (s > 0) { r.x = subm(0, addm(x2, a.y, m), m); r.y = subm(a.x, y2, m); }
    else       { r.x = subm(a.y, x2, m);             r.y = subm(0, addm(a.x, y2, m), m); }
    return r;
}
static inline gz gmb4(const mc *c, gz a, int s){                   // times (-2 + s i)^4 = -7 - 24 s i
    const i64 x = (i64)a.x, y = (i64)a.y; gz r;
    r.x = redsmall(-7 * x + 24 * s * y, c->m, c->im); r.y = redsmall(-24 * s * x - 7 * y, c->m, c->im); return r;
}
static gz gpowb(const mc *c, u64 e, int s){                        // (-2 + s i)^e, Montgomery form
    gz z = { c->r1, 0 }; if (!e) return z;
    for (int t = 63 - __builtin_clzll(e); t >= 0; t--) { z = gsqr(c, z); if ((e >> t) & 1) z = gmb(c, z, s); }
    return z;
}

// Horner sum over j = ja .. jb of  bp^(jb - j) * g_j  per class r of k = p*j, with bp = -2 + s i and
// g_j = 1/j mod p (0 if p | j). tab[x] = 1/x in Montgomery form for the residues x that occur.
// Within a class the j are 4 apart, so each step is: T_r <- T_r * bp^4 + g_j.
static void window(const mc *c, u64 p, int s, u64 ja, u64 jb, const u64 *tab, int wrap, gz S[4], u64 *steps){
    gz T[4]; u64 last[4]; int has[4];
    for (int r = 0; r < 4; r++) { T[r].x = T[r].y = 0; last[r] = 0; has[r] = 0; S[r].x = S[r].y = 0; }
    if (ja > jb) return;
    u64 jm = wrap ? ja % p : ja; const unsigned p3 = (unsigned)(p & 3);
    for (u64 j = ja; j <= jb; j++) {
        const unsigned r = (p3 * (unsigned)(j & 3)) & 3;
        gz t = has[r] ? gmb4(c, T[r], s) : T[r];
        if (jm) t.x = addm(t.x, tab[jm], c->m);
        T[r] = t; last[r] = j; has[r] = 1;
        if (wrap && ++jm == p) jm = 0;
        if (!wrap) jm = j + 1;
    }
    *steps += jb - ja + 1;
    for (int r = 0; r < 4; r++) if (has[r]) { gz t = T[r]; for (u64 d = jb - last[r]; d; d--) t = gmb(c, t, s); S[r] = t; }
}

// ---- a prime p other than 2 and 5: the part of the sums over p itself (exponent a = 1) ---------------------
#define CF_MIN 512                                                 // closed form for primes from here on that have n/p >= p
static int gnocf;                                                  // GPP_NOCF set: the old window for every prime (for tests)
static void prime_closed(const mc *c, u64 p, int s, u64 M, u64 *tab, gz S[4], u64 *steps);
#ifndef GPP_NOFP
static int sf_tail(const mc *c, u64 p, int s, u64 M, u64 R, gz Tw[4], u64 *steps);   // the last R cofactors from the shared fractions
static void tail_check(const mc *c, u64 p, int s, u64 M, u64 R, u64 *tab, gz Tw[4]);
#ifdef GPP_FAULTS
static int gfault;
#endif
#endif
static void prime_path(u64 p, u64 n, acc *A, u64 *tab){
    const u64 M = n / p; if (!M) return;
    mc c; mc_init(&c, p);
    const int s = (p & 3) == 1 ? 1 : -1;                          // beta^p = -2 + s i  (mod p)
    const gz E = gpowb(&c, n - p * M, 1);                         // beta^(n mod p)
    gz S[4];
    if (M >= p && p >= CF_MIN && !gnocf) {
        prime_closed(&c, p, s, M, tab, S, &A->steps);
    } else {
    const u64 lim = M < p ? M : p - 1;
    tab[1] = c.r1;
    for (u64 x = 2; x <= lim; x++) tab[x] = mmul(&c, mmul(&c, p - p / x, c.r2), tab[p % x]);   // 1/x = -(p div x)/(p mod x)
    if (M < 4 * p) {
        window(&c, p, s, 1, M, tab, M >= p, S, &A->steps);
    } else {                                                      // the summand has period 4p in j: one period, then a geometric sum
        const u64 L = 4 * p, Tf = M / L, R = M % L;
        gz Cw[4], Aw[4];
        window(&c, p, s, M - L + 1, M - R, tab, 1, Cw, &A->steps);
        window(&c, p, s, M - R + 1, M, tab, 1, Aw, &A->steps);
        const gz bR = gpowb(&c, R, s), one = { c.r1, 0 }, z = gmb4(&c, one, 1);   // z = beta^4 = (beta^p)^(4p) mod p
        gz pw = one, geo = { 0, 0 };                              // pw = z^k, geo = 1 + z + ... + z^(k-1)
        for (int t = Tf ? 63 - __builtin_clzll(Tf) : -1; t >= 0; t--) {
            geo = gmul(&c, geo, gadd(&c, one, pw)); pw = gsqr(&c, pw);
            if ((Tf >> t) & 1) { geo = gadd(&c, gmul(&c, geo, z), one); pw = gmul(&c, pw, z); }
        }
        for (int r = 0; r < 4; r++) {
            const gz B = gadd(&c, gmul(&c, bR, Cw[r]), Aw[r]);
            S[r] = gadd(&c, gmul(&c, Aw[r], pw), gmul(&c, B, geo));
        }
    }
    }
    for (int r = 0; r < 4; r++) {
        if (!(S[r].x | S[r].y)) continue;                         // no cofactor of this class: nothing to add
        const gz X = gmul(&c, E, S[r]);
        A->g[r][0] += frac128(mmul(&c, X.x, 1), p); A->g[r][1] += frac128(mmul(&c, X.y, 1), p);
    }
    A->nprime++;
}

// ---- any prime power q = p^a: plain arithmetic modulo q (used for a >= 2 and for p = 2, 5) -----------------
static inline u64 mulq(u64 a, u64 b, u64 q){ return (u64)((u128)a * b % q); }
static gz qmul(gz a, gz b, u64 q){ gz r; r.x = subm(mulq(a.x, b.x, q), mulq(a.y, b.y, q), q); r.y = addm(mulq(a.x, b.y, q), mulq(a.y, b.x, q), q); return r; }
static gz qadd(gz a, gz b, u64 q){ gz r; r.x = addm(a.x, b.x, q); r.y = addm(a.y, b.y, q); return r; }
static gz qpow(gz b, u64 e, u64 q){ gz r = { 1 % q, 0 }; while (e) { if (e & 1) r = qmul(r, b, q); b = qmul(b, b, q); e >>= 1; } return r; }
static u64 invq(u64 a, u64 q){                                     // 1/a mod q, gcd(a, q) = 1
    i128 t = 0, nt = 1, r = q, nr = a % q;
    while (nr) { const i128 d = r / nr; i128 w = t - d * nt; t = nt; nt = w; w = r - d * nr; r = nr; nr = w; }
    if (t < 0) t += q;
    return (u64)t;
}
// ---- closed form for whole blocks of p consecutive cofactors (primes with n/p >= p) ------------------------
// For y in Z[i] prime to p:   sum over t = 1 .. p-1 of y^t / t  =  (1 - y^p - (1 - y)^p) / p   (mod p),
// with y lifted to Z[i]/(p^2). With y = i^u / beta^p this is the sum over a whole block of p consecutive
// cofactors j, twisted by i^(u j); the four twists give the four classes. What is left of the old 4p-step
// window is a tail of at most (p - 1)/2 cofactors. All of it is exact arithmetic, so the sums are the window's.
static gz gpowg(const mc *c, gz b, u64 e){ gz r = { c->r1, 0 }; while (e) { if (e & 1) r = gmul(c, r, b); b = gsqr(c, b); e >>= 1; } return r; }
static inline gz gtimes_i(gz a, u64 m){ gz r; r.x = a.y ? m - a.y : 0; r.y = a.x; return r; }
static void prime_closed(const mc *c, u64 p, int s, u64 M, u64 *tab, gz S[4], u64 *steps){
    const u64 q = p * p, R = M % p;
    gz Tw[4]; int tail = 0;
#ifndef GPP_NOFP
    tail = sf_tail(c, p, s, M, R, Tw, steps);                     // 1: the last R cofactors are done, from the shared fractions
#ifdef GPP_FAULTS
    if (tail && gfault == 5) Tw[0].x = Tw[0].x + 1 < p ? Tw[0].x + 1 : 0;
#endif
    if (tail) tail_check(c, p, s, M, R, tab, Tw);                 // check as you go: now and then the old way as well
#endif
    const int comp = !tail && (p - 1 - R) < R;                    // otherwise: sum the shorter side of the last block
    const u64 Qb = M / p + (comp ? 1 : 0);                        // whole blocks taken by the closed form
    const u64 i5 = invq(5 % p, p), i4 = mmul(c, invq(4 % p, p), c->r2);
    const gz ib = { mulq(p - 2, i5, p), mulq(s > 0 ? p - 1 : 1, i5, p) };        // 1/(-2 + s i), plain residues
    const gz ibm = { mmul(c, ib.x, c->r2), mmul(c, ib.y, c->r2) };               // the same in Montgomery form
    const gz ibeta = { ibm.x, mmul(c, mulq(p - 1, i5, p), c->r2) };              // 1/beta = (-2 - i)/5
    const gz one = { c->r1, 0 }, bQ = gpowb(c, Qb, 1);            // (beta^p)^(p Qb) = beta^Qb
    gz T[4], y = ib;
    for (int u = 0; u < 4; u++) {
        if (u) y = gtimes_i(y, p);                                // y = i^u / (-2 + s i)
        const gz om = { (1 + q - y.x) % q, y.y ? q - y.y : 0 };   // 1 - y (mod p^2)
        const gz A = qpow(om, p, q), B = qpow(y, p, q);
        const u64 wx = (1 + 2 * q - B.x - A.x) % q, wy = (2 * q - B.y - A.y) % q;
        if (wx % p || wy % p) { fprintf(stderr, "closed form: not divisible at p = %llu\n", (unsigned long long)p); exit(3); }
        const gz W = { mmul(c, wx / p, c->r2), mmul(c, wy / p, c->r2) };         // sum over t = 1 .. p-1 of y^t / t
        gz z = ibeta;                                             // z = y^p = i^(s u) / beta
        for (int v = (s > 0 ? u : (4 - u) & 3); v > 0; v--) z = gtimes_i(z, p);
        gz pw = one, geo = { 0, 0 };                              // geo = 1 + z + ... + z^(Qb - 1)
        for (int t = Qb ? 63 - __builtin_clzll(Qb) : -1; t >= 0; t--) {
            geo = gmul(c, geo, gadd(c, one, pw)); pw = gsqr(c, pw);
            if ((Qb >> t) & 1) { geo = gadd(c, gmul(c, geo, z), one); pw = gmul(c, pw, z); }
        }
        T[u] = gmul(c, bQ, gmul(c, W, geo));                      // sum over j <= p Qb of i^(u j) (beta^p)^(p Qb - j) / j
    }
    gz F[4];                                                      // F: the same sum per class of k = p j
    for (int r = 0; r < 4; r++) {
        const int rp = (int)((r * (p & 3)) & 3);
        gz a = { 0, 0 };
        for (int u = 0; u < 4; u++) { gz t = T[u]; for (int v = (4 - ((u * rp) & 3)) & 3; v > 0; v--) t = gtimes_i(t, p); a = gadd(c, a, t); }
        F[r].x = mmul(c, a.x, i4); F[r].y = mmul(c, a.y, i4);
    }
    tab[1] = c->r1;
    if (!comp) {                                                  // S(M) = (beta^p)^R F + the last R cofactors
        if (!tail) {
            for (u64 x = 2; x <= R; x++) tab[x] = mmul(c, mmul(c, p - p / x, c->r2), tab[p % x]);
            window(c, p, s, M - R + 1, M, tab, 1, Tw, steps);
        }
        const gz bR = gpowb(c, R, s);
        for (int r = 0; r < 4; r++) S[r] = gadd(c, gmul(c, bR, F[r]), Tw[r]);
    } else {                                                      // S(M) = (beta^p)^-(K+1) F - (beta^p)^-K (the next K cofactors), K = p - 1 - R
        const u64 K = p - 1 - R;
        for (u64 x = 2; x <= K; x++) tab[x] = mmul(c, mmul(c, p - p / x, c->r2), tab[p % x]);
        for (u64 x = 1; x <= K; x++) tab[p - x] = p - tab[x];     // 1/(p - x) = -1/x
        window(c, p, s, M + 1, M + K, tab, 1, Tw, steps);
        const gz iK = gpowg(c, ibm, K), iK1 = gmul(c, iK, ibm);
        for (int r = 0; r < 4; r++) {
            const gz neg = { Tw[r].x ? p - Tw[r].x : 0, Tw[r].y ? p - Tw[r].y : 0 };
            S[r] = gadd(c, gmul(c, iK1, F[r]), gmul(c, iK, neg));
        }
    }
}

#ifndef GPP_NOFP
// The loop of power_path for an odd prime power q, with Montgomery multiplications in place of the divisions
// and with the inverses of the cofactors found a block at a time (one inversion per block instead of one per
// cofactor). Exact arithmetic, and the same residues at the end; the build without floating point keeps the
// plain loop. GPP_NOPWM: the plain loop here too (and for the powers of two, which have a loop of their own below).
#define PWBLK 1024
static int gnopwm;
static gz power_loop(const u64 q, const u64 p, const u64 M, const u64 len, const int block, const u64 R, const gz yq, gz S[4], gz Ap[4]){
    mc c; mc_init(&c, q);
    const gz ym = { mmul(&c, yq.x, c.r2), mmul(&c, yq.y, c.r2) };
    gz Sm[4], Am[4], pw = { c.r1, 0 };
    for (int r = 0; r < 4; r++) { Sm[r].x = Sm[r].y = 0; Am[r] = Sm[r]; }
    u64 xs[PWBLK], pre[PWBLK]; unsigned short at[PWBLK];
    const unsigned q3 = (unsigned)(q & 3);
    for (u64 jj = 0; jj < len; ) {
        if (block && jj == R) for (int r = 0; r < 4; r++) Am[r] = Sm[r];
        u64 end = jj + PWBLK < len ? jj + PWBLK : len;
        if (block && jj < R && end > R) end = R;                   // the copy at jj = R falls on a block's edge
        const int cnt = (int)(end - jj); int nv = 0; u64 run = c.r1;
        const u64 j = M - jj; u64 xq = j % q, xp = j % p;          // j goes down, and so do its residues
        for (int i = 0; i < cnt; i++) {
            if (xp) { const u64 xm = mmul(&c, xq, c.r2); run = mmul(&c, run, xm); xs[nv] = xm; pre[nv] = run; at[nv] = (unsigned short)i; nv++; }
            xq = xq ? xq - 1 : q - 1; xp = xp ? xp - 1 : p - 1;
        }
        if (nv) {
            u64 u = mmul(&c, invq(mmul(&c, run, 1), q), c.r2);     // 1 / (the product of the block's cofactors)
            for (int k = nv - 1; k >= 0; k--) { const u64 x = xs[k]; xs[k] = mmul(&c, u, k ? pre[k - 1] : c.r1); u = mmul(&c, u, x); }
        }
        for (int i = 0, k = 0; i < cnt; i++) {
            if (k < nv && at[k] == i) {
                const unsigned r = (q3 * (unsigned)((j - (u64)i) & 3)) & 3;
                Sm[r].x = addm(Sm[r].x, mmul(&c, pw.x, xs[k]), q); Sm[r].y = addm(Sm[r].y, mmul(&c, pw.y, xs[k]), q); k++;
            }
            pw = gmul(&c, pw, ym);
        }
        jj = end;
    }
    for (int r = 0; r < 4; r++) {
        S[r].x = mmul(&c, Sm[r].x, 1); S[r].y = mmul(&c, Sm[r].y, 1); Ap[r].x = mmul(&c, Am[r].x, 1); Ap[r].y = mmul(&c, Am[r].y, 1);
    }
    const gz out = { mmul(&c, pw.x, 1), mmul(&c, pw.y, 1) };
    return out;
}
// The same loop for a power of two, q = 2^a: a product modulo q is the low a bits of the 64-bit product, and
// the inverse of an odd cofactor comes from five Newton steps, so there is no division at all.
static gz pow2_loop(const u64 q, const u64 M, const u64 len, const int block, const u64 R, const gz yq, gz S[4], gz Ap[4]){
    const u64 mask = q - 1; const unsigned q3 = (unsigned)(q & 3);
    gz pw = { 1 & mask, 0 };
    for (u64 jj = 0; jj < len; jj++) {
        if (block && jj == R) for (int r = 0; r < 4; r++) Ap[r] = S[r];
        const u64 j = M - jj;
        if (j & 1) {
            const unsigned r = (q3 * (unsigned)(j & 3)) & 3;
            u64 iv = (3 * j) ^ 2; for (int i = 0; i < 4; i++) iv *= 2 - j * iv;    // 1/j modulo 2^64
            S[r].x = (S[r].x + pw.x * iv) & mask; S[r].y = (S[r].y + pw.y * iv) & mask;
        }
        const u64 x = (pw.x * yq.x - pw.y * yq.y) & mask, y = (pw.x * yq.y + pw.y * yq.x) & mask;
        pw.x = x; pw.y = y;
    }
    return pw;
}
#endif
#ifndef GPP_NOFP
// ---- check as you go, for prime powers -----------------------------------------------------------------------
// One prime power in POWCHECK (of those whose loop has at most POWCHECKMAX steps) is summed a second time by
// the plain loop, with a division for every product and an inversion for every cofactor, as the build without
// floating point does it. Both are exact, so the residues must be equal. GPP_CHECK=0 turns this off too.
#define POWCHECK 64
#define POWCHECKMAX ((u64)1 << 22)
static unsigned gcheck; static u64 gn;
#ifdef GPP_FAULTS
static int gfault;
#endif
static __thread u64 gpowers, gpowchk;
static void power_check(const u64 q, const u64 p, const u64 M, const u64 len, const int block, const u64 R, const gz yq,
                        const gz S[4], const gz Ap[4], const gz pw){
    if (!gcheck || len > POWCHECKMAX || gpowers++ % POWCHECK) return;
    gz S2[4], A2[4], pw2 = { 1 % q, 0 };
    for (int r = 0; r < 4; r++) { S2[r].x = S2[r].y = 0; A2[r] = S2[r]; }
    for (u64 jj = 0; jj < len; jj++) {
        if (block && jj == R) for (int r = 0; r < 4; r++) A2[r] = S2[r];
        const u64 j = M - jj;
        if (j % p) {
            const unsigned r = ((unsigned)(q & 3) * (unsigned)(j & 3)) & 3; const u64 iv = invq(j % q, q);
            S2[r].x = addm(S2[r].x, mulq(pw2.x, iv, q), q); S2[r].y = addm(S2[r].y, mulq(pw2.y, iv, q), q);
        }
        pw2 = qmul(pw2, yq, q);
    }
    int bad = pw2.x != pw.x || pw2.y != pw.y;
    for (int r = 0; r < 4; r++) bad |= S2[r].x != S[r].x || S2[r].y != S[r].y || A2[r].x != Ap[r].x || A2[r].y != Ap[r].y;
    if (bad) {
        fprintf(stderr, "check as you go: the two loops disagree for the prime power %llu = %llu^a (n = %llu)\n",
                (unsigned long long)q, (unsigned long long)p, (unsigned long long)gn);
        exit(4);
    }
    gpowchk++;
}
#endif
static void power_path(u64 q, u64 p, u64 n, acc *A){
    const u64 M = n / q; if (!M) return;
    const gz beta = { (q - 2 % q) % q, 1 % q }, yq = qpow(beta, q, q), one = { 1 % q, 0 };
    const u64 L = (q & 1) ? 4 * q : (q & 2) ? 2 * q : q;          // period of the summand in j
    const int block = M >= 2 * L;
    const u64 len = block ? L : M, R = block ? M % L : 0, Tf = block ? M / L : 0;
    gz S[4], Ap[4]; for (int r = 0; r < 4; r++) { S[r].x = S[r].y = 0; Ap[r] = S[r]; }
    gz pw = one;                                                  // pw = (beta^q)^(M - j), going down from j = M
#ifndef GPP_NOFP
    if (!gnopwm) {                                                // the same loop with cheaper arithmetic
        pw = (q & 1) ? power_loop(q, p, M, len, block, R, yq, S, Ap) : pow2_loop(q, M, len, block, R, yq, S, Ap);
#ifdef GPP_FAULTS
        if (gfault == 6) S[0].x = S[0].x + 1 < q ? S[0].x + 1 : 0;
#endif
        power_check(q, p, M, len, block, R, yq, S, Ap, pw);       // check as you go: now and then the plain loop as well
    } else
#endif
    for (u64 jj = 0; jj < len; jj++) {
        if (block && jj == R) for (int r = 0; r < 4; r++) Ap[r] = S[r];
        const u64 j = M - jj;
        if (j % p) {
            const unsigned r = ((unsigned)(q & 3) * (unsigned)(j & 3)) & 3; const u64 iv = invq(j % q, q);
            S[r].x = addm(S[r].x, mulq(pw.x, iv, q), q); S[r].y = addm(S[r].y, mulq(pw.y, iv, q), q);
        }
        pw = qmul(pw, yq, q);
    }
    A->steps += len;
    if (block) {
        const gz z = pw; gz zp = one, geo = { 0, 0 };
        for (int t = Tf ? 63 - __builtin_clzll(Tf) : -1; t >= 0; t--) {
            geo = qmul(geo, qadd(one, zp, q), q); zp = qmul(zp, zp, q);
            if ((Tf >> t) & 1) { geo = qadd(qmul(geo, z, q), one, q); zp = qmul(zp, z, q); }
        }
        for (int r = 0; r < 4; r++) S[r] = qadd(qmul(Ap[r], zp, q), qmul(S[r], geo, q), q);
    }
    const gz E = qpow(beta, n - q * M, q);
    for (int r = 0; r < 4; r++) { const gz X = qmul(E, S[r], q); A->g[r][0] += frac128(X.x, q); A->g[r][1] += frac128(X.y, q); }
    A->npow++;
}
static void do_prime(u64 p, u64 n, acc *A, u64 *tab){
    if (p == 2 || p == 5) { for (u64 q = p; ; q *= p) { power_path(q, p, n, A); if (q > n / p) break; } return; }
    prime_path(p, n, A, tab);
    if (p <= n / p) for (u64 q = p * p; ; q *= p) { power_path(q, p, n, A); if (q > n / p) break; }
}

// ---- fast path for primes above sqrt(n): NL primes at a time in double precision -----------------------------
// Residues are signed doubles. mm(a, b) returns a*b - q*m exactly (h + l is the exact product, q the nearest
// multiple of m), within 0.57 m of zero for m < 2^47; red(v) does the same for a small integer v.
#ifndef NL
#define NL 64                               // primes per batch: enough independent chains to keep the FMA units busy
#endif
#define MS 64                               // up to this many cofactors j: 1/j mod p from a closed form
#define CH 1024                             // beyond that: in chunks of CH, one modular inversion per chunk
#define FMA __builtin_fma
#define RINT __builtin_rint
static double BXd[45], BYd[45];             // beta^j = BXd[j] + i BYd[j], exact
static int gwide;                           // n >= 2^44 (or GPP_WIDE set): the power loop keeps its residues below 0.57 m
static int TT[MS + 1][MS];                  // TT[j][b] = -1/b mod j: then (1 + p TT[j][p mod j]) / j is 1/j mod p
typedef struct { double pre[CH][NL]; } fpws;
static inline double mm(double a, double b, double m, double im){
    const double h = a * b, l = FMA(a, b, -h), q = RINT(h * im);
    return FMA(-q, m, h) + l;
}
static inline double red(double v, double m, double im){ return FMA(-RINT(v * im), m, v); }
static inline void horner(double *restrict tx, double *restrict ty, const double *restrict inv, const double *restrict SG,
                          const double *restrict Md, const double *restrict IM, const double *restrict Mdd, double jd){
    for (int v = 0; v < NL; v++) {                                    // T <- T * (-7 - 24 s i) + 1/j   where j <= M
        const double nx = red(FMA(24.0 * SG[v], ty[v], FMA(-7.0, tx[v], inv[v])), Md[v], IM[v]);
        const double ny = red(FMA(-24.0 * SG[v], tx[v], -7.0 * ty[v]), Md[v], IM[v]);
        const int act = jd <= Mdd[v];
        tx[v] = act ? nx : tx[v]; ty[v] = act ? ny : ty[v];
    }
}
#if GPP_KPOW
#include "kgen_pow.h"                       // the power loop written by kgen.py
#if defined(__AVX512F__)
#define KPOWN(ax, ay, md, im, e, sh) (GPP_KPOW >= 3 ? pown_f(ax, ay, md, im, e, sh) : pown_v(ax, ay, md, im, e, sh))
#elif defined(__aarch64__)
#define KPOWN(ax, ay, md, im, e, sh) (GPP_KPOW == 1 ? pown_n4(ax, ay, md, im, e, sh) : GPP_KPOW == 2 ? pown_n8(ax, ay, md, im, e, sh) : \
                                      GPP_KPOW == 3 ? pown_g4(ax, ay, md, im, e, sh) : pown_g8(ax, ay, md, im, e, sh))
#else
#define KPOWN(ax, ay, md, im, e, sh) pown_c(ax, ay, md, im, e, sh)
#endif
#endif
// ---- shared fractions ----------------------------------------------------------------------------------------
// For a prime p above sqrt(n) with M = n div p cofactors, the cofactor sum of class s is
//     W(M, s) = sum over j <= M, j = s mod 4, of beta^(M - j) / j      (its conjugate when p = 3 mod 4),
// one Gaussian fraction for every prime with that M. Its numerators (over the denominator L = lcm(1 .. M)) are
// worked out once, exactly; a prime then reduces them modulo p, 48 bits per multiplication, and divides by
// L mod p. M = 1 needs nothing: W = 1 in class 1.
//   M = 2 .. SFM            every M has its fraction W(M, s) in the table;
//   above, up to the cap    check points every 1/32: the table holds T(c, s) = W(c, s) / beta^(c - last j of the
//                           class), which is where the step-by-step loop stands after j = c; a prime with more
//                           cofactors starts there and takes the remaining steps one at a time.
#ifndef SFMAX
#define SFMAX 4096
#endif
#ifndef SFCKMAX
#define SFCKMAX 65536
#endif
#define SFSH 5
typedef struct { int K, KD, nf, M; double sgn[8]; const double *lim, *dl; unsigned char f[24]; } sfent;
static sfent *SF, *SFCK; static int SFM, SFNC, gnosf, gsflo = 2;
static inline double get48(const uint32_t *a, int len, int w){
    const int o = 48 * w, i = o >> 5, sh = o & 31;
    u128 v = i < len ? a[i] : 0; if (i + 1 < len) v |= (u128)a[i + 1] << 32; if (i + 2 < len) v |= (u128)a[i + 2] << 64;
    return (double)(u64)((v >> sh) & (((u64)1 << 48) - 1));
}
static void sf_die(const char *what, int M){ fprintf(stderr, "shared fractions: %s at M = %d\n", what, M); exit(1); }
// One table entry from eight numerators X (two's complement, cur limbs each, NW apart) and the denominator L.
static void sf_emit(sfent *e, int M, const uint32_t *X8, int NW, int cur, uint32_t *mag, const uint32_t *L, int lcur,
                    double *pool, size_t *used, size_t cap){
    int K = 1;
    for (int c = 0; c < 8; c++) {                                  // sign and magnitude of each numerator
        const uint32_t *X = X8 + (size_t)c * NW; uint32_t *Y = mag + (size_t)c * NW; const int neg = (int)(X[cur - 1] >> 31);
        if (X[cur - 1] != (neg ? 0xffffffffu : 0u)) sf_die("table overflow", M);
        if (neg) { u64 cy = 1; for (int i = 0; i < cur; i++) { cy += (u64)(uint32_t)~X[i]; Y[i] = (uint32_t)cy; cy >>= 32; } }
        else memcpy(Y, X, (size_t)cur * 4);
        int top = cur - 1; while (top > 0 && !Y[top]) top--;
        const int bits = Y[top] ? 32 * top + 32 - __builtin_clz(Y[top]) : 0, k = bits ? (bits + 47) / 48 : 1;
        if (k > K) K = k;
        e->sgn[c] = bits ? (neg ? -1.0 : 1.0) : 0.0;
    }
    if (*used + (size_t)8 * K > cap) sf_die("pool overflow", M);
    double *lim = pool + *used; *used += (size_t)8 * K;
    for (int t = 0; t < K; t++) for (int c = 0; c < 8; c++) lim[t * 8 + c] = get48(mag + (size_t)c * NW, cur, K - 1 - t);
    e->K = K; e->lim = lim; e->M = M; e->nf = 0; e->KD = 0;
    if (M <= MS) {                                                 // the prime powers of L packed into factors of at most MS
        int pw[32], np = 0, bins[24], nf = 0;
        for (int r = 2; r <= M; r++) { int isp = 1; for (int d = 2; d * d <= r; d++) if (r % d == 0) { isp = 0; break; }
                                        if (isp) { int t = r; while (t * r <= M) t *= r; pw[np++] = t; } }
        for (int i = 1; i < np; i++) { const int x = pw[i]; int j = i; while (j > 0 && pw[j - 1] < x) { pw[j] = pw[j - 1]; j--; } pw[j] = x; }
        for (int i = 0; i < np; i++) { int b = 0; while (b < nf && bins[b] * pw[i] > MS) b++; if (b == nf) bins[nf++] = pw[i]; else bins[b] *= pw[i]; }
        e->nf = nf; for (int b = 0; b < nf; b++) e->f[b] = (unsigned char)bins[b];
    } else {                                                       // L itself, 48 bits at a time, top first
        int top = lcur - 1; while (top > 0 && !L[top]) top--;
        const int bits = 32 * top + 32 - __builtin_clz(L[top]), KD = (bits + 47) / 48;
        if (*used + (size_t)KD > cap) sf_die("pool overflow", M);
        double *dl = pool + *used; *used += (size_t)KD;
        for (int t = 0; t < KD; t++) dl[t] = get48(L, lcur, KD - 1 - t);
        e->KD = KD; e->dl = dl;
    }
}
static inline int sf_nw(int M){ return (int)((2.7 * M + 64) / 32) + 4; }
static inline int sf_lw(int M){ return (int)((1.5 * M + 64) / 32) + 4; }
static void sf_build(int MT, int MC){
    SFM = 0; SFNC = 0; if (MT < 2) return;
    if (MC < MT) MC = MT;
    const int NW = sf_nw(MC), LW = sf_lw(MC);
    uint32_t *N = calloc((size_t)8 * NW, 4), *wk = malloc((size_t)8 * NW * 4), *mag = malloc((size_t)8 * NW * 4), *L = calloc((size_t)LW, 4), *Q = malloc((size_t)LW * 4);
    size_t cap = 0; int nck = 0;
    for (int M = 2; M <= MT; M++) cap += 8 * ((size_t)sf_nw(M) * 32 / 48 + 2) + (size_t)sf_lw(M) * 32 / 48 + 2;
    if (MC > MT) for (u64 c = (u64)MT; c <= (u64)MC; c += (c >> SFSH) ? (c >> SFSH) : 1) { nck++; cap += 8 * ((size_t)sf_nw((int)c) * 32 / 48 + 2) + (size_t)sf_lw((int)c) * 32 / 48 + 2; }
    double *pool = malloc(cap * sizeof *pool); size_t used = 0;
    SF = calloc((size_t)MT + 1, sizeof *SF); SFCK = calloc((size_t)nck + 1, sizeof *SFCK);
    L[0] = 1; int cur = sf_nw(1), lcur = sf_lw(1); u64 nextck = nck ? (u64)MT : 0;
    for (int M = 1; M <= MC; M++) {                                // N holds T(M, s) L(M): the state of the step-by-step loop
        const int need = sf_nw(M), ln = sf_lw(M);
        if (need > cur) {                                          // more limbs in use: extend the sign
            for (int c = 0; c < 8; c++) { uint32_t *X = N + (size_t)c * NW; const uint32_t fill = (X[cur - 1] >> 31) ? 0xffffffffu : 0u; for (int i = cur; i < need; i++) X[i] = fill; }
            cur = need;
        }
        if (ln > lcur) lcur = ln;
        int q = 1;                                                 // L(M) / L(M - 1): the prime of a prime power, else 1
        if (M > 1) { int r = 0; for (int d = 2; d * d <= M; d++) if (M % d == 0) { r = d; break; }
                     if (!r) q = M; else { int t = M; while (t % r == 0) t /= r; if (t == 1) q = r; } }
        if (q > 1) {
            u64 c = 0; for (int i = 0; i < lcur; i++) { c += (u64)L[i] * (u64)q; L[i] = (uint32_t)c; c >>= 32; }
            if (c) sf_die("denominator overflow", M);
            for (int k = 0; k < 8; k++) { uint32_t *X = N + (size_t)k * NW; u64 cc = 0; for (int i = 0; i < cur; i++) { cc += (u64)X[i] * (u64)q; X[i] = (uint32_t)cc; cc >>= 32; } }
        }
        { uint32_t *A = N + (size_t)(2 * (M & 3)) * NW, *B = A + NW; i64 ca = 0, cb = 0;      // class of j = M: T <- beta^4 T + 1/M
          for (int i = 0; i < cur; i++) {
              const i64 a = A[i], b = B[i];
              ca += -7 * a + 24 * b; cb += -24 * a - 7 * b;
              A[i] = (uint32_t)ca; B[i] = (uint32_t)cb; ca >>= 32; cb >>= 32;
          }
          u64 rem = 0, c = 0;
          for (int i = lcur - 1; i >= 0; i--) { const u64 x = (rem << 32) | L[i]; Q[i] = (uint32_t)(x / (u64)M); rem = x % (u64)M; }
          for (int i = 0; i < cur; i++) { c += (u64)A[i] + (i < lcur ? Q[i] : 0); A[i] = (uint32_t)c; c >>= 32; } }
        if (M >= 2 && M <= MT) {                                   // W(M, s) = beta^(M - last j) T(M, s)
            for (int s = 0; s < 4; s++) {
                uint32_t *A = wk + (size_t)(2 * s) * NW, *B = A + NW;
                memcpy(A, N + (size_t)(2 * s) * NW, (size_t)cur * 4); memcpy(B, N + (size_t)(2 * s + 1) * NW, (size_t)cur * 4);
                for (int d = (M - s) & 3; d > 0; d--) {
                    i64 ca = 0, cb = 0;
                    for (int i = 0; i < cur; i++) { const i64 a = A[i], b = B[i]; ca += -2 * a - b; cb += a - 2 * b; A[i] = (uint32_t)ca; B[i] = (uint32_t)cb; ca >>= 32; cb >>= 32; }
                }
            }
            sf_emit(&SF[M], M, wk, NW, cur, mag, L, lcur, pool, &used, cap);
        }
        if (nextck && (u64)M == nextck) {
            sf_emit(&SFCK[SFNC++], M, N, NW, cur, mag, L, lcur, pool, &used, cap);
            nextck += (nextck >> SFSH) ? (nextck >> SFSH) : 1;
        }
    }
    SFM = MT; free(N); free(wk); free(mag); free(L); free(Q);
}
// The sums of one batch of primes from one table entry: (numerator / L) mod p into Tx[s], Ty[s].
static void sf_batch(const sfent *e, const u64 *P, const double *restrict Md, const double *restrict IM,
                     const double *restrict SG, double Tx[4][NL], double Ty[4][NL]){
    double R48[NL], Dv[NL], h[8][NL];
    for (int v = 0; v < NL; v++) R48[v] = red(281474976710656.0, Md[v], IM[v]);       // 2^48 mod p
    if (e->nf) {                                                   // 1/L mod p: a product of closed forms (1 + p t) / f
        for (int b = 0; b < e->nf; b++) {
            const double fd = (double)e->f[b], rf = 1.0 / fd; const int *row = TT[e->f[b]]; int bi[NL]; double iv[NL];
            for (int v = 0; v < NL; v++) {
                double r = FMA(-__builtin_floor(Md[v] * rf), fd, Md[v]);
                r = r < 0 ? r + fd : r; r = r >= fd ? r - fd : r; bi[v] = (int)r;
            }
            for (int v = 0; v < NL; v++) iv[v] = RINT(FMA(Md[v], (double)row[bi[v]], 1.0) * rf);
            if (b == 0) for (int v = 0; v < NL; v++) Dv[v] = iv[v];
            else for (int v = 0; v < NL; v++) Dv[v] = mm(Dv[v], iv[v], Md[v], IM[v]);
        }
    } else {                                                       // L mod p by Horner, then 1/L = L^(p-2)
        double run[NL], u[NL];
        for (int v = 0; v < NL; v++) run[v] = e->dl[0];
        for (int t = 1; t < e->KD; t++) { const double x = e->dl[t]; for (int v = 0; v < NL; v++) run[v] = mm(run[v], R48[v], Md[v], IM[v]) + x; }
        for (int v = 0; v < NL; v++) run[v] = red(run[v], Md[v], IM[v]);
        u64 xmax = 0; for (int v = 0; v < NL; v++) if (P[v] - 2 > xmax) xmax = P[v] - 2;
        for (int v = 0; v < NL; v++) u[v] = 1.0;
        for (int t = 63 - __builtin_clzll(xmax); t >= 0; t--) {
            for (int v = 0; v < NL; v++) {
                const double x = mm(u[v], u[v], Md[v], IM[v]), y = mm(x, run[v], Md[v], IM[v]);
                const int bit = (int)(((P[v] - 2) >> t) & 1);
                u[v] = bit ? y : x;
            }
        }
        for (int v = 0; v < NL; v++) Dv[v] = u[v];
    }
    const int K = e->K; const double *lim = e->lim;
    for (int c = 0; c < 8; c++) { const double x = lim[c]; for (int v = 0; v < NL; v++) h[c][v] = x; }
    for (int t = 1; t < K; t++) {                                  // numerators mod p: Horner over the 48-bit pieces
        for (int c = 0; c < 8; c++) {
            const double x = lim[t * 8 + c]; double *restrict hc = h[c];
            for (int v = 0; v < NL; v++) hc[v] = mm(hc[v], R48[v], Md[v], IM[v]) + x;
        }
    }
    for (int s = 0; s < 4; s++) {
        const double sx = e->sgn[2 * s], sy = e->sgn[2 * s + 1];
        for (int v = 0; v < NL; v++) {
            Tx[s][v] = sx * mm(h[2 * s][v], Dv[v], Md[v], IM[v]);
            Ty[s][v] = sy * SG[v] * mm(h[2 * s + 1][v], Dv[v], Md[v], IM[v]);
        }
    }
}
// ---- check points from a file ---------------------------------------------------------------------------------
// The shared fractions do not depend on the position n, so check points can be computed once and kept: sfgen.c
// writes them to a file in exactly the layout of the table above. If GPP_SFDEEP names such a file, or
// sf_deep.bin lies in the working folder, the program builds its own check points only below the file's first
// one and takes the rest from the file, in place (the file is mapped, not read). That gives check points for
// more cofactors than the built-in table reaches (65,536), and it saves the second or so that building the
// table costs at every start. GPP_SFDEEP=0 switches this off. A file that is named but cannot be used stops
// the program. Every check point this run can start from is tested against the checksum sfgen stored with it.
// With or without the file the sums are the same bit for bit; only the number of steps differs.
static int gsfdeep;                                                // check points taken from the file
static const u64 *gsfw, *gsfdir; static u64 gsfnck, gsfdoff; static const char *gsfpath;
static void sf_deep_die(const char *what, const char *path){ fprintf(stderr, "check points from a file: %s (%s)\n", what, path); exit(1); }
static u64 sf_deep_open(void){                                     // maps the file if there is one: its first check point, else 0
    const char *path = getenv("GPP_SFDEEP"); const int given = path != 0;
    if (given && (!*path || !strcmp(path, "0"))) return 0;
    if (!given) path = "sf_deep.bin";
    const int fd = open(path, O_RDONLY);
    if (fd < 0) { if (given) sf_deep_die("cannot open the file", path); return 0; }
    struct stat sb;
    if (fstat(fd, &sb) || sb.st_size < 64 || (sb.st_size & 7)) sf_deep_die("not a file of check points", path);
    const size_t size = (size_t)sb.st_size;
    const u64 *w = mmap(0, size, PROT_READ, MAP_PRIVATE, fd, 0); close(fd);
    if (w == MAP_FAILED || memcmp(w, "GPPSFDK1", 8)) sf_deep_die("not a file of check points", path);
    const u64 nck = w[1], doff = w[2];
    if (!nck || (doff & 7) || doff < 64 || doff > size || nck > (size - doff) / 112) sf_deep_die("damaged directory", path);
    const u64 *dir = w + doff / 8;
    for (u64 i = 1; i < nck; i++) if (dir[14 * i] <= dir[14 * (i - 1)]) sf_deep_die("check points out of order", path);
    gsfw = w; gsfdir = dir; gsfnck = nck; gsfdoff = doff; gsfpath = path;
    return dir[0];
}
static void sf_deep(const u64 need, const u64 mlow, const u64 tailhi){   // after sf_build; this run has primes with mlow .. need
                                                                   // cofactors, and tails of up to tailhi cofactors below sqrt(n)
    if (!gsfw || !SFM) return;
    const u64 last = SFNC ? (u64)SFCK[SFNC - 1].M : (u64)SFM; u64 cnt = 0;
    for (u64 i = 0; i < gsfnck; i++) if (gsfdir[14 * i] > last && gsfdir[14 * i] <= need) cnt++;
    if (!cnt) return;
    SFCK = realloc(SFCK, ((size_t)SFNC + cnt + 1) * sizeof *SFCK);
    for (u64 i = 0; i < gsfnck; i++) {
        const u64 *d = gsfdir + 14 * i; const u64 M = d[0], K = d[1], KD = d[2], ol = d[3], od = d[4];
        if (M <= last || M > need) continue;
        if (!K || !KD || K > ((u64)1 << 26) || (ol & 7) || ol < 64 || od != ol + 64 * K || od + 8 * KD > gsfdoff || M > ((u64)1 << 30))
            sf_deep_die("damaged entry", gsfpath);
        const double *lim = (const double *)(const void *)(gsfw + ol / 8), *dl = (const double *)(const void *)(gsfw + od / 8);
        if (i + 1 == gsfnck || gsfdir[14 * (i + 1)] > mlow || M <= tailhi) {   // this run can start from this check point: test it
            u64 h = 0xcbf29ce484222325ull, x;
            h = (h ^ M) * 0x100000001b3ull; h = (h ^ K) * 0x100000001b3ull; h = (h ^ KD) * 0x100000001b3ull;
            for (int c = 0; c < 8; c++) h = (h ^ d[6 + c]) * 0x100000001b3ull;
            for (u64 t = 0; t < 8 * K; t++) { memcpy(&x, &lim[t], 8); h = (h ^ x) * 0x100000001b3ull; }
            for (u64 t = 0; t < KD; t++) { memcpy(&x, &dl[t], 8); h = (h ^ x) * 0x100000001b3ull; }
            if (h != d[5]) sf_deep_die("checksum of a check point is wrong", gsfpath);
        }
        sfent *e = &SFCK[SFNC++]; memset(e, 0, sizeof *e);
        e->K = (int)K; e->KD = (int)KD; e->M = (int)M; e->nf = 0; memcpy(e->sgn, d + 6, 64); e->lim = lim; e->dl = dl;
        gsfdeep++;
    }
}
// ---- the last cofactors of a prime below sqrt(n), from the shared fractions ----------------------------------
// The closed form in prime_closed leaves the last R = M mod p cofactors of p. Their residues modulo p are
// 1 .. R, so their sum is the shared fraction for R cofactors reduced modulo p: the same fixed numbers that
// serve the primes above sqrt(n). It is taken from the last check point at or below R (the eight numerators
// and L reduced modulo p by Horner's rule, in whole-number arithmetic), and the cofactors from there to R are
// added one at a time, their inverses found a block at a time. All of it is exact, so the sums are the same
// bits as with the table of inverses; what is saved is that table (R entries, read out of order) and R steps.
// Without a check point near R (no file of deep ones) the old way is taken, and also when the other side of
// the last block is much shorter (the old way then sums those p - 1 - R cofactors). GPP_NOTAIL: always the old way.
#define TAILMIN 8192                                               // fewer cofactors than this: the old way
#define TAILRATIO 8                                                // the old way if the other side is this many times shorter
#define TAILBLK 2048                                               // inverses in blocks of this many
static int gnotail;
static int sf_tail(const mc *c, const u64 p, const int s, const u64 M, const u64 R, gz Tw[4], u64 *steps){
    if (gnotail || gnosf || R < TAILMIN || !SFNC || R < (u64)SFCK[0].M || (p - 1 - R) * TAILRATIO < R) return 0;
    int a = 0, b = SFNC - 1;
    while (a < b) { const int mid = (a + b + 1) >> 1; if ((u64)SFCK[mid].M <= R) a = mid; else b = mid - 1; }
    const sfent *e = &SFCK[a]; const u64 cM = (u64)e->M;
    if (!e->KD || R - cM > (R >> 3) + 64) return 0;                // no check point near enough
    const u64 m = c->m, C = mmul(c, ((u64)1 << 48) % m, c->r2);    // mmul(x, C) = x 2^48
    const int K = e->K, KD = e->KD; const double *restrict lim = e->lim, *restrict dl = e->dl;
    u64 h[8] = { 0, 0, 0, 0, 0, 0, 0, 0 }, hl = 0;                 // Horner over the 48-bit pieces, top piece first
    for (int t = 0; t + 1 < K; t++) for (int k = 0; k < 8; k++) h[k] = mmul(c, h[k] + (u64)lim[8 * t + k], C);
    for (int t = 0; t + 1 < KD; t++) hl = mmul(c, hl + (u64)dl[t], C);
    const u64 l = (hl + (u64)dl[KD - 1]) % m;
    if (!l) { fprintf(stderr, "shared fractions: L is divisible by p = %llu\n", (unsigned long long)p); exit(3); }
    const u64 li = mmul(c, invq(l, m), c->r2);                     // 1/L, Montgomery form
    gz T[4];                                                       // the state of the step-by-step loop after cofactor cM
    for (int k = 0; k < 4; k++) {
        const u64 x = mmul(c, mmul(c, (h[2 * k] + (u64)lim[8 * (K - 1) + 2 * k]) % m, c->r2), li);
        const u64 y = mmul(c, mmul(c, (h[2 * k + 1] + (u64)lim[8 * (K - 1) + 2 * k + 1]) % m, c->r2), li);
        const double sx = e->sgn[2 * k], sy = e->sgn[2 * k + 1] * (double)s;      // conj(beta) for p = 3 mod 4
        T[k].x = sx < 0 && x ? m - x : x; T[k].y = sy < 0 && y ? m - y : y;
    }
    u64 pre[TAILBLK], inv[TAILBLK];
    for (u64 t0 = cM + 1; t0 <= R; t0 += TAILBLK) {                // the cofactors cM + 1 .. R
        const u64 t1 = t0 + TAILBLK - 1 < R ? t0 + TAILBLK - 1 : R; const int len = (int)(t1 - t0 + 1);
        u64 tm = mmul(c, t0, c->r2), run = c->r1;                  // t and the running product, Montgomery form
        for (int i = 0; i < len; i++) { run = mmul(c, run, tm); pre[i] = run; inv[i] = tm; tm = addm(tm, c->r1, m); }
        u64 u = mmul(c, invq(mmul(c, run, 1), m), c->r2);          // 1 / (t0 ... t1)
        for (int i = len - 1; i >= 0; i--) { const u64 ti = inv[i]; inv[i] = mmul(c, u, i ? pre[i - 1] : c->r1); u = mmul(c, u, ti); }
        for (int i = 0; i < len; i++) {                            // T <- T (beta^p)^4 + 1/t in the class of t
            gz *X = &T[(t0 + (u64)i) & 3]; *X = gmb4(c, *X, s); X->x = addm(X->x, inv[i], m);
        }
    }
    for (unsigned k = 0; k < 4; k++) {                             // times (beta^p)^(R - last cofactor of the class), and the
        gz t = T[k];                                               // class of k = p j for the cofactor j = M - R + t
        for (unsigned d = ((unsigned)(R & 3) - k) & 3; d > 0; d--) t = gmb(c, t, s);
        Tw[((unsigned)(p & 3) * ((k + (unsigned)((M - R) & 3)) & 3)) & 3] = t;
    }
    *steps += R - cM;
    return 1;
}
// ---- check as you go -----------------------------------------------------------------------------------------
// One prime in about GPP_CHECK (default 1024; 0: none) is computed a second time by the whole-number routines
// that the build without floating point uses: its own power, its own table of inverses, one step per cofactor,
// no shared fractions, no floating point. The two must agree: the residues exactly, and the 128-bit fractions
// within the error that gfar.py allows for one fraction (ERR_UNITS there). A disagreement stops the program
// with exit code 4. Besides the sample, the first batch in which a thread uses an entry of the table of shared
// fractions has one of its primes checked, so every entry that a run uses is tested at least once.
// An error in the fast arithmetic affects every prime of its kind, so a sample of this size finds it. It does
// not find a single wrong prime (a fault of the machine): the second run at another position is for that.
#define CHECK_UNITS 2341                                           // gfar.py's ERR_UNITS, and 1 for the rounding down on the exact side
static unsigned gcheck = 1024 / NL;                                // one batch in this many has one of its primes checked
static u64 gn;
static __thread u64 *gtab; static __thread u64 gbatches;
static __thread unsigned char *gseen;                              // the table entries that this thread has tested once
static void check_prime(const u64 p, const u64 n, const double wx[4], const double wy[4], const u64 mi, const double im){
    const u64 M = n / p; mc c; mc_init(&c, p);
    const int s = (p & 3) == 1 ? 1 : -1;
    const gz E = gpowb(&c, n - p * M, 1); gz S[4]; u64 st = 0;
    u64 *tab = gtab; tab[1] = c.r1;
    for (u64 x = 2; x <= M; x++) tab[x] = mmul(&c, mmul(&c, p - p / x, c.r2), tab[p % x]);
    window(&c, p, s, 1, M, tab, 0, S, &st);
    for (unsigned k = 0; k < 4; k++) {                             // k: the class of the cofactor j; r: the class of p j
        const gz Sr = S[((unsigned)(p & 3) * k) & 3];
        if (!(Sr.x | Sr.y) && wx[k] == 0.0 && wy[k] == 0.0) continue;    // no cofactor of this class, on either side
        const gz X = gmul(&c, E, Sr);                              // Montgomery form: X 2^64 mod p, what the fast path holds
        for (int part = 0; part < 2; part++) {
            const double w = part ? wy[k] : wx[k]; const u64 xe = part ? X.y : X.x;
            const i64 wi = (i64)w, wr = wi % (i64)p; const u64 wn = (u64)(wr < 0 ? wr + (i64)p : wr);
            const u64 tq = (u64)wi * mi; const i64 vv = (i64)RINT(w * im * 4611686018427387904.0);
            const u128 cf = ((u128)(i128)vv << 2) - ((u128)tq << 64), ce = frac128(mmul(&c, xe, 1), p);
            i128 d = (i128)(cf - ce); if (d < 0) d = -d;
            if (wn != xe || d > CHECK_UNITS) {
                fprintf(stderr, "check as you go: the fast and the exact arithmetic disagree at p = %llu (n = %llu, class %u, part %d): "
                        "residues %llu and %llu, fractions %lld units apart\n", (unsigned long long)p, (unsigned long long)n, k, part,
                        (unsigned long long)wn, (unsigned long long)xe, (long long)(d > (i128)1 << 62 ? (i128)1 << 62 : d));
                exit(4);
            }
        }
    }
}
// The tails that primes below sqrt(n) take from the table (sf_tail) are checked in the same spirit: the first
// time a thread starts from a check point, and after that for one tail in TAILCHECK, the last R cofactors are
// summed the old way as well, with a table of inverses and one step per cofactor. Both ways are exact, so the
// residues must be equal.
#define TAILCHECK 256
static __thread u64 gtails, gtailchk;
static void tail_check(const mc *c, const u64 p, const int s, const u64 M, const u64 R, u64 *tab, gz Tw[4]){
    if (!gcheck) return;
    int a = 0, b = SFNC - 1;                                       // the check point that sf_tail started from
    while (a < b) { const int mid = (a + b + 1) >> 1; if ((u64)SFCK[mid].M <= R) a = mid; else b = mid - 1; }
    unsigned char *seen = &gseen[SFM + 1 + SFNC + a];
    if (*seen && gtails++ % TAILCHECK) return;
    *seen = 1;
    gz Tv[4]; u64 st = 0;
    tab[1] = c->r1;
    for (u64 x = 2; x <= R; x++) tab[x] = mmul(c, mmul(c, p - p / x, c->r2), tab[p % x]);
    window(c, p, s, M - R + 1, M, tab, 1, Tv, &st);
    for (int r = 0; r < 4; r++) if (Tv[r].x != Tw[r].x || Tv[r].y != Tw[r].y) {
        fprintf(stderr, "check as you go: the table and the step-by-step sum disagree for the last %llu cofactors of p = %llu (n = %llu, class %d)\n",
                (unsigned long long)R, (unsigned long long)p, (unsigned long long)gn, r);
        exit(4);
    }
    gtailchk++;
}
#ifdef GPP_FAULTS
// For tests only (a program built with -DGPP_FAULTS, never the one that computes): GPP_FAULT=k makes the fast
// arithmetic wrong on purpose, to see that the check stops the run.
//   1: one entry of the table for few cofactors has a wrong sign (GPP_FAULT_M: which entry, default 100)
//   2: one check point has a wrong sign (GPP_FAULT_M: the last check point at or below this, default 100000)
//   3: the sums of one prime in about a thousand are off by one (the primes with p mod 1009 = 1)
//   4: the same for a single prime of the run (the first prime with p mod 1009 = 1 that a thread meets)
//   5: every tail that a small prime takes from the table is off by one
//   6: every sum of the faster loops for prime powers is off by one
static int gfault; static u64 gfaultm; static __thread int gfaulted;
#endif
static int gnopad;                                                 // 1: left-over primes by the exact routine, as before
static void fp_batch(const u64 *P, u64 n, acc *A, fpws *W, const int cnt){   // lanes cnt .. NL-1 are copies: not counted
    double Md[NL], IM[NL], SG[NL], Ax[NL], Ay[NL], RD[NL], Mdd[NL], Ed[NL]; u64 MI[NL], E[NL], M[NL];
    const double nd = (double)n;
    for (int v = 0; v < NL; v++) {
        const u64 p = P[v]; Md[v] = (double)p; SG[v] = (p & 3) == 1 ? 1.0 : -1.0;
        u64 inv = (3 * p) ^ 2; for (int i = 0; i < 4; i++) inv *= 2 - p * inv;
        MI[v] = inv;                                                  // 1/p mod 2^64
    }
    for (int v = 0; v < NL; v++) {
        IM[v] = 1.0 / Md[v];
        double mq = __builtin_floor(nd * IM[v]), e = FMA(-mq, Md[v], nd);      // n = M p + e
        const double lo = e < 0 ? 1.0 : 0.0, hi = e >= Md[v] ? 1.0 : 0.0;
        mq += hi - lo; e += (lo - hi) * Md[v];
        Mdd[v] = mq; Ed[v] = e;
        RD[v] = red(18446744073709551616.0, Md[v], IM[v]);            // 2^64 mod p
    }
    u64 emax = 0, Mmax = 0, Mmin = ~(u64)0, msum = 0;
    for (int v = 0; v < NL; v++) {
        M[v] = (u64)Mdd[v]; E[v] = (u64)Ed[v]; if (v < cnt) msum += M[v];
        if (E[v] > emax) emax = E[v];
        if (M[v] > Mmax) Mmax = M[v];
        if (M[v] < Mmin) Mmin = M[v];
    }
    // E = beta^(n mod p): the top five bits from the table of exact powers, then square (and multiply by beta)
    const int tb = emax ? 64 - __builtin_clzll(emax) : 0, sh = tb > 5 ? tb - 5 : 0;
    for (int v = 0; v < NL; v++) { const u64 j = E[v] >> sh; Ax[v] = red(BXd[j], Md[v], IM[v]); Ay[v] = red(BYd[j], Md[v], IM[v]); }
    if (!gwide) {
#if GPP_KPOW
        KPOWN(Ax, Ay, Md, IM, E, sh);
#else
        for (int t = sh - 1; t >= 0; t--) {
            for (int v = 0; v < NL; v++) {
                const double Pp = mm(Ax[v] + Ay[v], Ax[v] - Ay[v], Md[v], IM[v]), Q = mm(Ax[v] + Ax[v], Ay[v], Md[v], IM[v]);
                const int bit = (int)((E[v] >> t) & 1);
                Ax[v] = bit ? FMA(-2.0, Pp, -Q) : Pp; Ay[v] = bit ? FMA(-2.0, Q, Pp) : Q;
            }
        }
#endif
    } else {                                                          // moduli of 2^44 and more: reduce again after the step by beta
        for (int t = sh - 1; t >= 0; t--) {
            for (int v = 0; v < NL; v++) {
                const double Pp = mm(Ax[v] + Ay[v], Ax[v] - Ay[v], Md[v], IM[v]), Q = mm(Ax[v] + Ax[v], Ay[v], Md[v], IM[v]);
                const int bit = (int)((E[v] >> t) & 1);
                const double bx = red(FMA(-2.0, Pp, -Q), Md[v], IM[v]), by = red(FMA(-2.0, Q, Pp), Md[v], IM[v]);
                Ax[v] = bit ? bx : Pp; Ay[v] = bit ? by : Q;
            }
        }
    }
    // Horner sums over the cofactors j = 1 .. M, kept per class s = j mod 4:  T_s <- T_s * (beta^p)^4 + 1/j
    double Tx[4][NL], Ty[4][NL]; int direct = 0;                      // 1: sums from the shared fractions, 2: M = 1
    const sfent *ck = 0; u64 jstart = 1;
    if (!gnosf && Mmin == Mmax) { if (Mmax == 1) direct = 2; else if (Mmax <= (u64)SFM && Mmax >= (u64)gsflo) direct = 1; }
    if (!direct && SFNC && Mmin >= (u64)SFCK[0].M) {                  // the last check point that no prime of the batch has passed
        int a = 0, b = SFNC - 1;
        while (a < b) { const int c = (a + b + 1) >> 1; if ((u64)SFCK[c].M <= Mmin) a = c; else b = c - 1; }
        ck = &SFCK[a]; jstart = (u64)ck->M + 1; msum -= (u64)cnt * (u64)ck->M;
    }
    if (direct == 1) sf_batch(&SF[Mmax], P, Md, IM, SG, Tx, Ty);
    else if (direct == 2) { }
    else if ((ck ? sf_batch(ck, P, Md, IM, SG, Tx, Ty) : (void)(memset(Tx, 0, sizeof Tx), memset(Ty, 0, sizeof Ty))), !ck && Mmax <= MS) {
        for (u64 j = 1; j <= Mmax; j++) {
            const double jd = (double)j, rj = 1.0 / jd; const int *row = TT[j]; double inv[NL]; int bi[NL];
            for (int v = 0; v < NL; v++) {                            // b = p mod j
                double b = FMA(-__builtin_floor(Md[v] * rj), jd, Md[v]);
                b = b < 0 ? b + jd : b; b = b >= jd ? b - jd : b; bi[v] = (int)b;
            }
            for (int v = 0; v < NL; v++) inv[v] = RINT(FMA(Md[v], (double)row[bi[v]], 1.0) * rj);   // (1 + p t) / j
            horner(Tx[j & 3], Ty[j & 3], inv, SG, Md, IM, Mdd, jd);
        }
    } else {
        for (u64 j0 = jstart; j0 <= Mmax; j0 += CH) {
            const u64 j1 = j0 + CH - 1 < Mmax ? j0 + CH - 1 : Mmax; const int len = (int)(j1 - j0 + 1);
            double run[NL], u[NL];
            for (int v = 0; v < NL; v++) run[v] = 1.0;
            for (int i = 0; i < len; i++) {                           // running products j0 (j0+1) ... (j0+i)
                const double jd = (double)(j0 + (u64)i); double *restrict pr = W->pre[i];
                for (int v = 0; v < NL; v++) run[v] = mm(run[v], jd, Md[v], IM[v]);
                for (int v = 0; v < NL; v++) pr[v] = run[v];
            }
            u64 xmax = 0; for (int v = 0; v < NL; v++) if (P[v] - 2 > xmax) xmax = P[v] - 2;
            for (int v = 0; v < NL; v++) u[v] = 1.0;                  // u = 1/run = run^(p-2)
            for (int t = 63 - __builtin_clzll(xmax); t >= 0; t--) {
                for (int v = 0; v < NL; v++) {
                    const double x = mm(u[v], u[v], Md[v], IM[v]), y = mm(x, run[v], Md[v], IM[v]);
                    const int bit = (int)(((P[v] - 2) >> t) & 1);
                    u[v] = bit ? y : x;
                }
            }
            for (int i = len - 1; i >= 0; i--) {                      // 1/j = u * (product before j), then drop j from u
                const double jd = (double)(j0 + (u64)i); double *restrict pr = W->pre[i]; double prev[NL];
                if (i) memcpy(prev, W->pre[i - 1], sizeof prev); else for (int v = 0; v < NL; v++) prev[v] = 1.0;
                for (int v = 0; v < NL; v++) { pr[v] = mm(u[v], prev[v], Md[v], IM[v]); u[v] = mm(u[v], jd, Md[v], IM[v]); }
            }
            for (int i = 0; i < len; i++) { const u64 j = j0 + (u64)i; horner(Tx[j & 3], Ty[j & 3], W->pre[i], SG, Md, IM, Mdd, (double)j); }
        }
    }
#ifdef GPP_FAULTS
    if (gfault == 3 || (gfault == 4 && !gfaulted))
        for (int v = 0; v < cnt; v++) if (P[v] % 1009 == 1 && (gfault == 3 || !gfaulted)) { Tx[1][v] += 1.0; gfaulted = 1; }
#endif
    // S_s = (beta^p)^(M - last j of the class) * T_s, then X = E * S and the fraction X/p to 128 bits
    for (int s = 0; s < 4; s++) {
        if ((u64)(s ? s : 4) > Mmax) continue;                        // no cofactor j of this class in the batch
        if (direct == 2) {                                            // one cofactor, j = 1: S = 1, so X = E
            for (int v = 0; v < NL; v++) { Tx[s][v] = mm(Ax[v], RD[v], Md[v], IM[v]); Ty[s][v] = mm(Ay[v], RD[v], Md[v], IM[v]); }
        } else if (direct) {                                          // S is already complete
            for (int v = 0; v < NL; v++) {
                const double x = Tx[s][v], y = Ty[s][v];
                const double xx = mm(Ax[v], x, Md[v], IM[v]) - mm(Ay[v], y, Md[v], IM[v]);
                const double xy = mm(Ax[v], y, Md[v], IM[v]) + mm(Ay[v], x, Md[v], IM[v]);
                Tx[s][v] = mm(xx, RD[v], Md[v], IM[v]); Ty[s][v] = mm(xy, RD[v], Md[v], IM[v]);
            }
        } else
        for (int v = 0; v < NL; v++) {
            double x = Tx[s][v], y = Ty[s][v]; const int d = ((int)(M[v] & 3) - s) & 3;
            for (int k = 1; k <= 3; k++) {
                const double nx = red(-2.0 * x - SG[v] * y, Md[v], IM[v]), ny = red(SG[v] * x - 2.0 * y, Md[v], IM[v]);
                const int act = k <= d; x = act ? nx : x; y = act ? ny : y;
            }
            const double xx = mm(Ax[v], x, Md[v], IM[v]) - mm(Ay[v], y, Md[v], IM[v]);
            const double xy = mm(Ax[v], y, Md[v], IM[v]) + mm(Ay[v], x, Md[v], IM[v]);
            Tx[s][v] = mm(xx, RD[v], Md[v], IM[v]); Ty[s][v] = mm(xy, RD[v], Md[v], IM[v]);   // w = x 2^64 mod p
        }
        // x/p = w/(2^64 p) - (w/p mod 2^64)/2^64, summed over the batch before it goes into the 128-bit sums: the
        // lanes with p = 1 mod 4 feed class s, the others class (4 - s) mod 4. All of it is whole-number arithmetic
        // modulo 2^128, so the order of the additions does not change the result.
        for (int c = 0; c < 2; c++) {
            const double *restrict wv = c ? Ty[s] : Tx[s];
            u64 tq[NL]; i64 lo[NL], hi[NL];
            for (int v = 0; v < NL; v++) {
                const i64 wi = (i64)wv[v]; tq[v] = (u64)wi * MI[v];
                const i64 vv = (i64)RINT(wv[v] * IM[v] * 4611686018427387904.0);
                lo[v] = vv & 0xffffffffLL; hi[v] = vv >> 32;
            }
            u64 tp = 0, tm = 0; i64 lp = 0, lm = 0, hp = 0, hm = 0;
            for (int v = 0; v < NL; v++) {
                const u64 live = v < cnt ? ~(u64)0 : 0, mp = SG[v] > 0 ? live : 0, mn = live & ~mp;
                tp += tq[v] & mp; tm += tq[v] & mn;
                lp += lo[v] & (i64)mp; lm += lo[v] & (i64)mn; hp += hi[v] & (i64)mp; hm += hi[v] & (i64)mn;
            }
            A->g[s][c] += ((u128)(((i128)hp << 32) + (i128)lp) << 2) - ((u128)tp << 64);
            A->g[(4 - s) & 3][c] += ((u128)(((i128)hm << 32) + (i128)lm) << 2) - ((u128)tm << 64);
        }
    }
    if (gcheck) {                                                  // check as you go: one prime of this batch again, the exact way
        const int tix = direct == 1 ? (int)Mmax : ck ? SFM + 1 + (int)(ck - SFCK) : -1;     // the table entry that the batch used
        const int first = tix >= 0 && !gseen[tix], due = !gbatches || (gbatches + n) % gcheck == 0;    // which batches: differs with n,
        gbatches++;                                                // so that runs at two positions sample different primes
        if (first || due) {
            if (first) gseen[tix] = 1;
            const int v = (int)(((gbatches + P[0] + n) * 0x9E3779B97F4A7C15ull >> 40) % (u64)cnt);
            double wx[4], wy[4];
            for (int s = 0; s < 4; s++) { const int have = (u64)(s ? s : 4) <= Mmax; wx[s] = have ? Tx[s][v] : 0.0; wy[s] = have ? Ty[s][v] : 0.0; }
            check_prime(P[v], n, wx, wy, MI[v], IM[v]);
            A->nchk++;
        }
    }
    A->nprime += (u64)cnt; if (direct || ck) A->nsf += (u64)cnt; if (!direct) A->steps += msum;
}
static void init_fp(void){
    i64 x = 1, y = 0; BXd[0] = 1; BYd[0] = 0;
    for (int j = 1; j <= 44; j++) { const i64 nx = -2 * x - y, ny = x - 2 * y; x = nx; y = ny; BXd[j] = (double)x; BYd[j] = (double)y; }
    for (int j = 1; j <= MS; j++) for (int b = 0; b < j; b++) {
        int t = 0; while (t < j && (1 + b * t) % j) t++;              // 1 + b t = 0 mod j   (no solution: gcd(b, j) > 1, never used)
        TT[j][b] = t < j ? t : 0;
    }
}

// ---- segmented sieve and threads ------------------------------------------------------------------------------
// Primes up to sqrt(n) (the heavy ones) are handed out a few at a time. Above that a thread takes a chunk of
// CHUNKSEG segments (one bit per odd number, 2 MB in all) and sieves it in three passes:
//   1. the primes 3 .. 61 by ready-made 64-bit patterns (no bit is touched one at a time);
//   2. the primes up to the segment length, segment by segment (32 KB at a time, so the bits stay in the cache);
//   3. the larger primes, which land at most once in a segment, in one sweep over the whole chunk.
#define SEGB 18                                                    // log2 of the odd numbers per segment
#define SEGN ((u64)1 << SEGB)
#define CHUNKSEG 64
#define NSMALL 17                                                  // the primes 3 .. 61: bprime[0 .. 16]
#define NG 7
static const int GP[NG][5] = { {3, 5, 7, 11, 13}, {17, 19, 23, 0, 0}, {29, 31, 0, 0, 0}, {37, 41, 0, 0, 0},
                               {43, 47, 0, 0, 0}, {53, 59, 0, 0, 0}, {61, 0, 0, 0, 0} };
static u64 PG[NG], INCG[NG], *TG[NG];                              // period, 128 mod period, patterns
static u64 gn, glo, ghi, gsq; static uint32_t *bprime; static u64 nbprime;
static u64 next_seg, gchunk; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void init_patterns(void){                                   // TG[g][r]: bit t is 0 iff one of the group's primes divides r + 2t
    for (int g = 0; g < NG; g++) {
        u64 P = 1; for (int i = 0; i < 5 && GP[g][i]; i++) P *= (u64)GP[g][i];
        PG[g] = P; INCG[g] = 128 % P; TG[g] = malloc(P * sizeof(u64));
        for (u64 r = 0; r < P; r++) {
            u64 m = ~(u64)0;
            for (int t = 0; t < 64; t++) for (int i = 0; i < 5 && GP[g][i]; i++)
                if ((r + 2 * (u64)t) % (u64)GP[g][i] == 0) m &= ~((u64)1 << t);
            TG[g][r] = m;
        }
    }
}
// ---- the packed sieve (8 bits for every 30 numbers) -------------------------------------------------------------
// The chunks above sqrt(n) are sieved in a bit array that has no place at all for the multiples of 2, 3 and 5:
// byte c stands for the eight numbers 30c + {1, 7, 11, 13, 17, 19, 23, 29}, and bit X of the array is bit X & 7 of
// byte X >> 3 (so bit X & 63 of the 64-bit word X >> 6 on a little-endian machine, which this code requires; on any
// other machine, and with GPP_NOPACK set, the sieve above is used). Against one bit per odd number the array is
// 8/15 as long and every sieving prime strikes 8/15 as often. This is the classical wheel of 30 (Pritchard) in the
// form used by fast sieves such as Kim Walisch's primesieve; nothing in it is new.
// A sieving prime q = 30k + r strikes q * m for the m prime to 30. From one such m to the next (the gaps are
// 6, 4, 2, 4, 2, 4, 6, 2) the bit index grows by 8k * gap + C30[index of r][phase], where the phase is the index
// of m mod 30; the eight increments add up to 8q, that is to q bytes. So from phase 0 a whole turn of the wheel is
// eight strikes at fixed byte offsets with fixed masks, and then the same again q bytes further on: TURNS() below,
// one copy for each of the eight possible r, with the offsets k * (m - 1) + [r * m / 30] and the masks known to the
// compiler. Three tiers: the small primes go segment by segment (first-level cache) and the middle ones block by
// block, both with strike(); the large ones, with only a few strikes in a whole chunk, go through a plain loop.
// Small and middle primes are sorted by r, so that the jump to their copy of TURNS() is predictable.
// The primes come out in the same increasing order as from the sieve above, chunk for chunk, so the batches of
// the fast path and therefore the sums are the same bit for bit.
#if defined(__BYTE_ORDER__) && defined(__ORDER_LITTLE_ENDIAN__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
#define GPP_CANPACK 1
#else
#define GPP_CANPACK 0
#endif
static int gnopack = !GPP_CANPACK;                                 // GPP_NOPACK set: the sieve above for every chunk (for tests)
static uint32_t gwseg = 18, gwqs = 8192, gwblk = 24, gwqm = 262144; // log2 bits per segment; small primes below; log2 bits per block; middle below
#define NGW 7
static const int GPW[NGW][3] = { {7, 11, 13}, {17, 19, 0}, {23, 29, 0}, {31, 37, 0}, {41, 43, 0}, {47, 53, 0}, {59, 61, 0} };
static u64 PGW[NGW], *TGW[NGW];
static const unsigned char R30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static const unsigned char H30[8] = {3, 2, 1, 2, 1, 2, 3, 1};      // half the gap to the next number prime to 30
static signed char IDX30[30]; static unsigned char C30[8][8], NXT30[30][2], T64[64];
static uint32_t *wkr; static u64 wnS, wnM, wnT;                    // (q / 30) << 3 | index of q mod 30: small, middle, large primes
static void init_wheel(void){
    for (int i = 0; i < 30; i++) IDX30[i] = -1;
    for (int j = 0; j < 8; j++) IDX30[R30[j]] = (signed char)j;
    for (int m = 0; m < 30; m++) {                                 // from m to the next number prime to 30: how far, and its index
        int d = 0; while (IDX30[(m + d) % 30] < 0) d++;
        NXT30[m][0] = (unsigned char)d; NXT30[m][1] = (unsigned char)IDX30[(m + d) % 30];
    }
    for (int ri = 0; ri < 8; ri++) for (int j = 0; j < 8; j++) {
        const int r = R30[ri], u = r * R30[j] % 30, u2 = u + r * 2 * H30[j];
        C30[ri][j] = (unsigned char)(8 * (u2 / 30) + IDX30[u2 % 30] - IDX30[u]);
    }
    for (int t = 0; t < 64; t++) T64[t] = (unsigned char)(30 * (t >> 3) + R30[t & 7]);
    for (int g = 0; g < NGW; g++) {                                // TGW[g][c]: the bytes c .. c + 7 of the group's pattern
        u64 P = 1; for (int i = 0; i < 3 && GPW[g][i]; i++) P *= (u64)GPW[g][i];
        PGW[g] = P; TGW[g] = malloc(P * sizeof(u64));
        unsigned char *pat = malloc(P + 8);
        for (u64 c = 0; c < P + 8; c++) {
            unsigned char m = 0xff;
            for (int j = 0; j < 8; j++) for (int i = 0; i < 3 && GPW[g][i]; i++)
                if ((30 * (c % P) + R30[j]) % (u64)GPW[g][i] == 0) m &= (unsigned char)~(1 << j);
            pat[c] = m;
        }
        for (u64 r = 0; r < P; r++) { u64 w = 0; for (int t = 0; t < 8; t++) w |= (u64)pat[r + t] << (8 * t); TGW[g][r] = w; }
        free(pat);
    }
    wkr = malloc((nbprime + 1) * sizeof *wkr); u64 n = 0;
    for (int tier = 0; tier < 2; tier++) {
        for (int ri = 0; ri < 8; ri++) for (u64 i = NSMALL; i < nbprime; i++) {
            const uint32_t q = bprime[i];
            if ((tier ? q >= gwqs && q < gwqm : q < gwqs) && q % 30 == R30[ri]) wkr[n++] = q / 30 << 3 | (uint32_t)ri;
        }
        if (!tier) wnS = n;
    }
    wnM = n - wnS;
    for (u64 i = NSMALL; i < nbprime; i++) { const uint32_t q = bprime[i]; if (q >= gwqs && q >= gwqm) wkr[n++] = q / 30 << 3 | (uint32_t)IDX30[q % 30]; }
    wnT = n;
}
#define RR(i) ((i) == 0 ? 1 : (i) == 1 ? 7 : (i) == 2 ? 11 : (i) == 3 ? 13 : (i) == 4 ? 17 : (i) == 5 ? 19 : (i) == 6 ? 23 : 29)
#define IX(u) ((u) == 1 ? 0 : (u) == 7 ? 1 : (u) == 11 ? 2 : (u) == 13 ? 3 : (u) == 17 ? 4 : (u) == 19 ? 5 : (u) == 23 ? 6 : 7)
#define HIT(ri, t, kk) bp[(kk) + RR(ri) * RR(t) / 30] &= (unsigned char)~(1u << IX(RR(ri) * RR(t) % 30))
#define TURNS(ri) case ri: do { HIT(ri, 0, 0); HIT(ri, 1, k6); HIT(ri, 2, k10); HIT(ri, 3, k12); HIT(ri, 4, k16); HIT(ri, 5, k18); \
                                HIT(ri, 6, k22); HIT(ri, 7, k28); bp += q; } while (bp <= blast); break;
#define MARK8(sb, x) ((sb)[(x) >> 3] &= (unsigned char)~(1u << ((x) & 7)))
#define WFAR ((uint32_t)0x1fffffff << 3)                           // "no strike in this chunk"
// Strike the multiples of one prime in a region of cnt bits (cnt a multiple of 8). s = (bit index of the next
// strike, counted from the start of the region) << 3 | phase; the same for the next region is returned.
static inline __attribute__((always_inline)) uint32_t strike(unsigned char *restrict sb, const uint32_t cnt, const uint32_t s, const uint32_t kr){
    uint32_t x = s >> 3, j = s & 7;
    if (x >= cnt) return s - (cnt << 3);
    const uint32_t k = kr >> 3, ri = kr & 7, K2 = 16 * k, K4 = 2 * K2, K6 = 3 * K2; const unsigned char *c = C30[ri];
    const uint32_t d[8] = { K6 + c[0], K4 + c[1], K2 + c[2], K4 + c[3], K2 + c[4], K4 + c[5], K6 + c[6], K2 + c[7] };
    while (j) { MARK8(sb, x); x += d[j]; j = (j + 1) & 7; if (x >= cnt) return (x - cnt) << 3 | j; }   // up to the next turn of the wheel
    {
        const uint32_t q = 30 * k + R30[ri], nb = cnt >> 3;
        if (nb >= q && (x >> 3) <= nb - q) {                       // whole turns
            unsigned char *bp = sb + (x >> 3), *const blast = sb + (nb - q);
            const uint32_t k6 = 6 * k, k10 = 10 * k, k12 = 12 * k, k16 = 16 * k, k18 = 18 * k, k22 = 22 * k, k28 = 28 * k;
            switch (ri) { TURNS(0) TURNS(1) TURNS(2) TURNS(3) TURNS(4) TURNS(5) TURNS(6) TURNS(7) }
            x = (uint32_t)(bp - sb) << 3 | ri;
        }
    }
    while (x < cnt) { MARK8(sb, x); x += d[j]; j = (j + 1) & 7; }                                      // what is left of the region
    return (x - cnt) << 3 | j;
}
#ifndef SV_TICK
#define SV_TICK(i)                                                 // (sievebench.c times the passes here)
#endif
// Sieve the chunk [a, b), a > 61, b - a <= 2^25. Afterwards bit t of bits[w], w < the value returned, stands for the
// number *plo + 240 w + T64[t], and the bits left standing are exactly the primes in [a, b).
static u64 sieve_packed(const u64 a, const u64 b, u64 *bits, uint32_t *st, u64 *plo){
    const u64 B0 = a / 30, B1 = (b - 1) / 30, lo = 30 * B0;        // the bytes B0 .. B1; whole words are sieved
    const u64 nby = B1 - B0 + 1, nw = (nby + 7) / 8; const uint32_t nbits = (uint32_t)(nw * 64);
    unsigned char *const bytes = (unsigned char *)bits;
    {                                                              // pass 1: the primes 7 .. 61 by patterns
        u64 r[NGW]; for (int g = 0; g < NGW; g++) r[g] = B0 % PGW[g];
        for (u64 w = 0; w < nw; w++) {
            u64 m = ~(u64)0;
            for (int g = 0; g < NGW; g++) { m &= TGW[g][r[g]]; r[g] += 8; if (r[g] >= PGW[g]) r[g] -= PGW[g]; }
            bits[w] = m;
        }
    }
    SV_TICK(0);
    const u64 nSM = wnS + wnM;                                     // first strikes: q * m >= max(q^2, lo), m prime to 30
    for (u64 u = 0; u < nSM; u++) {
        const uint32_t kr = wkr[u]; const u64 q = 30 * (u64)(kr >> 3) + R30[kr & 7];
        if (q * q >= b) { st[u] = WFAR; continue; }
        u64 m = q; if (q * q < lo) m = (lo + q - 1) / q;
        const uint32_t mr = (uint32_t)(m % 30); m += NXT30[mr][0];
        const u64 v = q * m, vb = v / 30;
        st[u] = (uint32_t)(8 * (vb - B0) + (u64)IDX30[v - 30 * vb]) << 3 | NXT30[mr][1];
    }
    SV_TICK(1);
    { const uint32_t seg = (uint32_t)1 << gwseg;                   // pass 2: the small primes, segment by segment
      for (uint32_t off = 0; off < nbits; off += seg) {
        const uint32_t cnt = nbits - off < seg ? nbits - off : seg; unsigned char *sb = bytes + off / 8;
        for (u64 u = 0; u < wnS; u++) st[u] = strike(sb, cnt, st[u], wkr[u]);
      } }
    SV_TICK(2);
    if (wnM) { const uint32_t blk = (uint32_t)1 << gwblk;          // pass 3: the middle primes, block by block
      for (uint32_t off = 0; off < nbits; off += blk) {
        const uint32_t cnt = nbits - off < blk ? nbits - off : blk; unsigned char *sb = bytes + off / 8;
        for (u64 u = wnS; u < nSM; u++) st[u] = strike(sb, cnt, st[u], wkr[u]);
      } }
    SV_TICK(3);
    for (u64 u0 = nSM; u0 < wnT; u0 += 256) {                      // pass 4: the large primes, over the whole chunk,
        uint32_t xs[256]; int n = 0, stop = 0;                     // 256 at a time: first strikes, then the strikes
        for (; n < 256 && u0 + (u64)n < wnT; n++) {
            const uint32_t kr = wkr[u0 + (u64)n]; const u64 q = 30 * (u64)(kr >> 3) + R30[kr & 7];
            if (q * q >= b) { stop = 1; break; }
            u64 m = q; if (q * q < lo) m = (lo + q - 1) / q;
            const uint32_t mr = (uint32_t)(m % 30); m += NXT30[mr][0];
            const u64 v = q * m, vb = v / 30;
            xs[n] = (uint32_t)(8 * (vb - B0) + (u64)IDX30[v - 30 * vb]) << 3 | NXT30[mr][1];
        }
        for (int i = 0; i < n; i++) {
            const uint32_t kr = wkr[u0 + (u64)i], K2 = 16 * (kr >> 3); const unsigned char *c = C30[kr & 7];
            uint32_t x = xs[i] >> 3, j = xs[i] & 7;
            while (x < nbits) { MARK8(bytes, x); x += K2 * H30[j] + c[j]; j = (j + 1) & 7; }
        }
        if (stop) break;
    }
    SV_TICK(4);
    for (int j = 0; j < 8; j++) if (lo + R30[j] < a) bits[0] &= ~((u64)1 << j);        // numbers below a ...
    {                                                              // ... and from b on are not part of the chunk
        const u64 lastb = B1 - B0;
        for (int j = 0; j < 8; j++) if (30 * B1 + R30[j] >= b) bits[lastb >> 3] &= ~((u64)1 << (8 * (lastb & 7) + (u64)j));
        const u64 endbit = 8 * (lastb + 1);
        if (endbit & 63) bits[nw - 1] &= ((u64)1 << (endbit & 63)) - 1;
    }
    *plo = lo; return nw;
}
#ifndef GPP_NOFP
typedef struct { u64 buf[NL]; int nb; } pbuf;
static inline void feed(u64 p, pbuf *B, acc *A, u64 *tab, fpws *W){
    if (p < 67) { do_prime(p, gn, A, tab); return; }               // the fast path wants p above its small tables
    B->buf[B->nb++] = p;
    if (B->nb == NL) { fp_batch(B->buf, gn, A, W, NL); B->nb = 0; }
}
#endif
static void *work(void *v){
    acc *A = v; memset(A, 0, sizeof *A);
    u64 *tab = malloc((gsq + 16) * sizeof *tab); unsigned char *sv = malloc(1024);
    u64 *nxt = malloc((nbprime + 1) * sizeof *nxt), *bits = malloc(SEGN * CHUNKSEG / 8 + 64);
    uint32_t *wst = malloc((nbprime + 1) * sizeof *wst);
#ifndef GPP_NOFP
    fpws *W = aligned_alloc(64, (sizeof(fpws) + 63) / 64 * 64); pbuf B; B.nb = 0; gtab = tab;
    gseen = calloc((size_t)SFM + 2 * (size_t)SFNC + 2, 1);
#endif
    for (;;) {
        pthread_mutex_lock(&mu);
        const u64 a = next_seg; u64 b = a;
        if (a < ghi) {
            if (a < gsq) { b = a + 512; if (b > gsq) b = gsq; } else b = a + gchunk;
            if (b > ghi) b = ghi;
            next_seg = b;
        }
        pthread_mutex_unlock(&mu);
        if (a >= ghi) break;                                       // primes in [a, b)
        if (a <= 2 && 2 < b) do_prime(2, gn, A, tab);
        const u64 a1 = (a | 1) < 3 ? 3 : (a | 1);                  // first odd number >= max(a, 3)
        if (a1 >= b) continue;
        const u64 tot = (b - a1 + 1) / 2;                          // odd numbers a1, a1 + 2, ... < b
        if (a < gsq) {                                             // p^2 <= n: the exact routines
            memset(sv, 1, tot);
            for (u64 i = 0; i < nbprime; i++) {
                const u64 q = bprime[i]; if (q * q >= b) break;
                u64 st = q * q; if (st < a1) { st = (a1 + q - 1) / q * q; if (!(st & 1)) st += q; }
                for (u64 x = (st - a1) / 2; x < tot; x += q) sv[x] = 0;
            }
            for (u64 x = 0; x < tot; x++) if (sv[x]) do_prime(a1 + 2 * x, gn, A, tab);
            continue;
        }
        if (!gnopack && a1 > 61 && nbprime >= NSMALL) {            // the packed sieve
            u64 wlo; const u64 nw = sieve_packed(a, b, bits, wst, &wlo);
            for (u64 w = 0; w < nw; w++) {                         // the primes of the chunk, in increasing order
                u64 m = bits[w]; const u64 wb = wlo + 240 * w;
                while (m) {
                    const u64 p = wb + T64[__builtin_ctzll(m)]; m &= m - 1;
#ifdef GPP_NOFP
                    do_prime(p, gn, A, tab);
#else
                    feed(p, &B, A, tab, W);
#endif
                }
            }
        } else {
        const u64 nwt = (tot + 63) / 64;                           // bit x of the chunk stands for the odd number a1 + 2x
        u64 first = 0;
        if (a1 > 61 && nbprime >= NSMALL) {                        // pass 1: the primes 3 .. 61 (none of them lies in the chunk)
            u64 r[NG]; for (int g = 0; g < NG; g++) r[g] = a1 % PG[g];
            for (u64 w = 0; w < nwt; w++) {
                u64 m = ~(u64)0;
                for (int g = 0; g < NG; g++) { m &= TG[g][r[g]]; r[g] += INCG[g]; if (r[g] >= PG[g]) r[g] -= PG[g]; }
                bits[w] = m;
            }
            first = NSMALL;
        } else memset(bits, 0xff, nwt * 8);
        if (tot & 63) bits[nwt - 1] &= ((u64)1 << (tot & 63)) - 1;
        u64 nq = first, nmed = 0;                                  // the other sieving primes and their first hits
        for (; nq < nbprime; nq++) {
            const u64 q = bprime[nq]; if (q * q >= b) break;
            u64 st = q * q; if (st < a1) { st = (a1 + q - 1) / q * q; if (!(st & 1)) st += q; }
            nxt[nq] = (st - a1) / 2;
            if (q < SEGN) nmed = nq + 1;
        }
        if (nmed < first) nmed = first;
        for (u64 off = 0; off < tot; off += SEGN) {                // pass 2: primes below the segment length
            const u64 cnt = tot - off < SEGN ? tot - off : SEGN; u64 *restrict sb = bits + off / 64;
            for (u64 i = first; i < nmed; i++) {
                u64 x = nxt[i]; const u64 q = bprime[i];
                while (x < cnt) { sb[x >> 6] &= ~((u64)1 << (x & 63)); x += q; }
                nxt[i] = x - cnt;
            }
        }
        for (u64 i = nmed; i < nq; i++) {                          // pass 3: the larger primes
            const u64 q = bprime[i];
            for (u64 x = nxt[i]; x < tot; x += q) bits[x >> 6] &= ~((u64)1 << (x & 63));
        }
        for (u64 w = 0; w < nwt; w++) {                            // the primes of the chunk, in increasing order
            u64 m = bits[w];
            while (m) {
                const u64 p = a1 + 2 * (w * 64 + (u64)__builtin_ctzll(m)); m &= m - 1;
#ifdef GPP_NOFP
                do_prime(p, gn, A, tab);
#else
                feed(p, &B, A, tab, W);
#endif
            }
        }
        }
#ifndef GPP_NOFP
        if (B.nb && gnopad) for (int i = 0; i < B.nb; i++) do_prime(B.buf[i], gn, A, tab);
        else if (B.nb) {                                           // an incomplete batch: fill it with copies of its last prime
            const int cnt = B.nb;
            for (int i = cnt; i < NL; i++) B.buf[i] = B.buf[cnt - 1];
            fp_batch(B.buf, gn, A, W, cnt);
        }
        B.nb = 0;
#endif
    }
#ifndef GPP_NOFP
    free(W); free(gseen); A->nchk += gtailchk + gpowchk;
#endif
    free(tab); free(sv); free(nxt); free(bits); free(wst); return 0;
}
static void hex128(u128 v){ printf("%016llx%016llx", (unsigned long long)(v >> 64), (unsigned long long)v); }
int main(int argc, char **argv){
    if (argc < 2) { fprintf(stderr, "usage: gpp2 n [threads [p_lo p_hi]]\n"); return 1; }
    gn = strtoull(argv[1], 0, 10); int th = argc > 2 ? atoi(argv[2]) : 1;
    glo = argc > 4 ? strtoull(argv[3], 0, 10) : 2; ghi = argc > 4 ? strtoull(argv[4], 0, 10) : gn + 1;
    if (gn < 1 || gn >= ((u64)1 << 47)) { fprintf(stderr, "n out of range (1 .. 2^47)\n"); return 1; }
    gwide = gn >= ((u64)1 << 44) || getenv("GPP_WIDE") != 0; gnocf = getenv("GPP_NOCF") != 0;
    if (glo < 2) glo = 2;
    if (ghi > gn + 1) ghi = gn + 1;
    if (th < 1) th = 1;
    if (th > 256) th = 256;
    gsq = (u64)sqrtl((long double)gn) + 1;
    while (gsq * gsq <= gn) gsq++;
    while ((gsq - 1) * (gsq - 1) > gn) gsq--;                    // the smallest integer whose square exceeds n
    const u64 lim = (u64)sqrtl((long double)ghi) + 2;              // base primes for the sieve
    unsigned char *s0 = calloc(lim + 1, 1); bprime = malloc((lim / 2 + 8) * sizeof *bprime);
    for (u64 i = 3; i <= lim; i += 2) if (!s0[i]) { bprime[nbprime++] = (uint32_t)i; for (u64 j = i * i; j <= lim; j += 2 * i) s0[j] = 1; }
    free(s0);
#ifndef GPP_NOFP
    init_fp();
    gnosf = getenv("GPP_NOSF") != 0;
    gnopad = getenv("GPP_NOPAD") != 0;
    gnotail = getenv("GPP_NOTAIL") != 0;
    if (getenv("GPP_CHECK")) { const long k = atol(getenv("GPP_CHECK")); gcheck = k <= 0 ? 0 : k < NL ? 1 : (unsigned)(k / NL); }
#ifdef GPP_FAULTS
    gfault = getenv("GPP_FAULT") ? atoi(getenv("GPP_FAULT")) : 0;
    gfaultm = getenv("GPP_FAULT_M") ? strtoull(getenv("GPP_FAULT_M"), 0, 10) : (gfault == 1 ? 100 : 100000);
#endif
    gnopwm = getenv("GPP_NOPWM") != 0;
    if (getenv("GPP_SFLO")) gsflo = atoi(getenv("GPP_SFLO"));
    if (!gnosf) {                                                  // the table reaches as far as this range of primes needs
        int mt = getenv("GPP_SFMAX") ? atoi(getenv("GPP_SFMAX")) : SFMAX, mc = getenv("GPP_SFCK") ? atoi(getenv("GPP_SFCK")) : SFCKMAX;
        const u64 lo2 = glo > gsq ? glo : gsq, need = lo2 <= gn ? gn / lo2 : 0;
        if ((u64)mt > need) mt = (int)need;
        if ((u64)mc > need) mc = (int)need;
        if (need > (u64)mt) {                                      // check points are needed: is there a file of them?
            const u64 f1 = sf_deep_open();
            if (f1 > (u64)mt && f1 - 1 < (u64)mc) mc = (int)(f1 - 1);   // then build the built-in ones only below its first
        }
        sf_build(mt, mc);
        sf_deep(need, ghi > 1 ? gn / (ghi - 1) : 0, glo <= gsq && ghi > 1 ? (ghi - 1 < gsq ? ghi - 1 : gsq) : 0);
#ifdef GPP_FAULTS
        sfent *fe = 0;
        if (gfault == 1 && gfaultm >= 2 && gfaultm <= (u64)SFM) fe = &SF[gfaultm];
        if (gfault == 2 && SFNC) { int k = 0; while (k + 1 < SFNC && (u64)SFCK[k + 1].M <= gfaultm) k++; fe = &SFCK[k]; }
        if (fe) for (int k = 0; k < 8; k++) if (fe->sgn[k] != 0.0) { fe->sgn[k] = -fe->sgn[k]; break; }
#endif
    }
#endif
    init_patterns();
    if (getenv("GPP_NOPACK")) gnopack = 1;
    if (getenv("GPP_WSEG")) gwseg = (uint32_t)atoi(getenv("GPP_WSEG"));
    if (getenv("GPP_WQS")) gwqs = (uint32_t)atoi(getenv("GPP_WQS"));
    if (getenv("GPP_WBLK")) gwblk = (uint32_t)atoi(getenv("GPP_WBLK"));
    if (getenv("GPP_WQM")) gwqm = (uint32_t)atoi(getenv("GPP_WQM"));
    if (gwseg < 10 || gwseg > 24 || gwblk < 10 || gwblk > 28) { fprintf(stderr, "GPP_WSEG must be 10 .. 24 and GPP_WBLK 10 .. 28\n"); return 1; }
    if (!gnopack) init_wheel();
    {                                                              // chunks above sqrt(n): 2 MB of bits each, smaller when the
        const u64 lo2 = glo > gsq ? glo : gsq, span = ghi > lo2 ? ghi - lo2 : 0;   // range is short, so that every thread gets several
        u64 c = (span / ((u64)th * 4) + 128) & ~(u64)127;
        if (c < 4096) c = 4096;
        gchunk = c < 2 * SEGN * CHUNKSEG ? c : 2 * SEGN * CHUNKSEG;
    }
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    next_seg = glo;
    pthread_t tid[256]; static acc accs[256]; acc tot; memset(&tot, 0, sizeof tot);
    for (int i = 0; i < th; i++) pthread_create(&tid[i], 0, work, &accs[i]);
    for (int i = 0; i < th; i++) {
        pthread_join(tid[i], 0);
        for (int r = 0; r < 4; r++) for (int c = 0; c < 2; c++) tot.g[r][c] += accs[i].g[r][c];
        tot.nprime += accs[i].nprime; tot.npow += accs[i].npow; tot.steps += accs[i].steps; tot.nsf += accs[i].nsf; tot.nchk += accs[i].nchk;
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    printf("%llu %llu %llu", (unsigned long long)gn, (unsigned long long)glo, (unsigned long long)ghi);
    for (int r = 0; r < 4; r++) for (int c = 0; c < 2; c++) { printf(" "); hex128(tot.g[r][c]); }
    printf(" %llu %llu %.2f %s %llu\n", (unsigned long long)(tot.nprime + tot.npow), (unsigned long long)tot.steps,
           (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec), BUILD, (unsigned long long)tot.nchk);
#ifndef GPP_NOFP
    if (getenv("GPP_STATS")) fprintf(stderr, "STATS %llu primes by shared fractions, every M up to %d, %d check points up to %d (%d of them from a file)\n",
                                     (unsigned long long)tot.nsf, SFM, SFNC, SFNC ? SFCK[SFNC - 1].M : 0, gsfdeep);
#endif
    return 0;
}
