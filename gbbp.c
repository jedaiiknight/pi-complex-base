// Digit extraction in a Gaussian-integer base beta = -n + i  (n = 3: digits 0-9;  n = 2: digits 0-4).
// Prints  sum_{k=1..D} [ c_k * beta^(D-k) mod k ] / k   mod Z[i]   as two 128-bit fixed-point fractions (hex).
// n = 3: c_k = 2 i^k - (-1)^k   -> constant log(5*sqrt(2)/9) - i*pi/4
// n = 2: c_k =   i^k - (-1)^k   -> constant -log(2)/2 - i*pi/4
// n = 2 with the word pi as 4th argument: c_k = 0, -6+2i, -4i, 6+2i (k mod 4)   -> constant pi itself
// Usage: gbbp D n [threads] [pi]     (D < 2^30)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>
#include <time.h>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;

static const int C3[4][2] = {{1,0},{1,2},{-3,0},{1,-2}};
static const int C2[4][2] = {{0,0},{1,1},{-2,0},{1,-1}};
static const int C2PI[4][2] = {{0,0},{-6,2},{0,-4},{6,2}};
static const int (*ctab)[2]; static u64 nn;

static inline u64 red(u64 v, u64 k, double inv){          // v mod k for v < 2^61, k < 2^30
    u64 q = (u64)((double)v * inv); i64 r = (i64)(v - q*k);
    if (r < 0) r += k; else if (r >= (i64)k) r -= k;
    return (u64)r;
}
static inline u128 frac128(u64 r, u64 k){                 // floor(2^128 * r / k), r < k
    u128 t = (u128)r << 64; u64 hi = (u64)(t / k); u64 rem = (u64)(t % k);
    u64 lo = (u64)(((u128)rem << 64) / k);
    return ((u128)hi << 64) | lo;
}
typedef struct { u64 D, k0, k1; u128 sx, sy; } job;
static void *work(void *v){
    job *j = v; u128 sx = 0, sy = 0; u64 D = j->D, n = nn;
    for (u64 k = j->k0; k < j->k1; k++) {
        if (k == 1) continue;                              // everything is 0 mod 1
        double inv = 1.0 / (double)k;
        u64 e = D - k, a = 1, b = 0;
        if (e) for (int t = 63 - __builtin_clzll(e); t >= 0; t--) {
            u64 s = a + b; if (s >= k) s -= k;
            u64 df = a + k - b; if (df >= k) df -= k;
            u64 a2 = a + a; if (a2 >= k) a2 -= k;
            u64 na = red(s * df, k, inv), nb = red(a2 * b, k, inv);      // (a+bi)^2
            a = na; b = nb;
            if ((e >> t) & 1) {                                           // times (-n + i)
                na = red(n*(k - a) + (k - b), k, inv); nb = red(a + n*(k - b), k, inv);
                a = na; b = nb;
            }
        }
        int cx = ctab[k & 3][0], cy = ctab[k & 3][1];
        i64 K = (i64)k, rx = ((i64)a*cx - (i64)b*cy) % K, ry = ((i64)a*cy + (i64)b*cx) % K;
        if (rx < 0) rx += K; if (ry < 0) ry += K;
        sx += frac128((u64)rx, k); sy += frac128((u64)ry, k);
    }
    j->sx = sx; j->sy = sy; return 0;
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
int main(int argc, char **argv){
    u64 D = strtoull(argv[1], 0, 10); nn = strtoull(argv[2], 0, 10); int nt = argc > 3 ? atoi(argv[3]) : 2;
    ctab = nn == 3 ? C3 : C2;
    if (argc > 4 && nn == 2) ctab = C2PI;
    double t0 = now(); pthread_t th[64]; job jb[64];
    for (int i = 0; i < nt; i++) {
        jb[i].D = D; jb[i].k0 = 1 + (u64)((u128)D * i / nt); jb[i].k1 = 1 + (u64)((u128)D * (i+1) / nt);
        pthread_create(&th[i], 0, work, &jb[i]);
    }
    u128 sx = 0, sy = 0;
    for (int i = 0; i < nt; i++) { pthread_join(th[i], 0); sx += jb[i].sx; sy += jb[i].sy; }
    printf("%llu %llu %016llx%016llx %016llx%016llx %.1f\n", (unsigned long long)D, (unsigned long long)nn,
           (unsigned long long)(sx >> 64), (unsigned long long)sx, (unsigned long long)(sy >> 64), (unsigned long long)sy, now() - t0);
    return 0;
}
