// written by kgen.py: do not edit
static void pown_c(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    for (int t = sh - 1; t >= 0; t--) {
        for (int v = 0; v < NL; v++) {
            const int bit = (int)((E[v] >> t) & 1);
            const double t1 = Ax[v] + Ay[v];
            const double t2 = Ax[v] - Ay[v];
            const double t3 = mm(t1, t2, Md[v], IM[v]);
            const double t4 = Ax[v] + Ax[v];
            const double t5 = mm(t4, Ay[v], Md[v], IM[v]);
            const double t6 = bit ? FMA(-2.0, t3, -t5) : t3;
            const double t7 = bit ? FMA(-2.0, t5, t3) : t5;
            Ax[v] = t6;
            Ay[v] = t7;
        }
    }
}
static void poww_c(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    for (int t = sh - 1; t >= 0; t--) {
        for (int v = 0; v < NL; v++) {
            const int bit = (int)((E[v] >> t) & 1);
            const double t1 = Ax[v] + Ay[v];
            const double t2 = Ax[v] - Ay[v];
            const double t3 = mm(t1, t2, Md[v], IM[v]);
            const double t4 = Ax[v] + Ax[v];
            const double t5 = mm(t4, Ay[v], Md[v], IM[v]);
            const double t6 = bit ? FMA(-2.0, t3, -t5) : t3;
            const double t7 = red(t6, Md[v], IM[v]);
            const double t8 = bit ? FMA(-2.0, t5, t3) : t5;
            const double t9 = red(t8, Md[v], IM[v]);
            Ax[v] = t7;
            Ay[v] = t9;
        }
    }
}
#if defined(__AVX512F__)
#include <immintrin.h>
static void pown_v(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const __m512d two = _mm512_set1_pd(2.0), magic = _mm512_set1_pd(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 32) {
        __m512d Ax0 = _mm512_loadu_pd(Ax + g + 0), Ay0 = _mm512_loadu_pd(Ay + g + 0);
        const __m512d m0 = _mm512_loadu_pd(Md + g + 0), i0 = _mm512_loadu_pd(IM + g + 0); const __m512i e0 = _mm512_loadu_si512(E + g + 0);
        __m512d Ax1 = _mm512_loadu_pd(Ax + g + 8), Ay1 = _mm512_loadu_pd(Ay + g + 8);
        const __m512d m1 = _mm512_loadu_pd(Md + g + 8), i1 = _mm512_loadu_pd(IM + g + 8); const __m512i e1 = _mm512_loadu_si512(E + g + 8);
        __m512d Ax2 = _mm512_loadu_pd(Ax + g + 16), Ay2 = _mm512_loadu_pd(Ay + g + 16);
        const __m512d m2 = _mm512_loadu_pd(Md + g + 16), i2 = _mm512_loadu_pd(IM + g + 16); const __m512i e2 = _mm512_loadu_si512(E + g + 16);
        __m512d Ax3 = _mm512_loadu_pd(Ax + g + 24), Ay3 = _mm512_loadu_pd(Ay + g + 24);
        const __m512d m3 = _mm512_loadu_pd(Md + g + 24), i3 = _mm512_loadu_pd(IM + g + 24); const __m512i e3 = _mm512_loadu_si512(E + g + 24);
        for (int t = sh - 1; t >= 0; t--) {
            const __m512i bt = _mm512_set1_epi64((long long)((u64)1 << t));
            const __mmask8 k0 = _mm512_test_epi64_mask(e0, bt);
            const __m512d t1_0 = _mm512_add_pd(Ax0, Ay0);
            const __m512d t2_0 = _mm512_sub_pd(Ax0, Ay0);
            const __m512d t3_0h = _mm512_mul_pd(t1_0, t2_0), t3_0l = _mm512_fmsub_pd(t1_0, t2_0, t3_0h);
            const __m512d t3_0q = _mm512_roundscale_pd(_mm512_mul_pd(t3_0h, i0), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_0 = _mm512_add_pd(_mm512_fnmadd_pd(t3_0q, m0, t3_0h), t3_0l);
            const __m512d t4_0 = _mm512_add_pd(Ax0, Ax0);
            const __m512d t5_0h = _mm512_mul_pd(t4_0, Ay0), t5_0l = _mm512_fmsub_pd(t4_0, Ay0, t5_0h);
            const __m512d t5_0q = _mm512_roundscale_pd(_mm512_mul_pd(t5_0h, i0), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_0 = _mm512_add_pd(_mm512_fnmadd_pd(t5_0q, m0, t5_0h), t5_0l);
            const __m512d t6_0 = _mm512_mask_fnmsub_pd(t3_0, k0, two, t5_0);
            const __m512d t7_0 = _mm512_mask_fnmadd_pd(t5_0, k0, two, t3_0);
            Ax0 = t6_0;
            Ay0 = t7_0;
            const __mmask8 k1 = _mm512_test_epi64_mask(e1, bt);
            const __m512d t1_1 = _mm512_add_pd(Ax1, Ay1);
            const __m512d t2_1 = _mm512_sub_pd(Ax1, Ay1);
            const __m512d t3_1h = _mm512_mul_pd(t1_1, t2_1), t3_1l = _mm512_fmsub_pd(t1_1, t2_1, t3_1h);
            const __m512d t3_1q = _mm512_roundscale_pd(_mm512_mul_pd(t3_1h, i1), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_1 = _mm512_add_pd(_mm512_fnmadd_pd(t3_1q, m1, t3_1h), t3_1l);
            const __m512d t4_1 = _mm512_add_pd(Ax1, Ax1);
            const __m512d t5_1h = _mm512_mul_pd(t4_1, Ay1), t5_1l = _mm512_fmsub_pd(t4_1, Ay1, t5_1h);
            const __m512d t5_1q = _mm512_roundscale_pd(_mm512_mul_pd(t5_1h, i1), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_1 = _mm512_add_pd(_mm512_fnmadd_pd(t5_1q, m1, t5_1h), t5_1l);
            const __m512d t6_1 = _mm512_mask_fnmsub_pd(t3_1, k1, two, t5_1);
            const __m512d t7_1 = _mm512_mask_fnmadd_pd(t5_1, k1, two, t3_1);
            Ax1 = t6_1;
            Ay1 = t7_1;
            const __mmask8 k2 = _mm512_test_epi64_mask(e2, bt);
            const __m512d t1_2 = _mm512_add_pd(Ax2, Ay2);
            const __m512d t2_2 = _mm512_sub_pd(Ax2, Ay2);
            const __m512d t3_2h = _mm512_mul_pd(t1_2, t2_2), t3_2l = _mm512_fmsub_pd(t1_2, t2_2, t3_2h);
            const __m512d t3_2q = _mm512_roundscale_pd(_mm512_mul_pd(t3_2h, i2), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_2 = _mm512_add_pd(_mm512_fnmadd_pd(t3_2q, m2, t3_2h), t3_2l);
            const __m512d t4_2 = _mm512_add_pd(Ax2, Ax2);
            const __m512d t5_2h = _mm512_mul_pd(t4_2, Ay2), t5_2l = _mm512_fmsub_pd(t4_2, Ay2, t5_2h);
            const __m512d t5_2q = _mm512_roundscale_pd(_mm512_mul_pd(t5_2h, i2), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_2 = _mm512_add_pd(_mm512_fnmadd_pd(t5_2q, m2, t5_2h), t5_2l);
            const __m512d t6_2 = _mm512_mask_fnmsub_pd(t3_2, k2, two, t5_2);
            const __m512d t7_2 = _mm512_mask_fnmadd_pd(t5_2, k2, two, t3_2);
            Ax2 = t6_2;
            Ay2 = t7_2;
            const __mmask8 k3 = _mm512_test_epi64_mask(e3, bt);
            const __m512d t1_3 = _mm512_add_pd(Ax3, Ay3);
            const __m512d t2_3 = _mm512_sub_pd(Ax3, Ay3);
            const __m512d t3_3h = _mm512_mul_pd(t1_3, t2_3), t3_3l = _mm512_fmsub_pd(t1_3, t2_3, t3_3h);
            const __m512d t3_3q = _mm512_roundscale_pd(_mm512_mul_pd(t3_3h, i3), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_3 = _mm512_add_pd(_mm512_fnmadd_pd(t3_3q, m3, t3_3h), t3_3l);
            const __m512d t4_3 = _mm512_add_pd(Ax3, Ax3);
            const __m512d t5_3h = _mm512_mul_pd(t4_3, Ay3), t5_3l = _mm512_fmsub_pd(t4_3, Ay3, t5_3h);
            const __m512d t5_3q = _mm512_roundscale_pd(_mm512_mul_pd(t5_3h, i3), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_3 = _mm512_add_pd(_mm512_fnmadd_pd(t5_3q, m3, t5_3h), t5_3l);
            const __m512d t6_3 = _mm512_mask_fnmsub_pd(t3_3, k3, two, t5_3);
            const __m512d t7_3 = _mm512_mask_fnmadd_pd(t5_3, k3, two, t3_3);
            Ax3 = t6_3;
            Ay3 = t7_3;
        }
        _mm512_storeu_pd(Ax + g + 0, Ax0); _mm512_storeu_pd(Ay + g + 0, Ay0);
        _mm512_storeu_pd(Ax + g + 8, Ax1); _mm512_storeu_pd(Ay + g + 8, Ay1);
        _mm512_storeu_pd(Ax + g + 16, Ax2); _mm512_storeu_pd(Ay + g + 16, Ay2);
        _mm512_storeu_pd(Ax + g + 24, Ax3); _mm512_storeu_pd(Ay + g + 24, Ay3);
    }
}
static void pown_f(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const __m512d two = _mm512_set1_pd(2.0), magic = _mm512_set1_pd(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 32) {
        __m512d Ax0 = _mm512_loadu_pd(Ax + g + 0), Ay0 = _mm512_loadu_pd(Ay + g + 0);
        const __m512d m0 = _mm512_loadu_pd(Md + g + 0), i0 = _mm512_loadu_pd(IM + g + 0); const __m512i e0 = _mm512_loadu_si512(E + g + 0);
        __m512d Ax1 = _mm512_loadu_pd(Ax + g + 8), Ay1 = _mm512_loadu_pd(Ay + g + 8);
        const __m512d m1 = _mm512_loadu_pd(Md + g + 8), i1 = _mm512_loadu_pd(IM + g + 8); const __m512i e1 = _mm512_loadu_si512(E + g + 8);
        __m512d Ax2 = _mm512_loadu_pd(Ax + g + 16), Ay2 = _mm512_loadu_pd(Ay + g + 16);
        const __m512d m2 = _mm512_loadu_pd(Md + g + 16), i2 = _mm512_loadu_pd(IM + g + 16); const __m512i e2 = _mm512_loadu_si512(E + g + 16);
        __m512d Ax3 = _mm512_loadu_pd(Ax + g + 24), Ay3 = _mm512_loadu_pd(Ay + g + 24);
        const __m512d m3 = _mm512_loadu_pd(Md + g + 24), i3 = _mm512_loadu_pd(IM + g + 24); const __m512i e3 = _mm512_loadu_si512(E + g + 24);
        for (int t = sh - 1; t >= 0; t--) {
            const __m512i bt = _mm512_set1_epi64((long long)((u64)1 << t));
            const __mmask8 k0 = _mm512_test_epi64_mask(e0, bt);
            const __m512d t1_0 = _mm512_add_pd(Ax0, Ay0);
            const __m512d t2_0 = _mm512_sub_pd(Ax0, Ay0);
            const __m512d t3_0h = _mm512_mul_pd(t1_0, t2_0), t3_0l = _mm512_fmsub_pd(t1_0, t2_0, t3_0h);
            const __m512d t3_0q = _mm512_sub_pd(_mm512_fmadd_pd(t3_0h, i0, magic), magic);
            const __m512d t3_0 = _mm512_add_pd(_mm512_fnmadd_pd(t3_0q, m0, t3_0h), t3_0l);
            const __m512d t4_0 = _mm512_add_pd(Ax0, Ax0);
            const __m512d t5_0h = _mm512_mul_pd(t4_0, Ay0), t5_0l = _mm512_fmsub_pd(t4_0, Ay0, t5_0h);
            const __m512d t5_0q = _mm512_sub_pd(_mm512_fmadd_pd(t5_0h, i0, magic), magic);
            const __m512d t5_0 = _mm512_add_pd(_mm512_fnmadd_pd(t5_0q, m0, t5_0h), t5_0l);
            const __m512d t6_0 = _mm512_mask_fnmsub_pd(t3_0, k0, two, t5_0);
            const __m512d t7_0 = _mm512_mask_fnmadd_pd(t5_0, k0, two, t3_0);
            Ax0 = t6_0;
            Ay0 = t7_0;
            const __mmask8 k1 = _mm512_test_epi64_mask(e1, bt);
            const __m512d t1_1 = _mm512_add_pd(Ax1, Ay1);
            const __m512d t2_1 = _mm512_sub_pd(Ax1, Ay1);
            const __m512d t3_1h = _mm512_mul_pd(t1_1, t2_1), t3_1l = _mm512_fmsub_pd(t1_1, t2_1, t3_1h);
            const __m512d t3_1q = _mm512_sub_pd(_mm512_fmadd_pd(t3_1h, i1, magic), magic);
            const __m512d t3_1 = _mm512_add_pd(_mm512_fnmadd_pd(t3_1q, m1, t3_1h), t3_1l);
            const __m512d t4_1 = _mm512_add_pd(Ax1, Ax1);
            const __m512d t5_1h = _mm512_mul_pd(t4_1, Ay1), t5_1l = _mm512_fmsub_pd(t4_1, Ay1, t5_1h);
            const __m512d t5_1q = _mm512_sub_pd(_mm512_fmadd_pd(t5_1h, i1, magic), magic);
            const __m512d t5_1 = _mm512_add_pd(_mm512_fnmadd_pd(t5_1q, m1, t5_1h), t5_1l);
            const __m512d t6_1 = _mm512_mask_fnmsub_pd(t3_1, k1, two, t5_1);
            const __m512d t7_1 = _mm512_mask_fnmadd_pd(t5_1, k1, two, t3_1);
            Ax1 = t6_1;
            Ay1 = t7_1;
            const __mmask8 k2 = _mm512_test_epi64_mask(e2, bt);
            const __m512d t1_2 = _mm512_add_pd(Ax2, Ay2);
            const __m512d t2_2 = _mm512_sub_pd(Ax2, Ay2);
            const __m512d t3_2h = _mm512_mul_pd(t1_2, t2_2), t3_2l = _mm512_fmsub_pd(t1_2, t2_2, t3_2h);
            const __m512d t3_2q = _mm512_sub_pd(_mm512_fmadd_pd(t3_2h, i2, magic), magic);
            const __m512d t3_2 = _mm512_add_pd(_mm512_fnmadd_pd(t3_2q, m2, t3_2h), t3_2l);
            const __m512d t4_2 = _mm512_add_pd(Ax2, Ax2);
            const __m512d t5_2h = _mm512_mul_pd(t4_2, Ay2), t5_2l = _mm512_fmsub_pd(t4_2, Ay2, t5_2h);
            const __m512d t5_2q = _mm512_sub_pd(_mm512_fmadd_pd(t5_2h, i2, magic), magic);
            const __m512d t5_2 = _mm512_add_pd(_mm512_fnmadd_pd(t5_2q, m2, t5_2h), t5_2l);
            const __m512d t6_2 = _mm512_mask_fnmsub_pd(t3_2, k2, two, t5_2);
            const __m512d t7_2 = _mm512_mask_fnmadd_pd(t5_2, k2, two, t3_2);
            Ax2 = t6_2;
            Ay2 = t7_2;
            const __mmask8 k3 = _mm512_test_epi64_mask(e3, bt);
            const __m512d t1_3 = _mm512_add_pd(Ax3, Ay3);
            const __m512d t2_3 = _mm512_sub_pd(Ax3, Ay3);
            const __m512d t3_3h = _mm512_mul_pd(t1_3, t2_3), t3_3l = _mm512_fmsub_pd(t1_3, t2_3, t3_3h);
            const __m512d t3_3q = _mm512_sub_pd(_mm512_fmadd_pd(t3_3h, i3, magic), magic);
            const __m512d t3_3 = _mm512_add_pd(_mm512_fnmadd_pd(t3_3q, m3, t3_3h), t3_3l);
            const __m512d t4_3 = _mm512_add_pd(Ax3, Ax3);
            const __m512d t5_3h = _mm512_mul_pd(t4_3, Ay3), t5_3l = _mm512_fmsub_pd(t4_3, Ay3, t5_3h);
            const __m512d t5_3q = _mm512_sub_pd(_mm512_fmadd_pd(t5_3h, i3, magic), magic);
            const __m512d t5_3 = _mm512_add_pd(_mm512_fnmadd_pd(t5_3q, m3, t5_3h), t5_3l);
            const __m512d t6_3 = _mm512_mask_fnmsub_pd(t3_3, k3, two, t5_3);
            const __m512d t7_3 = _mm512_mask_fnmadd_pd(t5_3, k3, two, t3_3);
            Ax3 = t6_3;
            Ay3 = t7_3;
        }
        _mm512_storeu_pd(Ax + g + 0, Ax0); _mm512_storeu_pd(Ay + g + 0, Ay0);
        _mm512_storeu_pd(Ax + g + 8, Ax1); _mm512_storeu_pd(Ay + g + 8, Ay1);
        _mm512_storeu_pd(Ax + g + 16, Ax2); _mm512_storeu_pd(Ay + g + 16, Ay2);
        _mm512_storeu_pd(Ax + g + 24, Ax3); _mm512_storeu_pd(Ay + g + 24, Ay3);
    }
}
static void poww_v(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const __m512d two = _mm512_set1_pd(2.0), magic = _mm512_set1_pd(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 32) {
        __m512d Ax0 = _mm512_loadu_pd(Ax + g + 0), Ay0 = _mm512_loadu_pd(Ay + g + 0);
        const __m512d m0 = _mm512_loadu_pd(Md + g + 0), i0 = _mm512_loadu_pd(IM + g + 0); const __m512i e0 = _mm512_loadu_si512(E + g + 0);
        __m512d Ax1 = _mm512_loadu_pd(Ax + g + 8), Ay1 = _mm512_loadu_pd(Ay + g + 8);
        const __m512d m1 = _mm512_loadu_pd(Md + g + 8), i1 = _mm512_loadu_pd(IM + g + 8); const __m512i e1 = _mm512_loadu_si512(E + g + 8);
        __m512d Ax2 = _mm512_loadu_pd(Ax + g + 16), Ay2 = _mm512_loadu_pd(Ay + g + 16);
        const __m512d m2 = _mm512_loadu_pd(Md + g + 16), i2 = _mm512_loadu_pd(IM + g + 16); const __m512i e2 = _mm512_loadu_si512(E + g + 16);
        __m512d Ax3 = _mm512_loadu_pd(Ax + g + 24), Ay3 = _mm512_loadu_pd(Ay + g + 24);
        const __m512d m3 = _mm512_loadu_pd(Md + g + 24), i3 = _mm512_loadu_pd(IM + g + 24); const __m512i e3 = _mm512_loadu_si512(E + g + 24);
        for (int t = sh - 1; t >= 0; t--) {
            const __m512i bt = _mm512_set1_epi64((long long)((u64)1 << t));
            const __mmask8 k0 = _mm512_test_epi64_mask(e0, bt);
            const __m512d t1_0 = _mm512_add_pd(Ax0, Ay0);
            const __m512d t2_0 = _mm512_sub_pd(Ax0, Ay0);
            const __m512d t3_0h = _mm512_mul_pd(t1_0, t2_0), t3_0l = _mm512_fmsub_pd(t1_0, t2_0, t3_0h);
            const __m512d t3_0q = _mm512_roundscale_pd(_mm512_mul_pd(t3_0h, i0), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_0 = _mm512_add_pd(_mm512_fnmadd_pd(t3_0q, m0, t3_0h), t3_0l);
            const __m512d t4_0 = _mm512_add_pd(Ax0, Ax0);
            const __m512d t5_0h = _mm512_mul_pd(t4_0, Ay0), t5_0l = _mm512_fmsub_pd(t4_0, Ay0, t5_0h);
            const __m512d t5_0q = _mm512_roundscale_pd(_mm512_mul_pd(t5_0h, i0), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_0 = _mm512_add_pd(_mm512_fnmadd_pd(t5_0q, m0, t5_0h), t5_0l);
            const __m512d t6_0 = _mm512_mask_fnmsub_pd(t3_0, k0, two, t5_0);
            const __m512d t7_0q = _mm512_roundscale_pd(_mm512_mul_pd(t6_0, i0), _MM_FROUND_CUR_DIRECTION);
            const __m512d t7_0 = _mm512_fnmadd_pd(t7_0q, m0, t6_0);
            const __m512d t8_0 = _mm512_mask_fnmadd_pd(t5_0, k0, two, t3_0);
            const __m512d t9_0q = _mm512_roundscale_pd(_mm512_mul_pd(t8_0, i0), _MM_FROUND_CUR_DIRECTION);
            const __m512d t9_0 = _mm512_fnmadd_pd(t9_0q, m0, t8_0);
            Ax0 = t7_0;
            Ay0 = t9_0;
            const __mmask8 k1 = _mm512_test_epi64_mask(e1, bt);
            const __m512d t1_1 = _mm512_add_pd(Ax1, Ay1);
            const __m512d t2_1 = _mm512_sub_pd(Ax1, Ay1);
            const __m512d t3_1h = _mm512_mul_pd(t1_1, t2_1), t3_1l = _mm512_fmsub_pd(t1_1, t2_1, t3_1h);
            const __m512d t3_1q = _mm512_roundscale_pd(_mm512_mul_pd(t3_1h, i1), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_1 = _mm512_add_pd(_mm512_fnmadd_pd(t3_1q, m1, t3_1h), t3_1l);
            const __m512d t4_1 = _mm512_add_pd(Ax1, Ax1);
            const __m512d t5_1h = _mm512_mul_pd(t4_1, Ay1), t5_1l = _mm512_fmsub_pd(t4_1, Ay1, t5_1h);
            const __m512d t5_1q = _mm512_roundscale_pd(_mm512_mul_pd(t5_1h, i1), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_1 = _mm512_add_pd(_mm512_fnmadd_pd(t5_1q, m1, t5_1h), t5_1l);
            const __m512d t6_1 = _mm512_mask_fnmsub_pd(t3_1, k1, two, t5_1);
            const __m512d t7_1q = _mm512_roundscale_pd(_mm512_mul_pd(t6_1, i1), _MM_FROUND_CUR_DIRECTION);
            const __m512d t7_1 = _mm512_fnmadd_pd(t7_1q, m1, t6_1);
            const __m512d t8_1 = _mm512_mask_fnmadd_pd(t5_1, k1, two, t3_1);
            const __m512d t9_1q = _mm512_roundscale_pd(_mm512_mul_pd(t8_1, i1), _MM_FROUND_CUR_DIRECTION);
            const __m512d t9_1 = _mm512_fnmadd_pd(t9_1q, m1, t8_1);
            Ax1 = t7_1;
            Ay1 = t9_1;
            const __mmask8 k2 = _mm512_test_epi64_mask(e2, bt);
            const __m512d t1_2 = _mm512_add_pd(Ax2, Ay2);
            const __m512d t2_2 = _mm512_sub_pd(Ax2, Ay2);
            const __m512d t3_2h = _mm512_mul_pd(t1_2, t2_2), t3_2l = _mm512_fmsub_pd(t1_2, t2_2, t3_2h);
            const __m512d t3_2q = _mm512_roundscale_pd(_mm512_mul_pd(t3_2h, i2), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_2 = _mm512_add_pd(_mm512_fnmadd_pd(t3_2q, m2, t3_2h), t3_2l);
            const __m512d t4_2 = _mm512_add_pd(Ax2, Ax2);
            const __m512d t5_2h = _mm512_mul_pd(t4_2, Ay2), t5_2l = _mm512_fmsub_pd(t4_2, Ay2, t5_2h);
            const __m512d t5_2q = _mm512_roundscale_pd(_mm512_mul_pd(t5_2h, i2), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_2 = _mm512_add_pd(_mm512_fnmadd_pd(t5_2q, m2, t5_2h), t5_2l);
            const __m512d t6_2 = _mm512_mask_fnmsub_pd(t3_2, k2, two, t5_2);
            const __m512d t7_2q = _mm512_roundscale_pd(_mm512_mul_pd(t6_2, i2), _MM_FROUND_CUR_DIRECTION);
            const __m512d t7_2 = _mm512_fnmadd_pd(t7_2q, m2, t6_2);
            const __m512d t8_2 = _mm512_mask_fnmadd_pd(t5_2, k2, two, t3_2);
            const __m512d t9_2q = _mm512_roundscale_pd(_mm512_mul_pd(t8_2, i2), _MM_FROUND_CUR_DIRECTION);
            const __m512d t9_2 = _mm512_fnmadd_pd(t9_2q, m2, t8_2);
            Ax2 = t7_2;
            Ay2 = t9_2;
            const __mmask8 k3 = _mm512_test_epi64_mask(e3, bt);
            const __m512d t1_3 = _mm512_add_pd(Ax3, Ay3);
            const __m512d t2_3 = _mm512_sub_pd(Ax3, Ay3);
            const __m512d t3_3h = _mm512_mul_pd(t1_3, t2_3), t3_3l = _mm512_fmsub_pd(t1_3, t2_3, t3_3h);
            const __m512d t3_3q = _mm512_roundscale_pd(_mm512_mul_pd(t3_3h, i3), _MM_FROUND_CUR_DIRECTION);
            const __m512d t3_3 = _mm512_add_pd(_mm512_fnmadd_pd(t3_3q, m3, t3_3h), t3_3l);
            const __m512d t4_3 = _mm512_add_pd(Ax3, Ax3);
            const __m512d t5_3h = _mm512_mul_pd(t4_3, Ay3), t5_3l = _mm512_fmsub_pd(t4_3, Ay3, t5_3h);
            const __m512d t5_3q = _mm512_roundscale_pd(_mm512_mul_pd(t5_3h, i3), _MM_FROUND_CUR_DIRECTION);
            const __m512d t5_3 = _mm512_add_pd(_mm512_fnmadd_pd(t5_3q, m3, t5_3h), t5_3l);
            const __m512d t6_3 = _mm512_mask_fnmsub_pd(t3_3, k3, two, t5_3);
            const __m512d t7_3q = _mm512_roundscale_pd(_mm512_mul_pd(t6_3, i3), _MM_FROUND_CUR_DIRECTION);
            const __m512d t7_3 = _mm512_fnmadd_pd(t7_3q, m3, t6_3);
            const __m512d t8_3 = _mm512_mask_fnmadd_pd(t5_3, k3, two, t3_3);
            const __m512d t9_3q = _mm512_roundscale_pd(_mm512_mul_pd(t8_3, i3), _MM_FROUND_CUR_DIRECTION);
            const __m512d t9_3 = _mm512_fnmadd_pd(t9_3q, m3, t8_3);
            Ax3 = t7_3;
            Ay3 = t9_3;
        }
        _mm512_storeu_pd(Ax + g + 0, Ax0); _mm512_storeu_pd(Ay + g + 0, Ay0);
        _mm512_storeu_pd(Ax + g + 8, Ax1); _mm512_storeu_pd(Ay + g + 8, Ay1);
        _mm512_storeu_pd(Ax + g + 16, Ax2); _mm512_storeu_pd(Ay + g + 16, Ay2);
        _mm512_storeu_pd(Ax + g + 24, Ax3); _mm512_storeu_pd(Ay + g + 24, Ay3);
    }
}
static void poww_f(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const __m512d two = _mm512_set1_pd(2.0), magic = _mm512_set1_pd(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 32) {
        __m512d Ax0 = _mm512_loadu_pd(Ax + g + 0), Ay0 = _mm512_loadu_pd(Ay + g + 0);
        const __m512d m0 = _mm512_loadu_pd(Md + g + 0), i0 = _mm512_loadu_pd(IM + g + 0); const __m512i e0 = _mm512_loadu_si512(E + g + 0);
        __m512d Ax1 = _mm512_loadu_pd(Ax + g + 8), Ay1 = _mm512_loadu_pd(Ay + g + 8);
        const __m512d m1 = _mm512_loadu_pd(Md + g + 8), i1 = _mm512_loadu_pd(IM + g + 8); const __m512i e1 = _mm512_loadu_si512(E + g + 8);
        __m512d Ax2 = _mm512_loadu_pd(Ax + g + 16), Ay2 = _mm512_loadu_pd(Ay + g + 16);
        const __m512d m2 = _mm512_loadu_pd(Md + g + 16), i2 = _mm512_loadu_pd(IM + g + 16); const __m512i e2 = _mm512_loadu_si512(E + g + 16);
        __m512d Ax3 = _mm512_loadu_pd(Ax + g + 24), Ay3 = _mm512_loadu_pd(Ay + g + 24);
        const __m512d m3 = _mm512_loadu_pd(Md + g + 24), i3 = _mm512_loadu_pd(IM + g + 24); const __m512i e3 = _mm512_loadu_si512(E + g + 24);
        for (int t = sh - 1; t >= 0; t--) {
            const __m512i bt = _mm512_set1_epi64((long long)((u64)1 << t));
            const __mmask8 k0 = _mm512_test_epi64_mask(e0, bt);
            const __m512d t1_0 = _mm512_add_pd(Ax0, Ay0);
            const __m512d t2_0 = _mm512_sub_pd(Ax0, Ay0);
            const __m512d t3_0h = _mm512_mul_pd(t1_0, t2_0), t3_0l = _mm512_fmsub_pd(t1_0, t2_0, t3_0h);
            const __m512d t3_0q = _mm512_sub_pd(_mm512_fmadd_pd(t3_0h, i0, magic), magic);
            const __m512d t3_0 = _mm512_add_pd(_mm512_fnmadd_pd(t3_0q, m0, t3_0h), t3_0l);
            const __m512d t4_0 = _mm512_add_pd(Ax0, Ax0);
            const __m512d t5_0h = _mm512_mul_pd(t4_0, Ay0), t5_0l = _mm512_fmsub_pd(t4_0, Ay0, t5_0h);
            const __m512d t5_0q = _mm512_sub_pd(_mm512_fmadd_pd(t5_0h, i0, magic), magic);
            const __m512d t5_0 = _mm512_add_pd(_mm512_fnmadd_pd(t5_0q, m0, t5_0h), t5_0l);
            const __m512d t6_0 = _mm512_mask_fnmsub_pd(t3_0, k0, two, t5_0);
            const __m512d t7_0q = _mm512_sub_pd(_mm512_fmadd_pd(t6_0, i0, magic), magic);
            const __m512d t7_0 = _mm512_fnmadd_pd(t7_0q, m0, t6_0);
            const __m512d t8_0 = _mm512_mask_fnmadd_pd(t5_0, k0, two, t3_0);
            const __m512d t9_0q = _mm512_sub_pd(_mm512_fmadd_pd(t8_0, i0, magic), magic);
            const __m512d t9_0 = _mm512_fnmadd_pd(t9_0q, m0, t8_0);
            Ax0 = t7_0;
            Ay0 = t9_0;
            const __mmask8 k1 = _mm512_test_epi64_mask(e1, bt);
            const __m512d t1_1 = _mm512_add_pd(Ax1, Ay1);
            const __m512d t2_1 = _mm512_sub_pd(Ax1, Ay1);
            const __m512d t3_1h = _mm512_mul_pd(t1_1, t2_1), t3_1l = _mm512_fmsub_pd(t1_1, t2_1, t3_1h);
            const __m512d t3_1q = _mm512_sub_pd(_mm512_fmadd_pd(t3_1h, i1, magic), magic);
            const __m512d t3_1 = _mm512_add_pd(_mm512_fnmadd_pd(t3_1q, m1, t3_1h), t3_1l);
            const __m512d t4_1 = _mm512_add_pd(Ax1, Ax1);
            const __m512d t5_1h = _mm512_mul_pd(t4_1, Ay1), t5_1l = _mm512_fmsub_pd(t4_1, Ay1, t5_1h);
            const __m512d t5_1q = _mm512_sub_pd(_mm512_fmadd_pd(t5_1h, i1, magic), magic);
            const __m512d t5_1 = _mm512_add_pd(_mm512_fnmadd_pd(t5_1q, m1, t5_1h), t5_1l);
            const __m512d t6_1 = _mm512_mask_fnmsub_pd(t3_1, k1, two, t5_1);
            const __m512d t7_1q = _mm512_sub_pd(_mm512_fmadd_pd(t6_1, i1, magic), magic);
            const __m512d t7_1 = _mm512_fnmadd_pd(t7_1q, m1, t6_1);
            const __m512d t8_1 = _mm512_mask_fnmadd_pd(t5_1, k1, two, t3_1);
            const __m512d t9_1q = _mm512_sub_pd(_mm512_fmadd_pd(t8_1, i1, magic), magic);
            const __m512d t9_1 = _mm512_fnmadd_pd(t9_1q, m1, t8_1);
            Ax1 = t7_1;
            Ay1 = t9_1;
            const __mmask8 k2 = _mm512_test_epi64_mask(e2, bt);
            const __m512d t1_2 = _mm512_add_pd(Ax2, Ay2);
            const __m512d t2_2 = _mm512_sub_pd(Ax2, Ay2);
            const __m512d t3_2h = _mm512_mul_pd(t1_2, t2_2), t3_2l = _mm512_fmsub_pd(t1_2, t2_2, t3_2h);
            const __m512d t3_2q = _mm512_sub_pd(_mm512_fmadd_pd(t3_2h, i2, magic), magic);
            const __m512d t3_2 = _mm512_add_pd(_mm512_fnmadd_pd(t3_2q, m2, t3_2h), t3_2l);
            const __m512d t4_2 = _mm512_add_pd(Ax2, Ax2);
            const __m512d t5_2h = _mm512_mul_pd(t4_2, Ay2), t5_2l = _mm512_fmsub_pd(t4_2, Ay2, t5_2h);
            const __m512d t5_2q = _mm512_sub_pd(_mm512_fmadd_pd(t5_2h, i2, magic), magic);
            const __m512d t5_2 = _mm512_add_pd(_mm512_fnmadd_pd(t5_2q, m2, t5_2h), t5_2l);
            const __m512d t6_2 = _mm512_mask_fnmsub_pd(t3_2, k2, two, t5_2);
            const __m512d t7_2q = _mm512_sub_pd(_mm512_fmadd_pd(t6_2, i2, magic), magic);
            const __m512d t7_2 = _mm512_fnmadd_pd(t7_2q, m2, t6_2);
            const __m512d t8_2 = _mm512_mask_fnmadd_pd(t5_2, k2, two, t3_2);
            const __m512d t9_2q = _mm512_sub_pd(_mm512_fmadd_pd(t8_2, i2, magic), magic);
            const __m512d t9_2 = _mm512_fnmadd_pd(t9_2q, m2, t8_2);
            Ax2 = t7_2;
            Ay2 = t9_2;
            const __mmask8 k3 = _mm512_test_epi64_mask(e3, bt);
            const __m512d t1_3 = _mm512_add_pd(Ax3, Ay3);
            const __m512d t2_3 = _mm512_sub_pd(Ax3, Ay3);
            const __m512d t3_3h = _mm512_mul_pd(t1_3, t2_3), t3_3l = _mm512_fmsub_pd(t1_3, t2_3, t3_3h);
            const __m512d t3_3q = _mm512_sub_pd(_mm512_fmadd_pd(t3_3h, i3, magic), magic);
            const __m512d t3_3 = _mm512_add_pd(_mm512_fnmadd_pd(t3_3q, m3, t3_3h), t3_3l);
            const __m512d t4_3 = _mm512_add_pd(Ax3, Ax3);
            const __m512d t5_3h = _mm512_mul_pd(t4_3, Ay3), t5_3l = _mm512_fmsub_pd(t4_3, Ay3, t5_3h);
            const __m512d t5_3q = _mm512_sub_pd(_mm512_fmadd_pd(t5_3h, i3, magic), magic);
            const __m512d t5_3 = _mm512_add_pd(_mm512_fnmadd_pd(t5_3q, m3, t5_3h), t5_3l);
            const __m512d t6_3 = _mm512_mask_fnmsub_pd(t3_3, k3, two, t5_3);
            const __m512d t7_3q = _mm512_sub_pd(_mm512_fmadd_pd(t6_3, i3, magic), magic);
            const __m512d t7_3 = _mm512_fnmadd_pd(t7_3q, m3, t6_3);
            const __m512d t8_3 = _mm512_mask_fnmadd_pd(t5_3, k3, two, t3_3);
            const __m512d t9_3q = _mm512_sub_pd(_mm512_fmadd_pd(t8_3, i3, magic), magic);
            const __m512d t9_3 = _mm512_fnmadd_pd(t9_3q, m3, t8_3);
            Ax3 = t7_3;
            Ay3 = t9_3;
        }
        _mm512_storeu_pd(Ax + g + 0, Ax0); _mm512_storeu_pd(Ay + g + 0, Ay0);
        _mm512_storeu_pd(Ax + g + 8, Ax1); _mm512_storeu_pd(Ay + g + 8, Ay1);
        _mm512_storeu_pd(Ax + g + 16, Ax2); _mm512_storeu_pd(Ay + g + 16, Ay2);
        _mm512_storeu_pd(Ax + g + 24, Ax3); _mm512_storeu_pd(Ay + g + 24, Ay3);
    }
}
#endif
#if defined(__aarch64__)
#include <arm_neon.h>
static void pown_n4(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 8) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vrndnq_f64(vmulq_f64(t3_0h, i0)), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vrndnq_f64(vmulq_f64(t5_0h, i0)), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            Ax0 = t6_0;
            Ay0 = t7_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vrndnq_f64(vmulq_f64(t3_1h, i1)), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vrndnq_f64(vmulq_f64(t5_1h, i1)), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            Ax1 = t6_1;
            Ay1 = t7_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vrndnq_f64(vmulq_f64(t3_2h, i2)), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vrndnq_f64(vmulq_f64(t5_2h, i2)), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            Ax2 = t6_2;
            Ay2 = t7_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vrndnq_f64(vmulq_f64(t3_3h, i3)), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vrndnq_f64(vmulq_f64(t5_3h, i3)), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            Ax3 = t6_3;
            Ay3 = t7_3;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
    }
}
static void pown_n8(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 16) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        float64x2_t Ax4 = vld1q_f64(Ax + g + 8), Ay4 = vld1q_f64(Ay + g + 8);
        const float64x2_t m4 = vld1q_f64(Md + g + 8), i4 = vld1q_f64(IM + g + 8); const uint64x2_t e4 = vld1q_u64((const uint64_t *)E + g + 8);
        float64x2_t Ax5 = vld1q_f64(Ax + g + 10), Ay5 = vld1q_f64(Ay + g + 10);
        const float64x2_t m5 = vld1q_f64(Md + g + 10), i5 = vld1q_f64(IM + g + 10); const uint64x2_t e5 = vld1q_u64((const uint64_t *)E + g + 10);
        float64x2_t Ax6 = vld1q_f64(Ax + g + 12), Ay6 = vld1q_f64(Ay + g + 12);
        const float64x2_t m6 = vld1q_f64(Md + g + 12), i6 = vld1q_f64(IM + g + 12); const uint64x2_t e6 = vld1q_u64((const uint64_t *)E + g + 12);
        float64x2_t Ax7 = vld1q_f64(Ax + g + 14), Ay7 = vld1q_f64(Ay + g + 14);
        const float64x2_t m7 = vld1q_f64(Md + g + 14), i7 = vld1q_f64(IM + g + 14); const uint64x2_t e7 = vld1q_u64((const uint64_t *)E + g + 14);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vrndnq_f64(vmulq_f64(t3_0h, i0)), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vrndnq_f64(vmulq_f64(t5_0h, i0)), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            Ax0 = t6_0;
            Ay0 = t7_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vrndnq_f64(vmulq_f64(t3_1h, i1)), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vrndnq_f64(vmulq_f64(t5_1h, i1)), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            Ax1 = t6_1;
            Ay1 = t7_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vrndnq_f64(vmulq_f64(t3_2h, i2)), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vrndnq_f64(vmulq_f64(t5_2h, i2)), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            Ax2 = t6_2;
            Ay2 = t7_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vrndnq_f64(vmulq_f64(t3_3h, i3)), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vrndnq_f64(vmulq_f64(t5_3h, i3)), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            Ax3 = t6_3;
            Ay3 = t7_3;
            const uint64x2_t k4 = vtstq_u64(e4, bt);
            const float64x2_t t1_4 = vaddq_f64(Ax4, Ay4);
            const float64x2_t t2_4 = vsubq_f64(Ax4, Ay4);
            const float64x2_t t3_4h = vmulq_f64(t1_4, t2_4), t3_4l = vfmsq_f64(t3_4h, t1_4, t2_4);     // l = h - a b
            const float64x2_t t3_4 = vsubq_f64(vfmsq_f64(t3_4h, vrndnq_f64(vmulq_f64(t3_4h, i4)), m4), t3_4l);
            const float64x2_t t4_4 = vaddq_f64(Ax4, Ax4);
            const float64x2_t t5_4h = vmulq_f64(t4_4, Ay4), t5_4l = vfmsq_f64(t5_4h, t4_4, Ay4);     // l = h - a b
            const float64x2_t t5_4 = vsubq_f64(vfmsq_f64(t5_4h, vrndnq_f64(vmulq_f64(t5_4h, i4)), m4), t5_4l);
            const float64x2_t t6_4 = vbslq_f64(k4, vnegq_f64(vfmaq_f64(t5_4, two, t3_4)), t3_4);
            const float64x2_t t7_4 = vbslq_f64(k4, vfmsq_f64(t3_4, two, t5_4), t5_4);
            Ax4 = t6_4;
            Ay4 = t7_4;
            const uint64x2_t k5 = vtstq_u64(e5, bt);
            const float64x2_t t1_5 = vaddq_f64(Ax5, Ay5);
            const float64x2_t t2_5 = vsubq_f64(Ax5, Ay5);
            const float64x2_t t3_5h = vmulq_f64(t1_5, t2_5), t3_5l = vfmsq_f64(t3_5h, t1_5, t2_5);     // l = h - a b
            const float64x2_t t3_5 = vsubq_f64(vfmsq_f64(t3_5h, vrndnq_f64(vmulq_f64(t3_5h, i5)), m5), t3_5l);
            const float64x2_t t4_5 = vaddq_f64(Ax5, Ax5);
            const float64x2_t t5_5h = vmulq_f64(t4_5, Ay5), t5_5l = vfmsq_f64(t5_5h, t4_5, Ay5);     // l = h - a b
            const float64x2_t t5_5 = vsubq_f64(vfmsq_f64(t5_5h, vrndnq_f64(vmulq_f64(t5_5h, i5)), m5), t5_5l);
            const float64x2_t t6_5 = vbslq_f64(k5, vnegq_f64(vfmaq_f64(t5_5, two, t3_5)), t3_5);
            const float64x2_t t7_5 = vbslq_f64(k5, vfmsq_f64(t3_5, two, t5_5), t5_5);
            Ax5 = t6_5;
            Ay5 = t7_5;
            const uint64x2_t k6 = vtstq_u64(e6, bt);
            const float64x2_t t1_6 = vaddq_f64(Ax6, Ay6);
            const float64x2_t t2_6 = vsubq_f64(Ax6, Ay6);
            const float64x2_t t3_6h = vmulq_f64(t1_6, t2_6), t3_6l = vfmsq_f64(t3_6h, t1_6, t2_6);     // l = h - a b
            const float64x2_t t3_6 = vsubq_f64(vfmsq_f64(t3_6h, vrndnq_f64(vmulq_f64(t3_6h, i6)), m6), t3_6l);
            const float64x2_t t4_6 = vaddq_f64(Ax6, Ax6);
            const float64x2_t t5_6h = vmulq_f64(t4_6, Ay6), t5_6l = vfmsq_f64(t5_6h, t4_6, Ay6);     // l = h - a b
            const float64x2_t t5_6 = vsubq_f64(vfmsq_f64(t5_6h, vrndnq_f64(vmulq_f64(t5_6h, i6)), m6), t5_6l);
            const float64x2_t t6_6 = vbslq_f64(k6, vnegq_f64(vfmaq_f64(t5_6, two, t3_6)), t3_6);
            const float64x2_t t7_6 = vbslq_f64(k6, vfmsq_f64(t3_6, two, t5_6), t5_6);
            Ax6 = t6_6;
            Ay6 = t7_6;
            const uint64x2_t k7 = vtstq_u64(e7, bt);
            const float64x2_t t1_7 = vaddq_f64(Ax7, Ay7);
            const float64x2_t t2_7 = vsubq_f64(Ax7, Ay7);
            const float64x2_t t3_7h = vmulq_f64(t1_7, t2_7), t3_7l = vfmsq_f64(t3_7h, t1_7, t2_7);     // l = h - a b
            const float64x2_t t3_7 = vsubq_f64(vfmsq_f64(t3_7h, vrndnq_f64(vmulq_f64(t3_7h, i7)), m7), t3_7l);
            const float64x2_t t4_7 = vaddq_f64(Ax7, Ax7);
            const float64x2_t t5_7h = vmulq_f64(t4_7, Ay7), t5_7l = vfmsq_f64(t5_7h, t4_7, Ay7);     // l = h - a b
            const float64x2_t t5_7 = vsubq_f64(vfmsq_f64(t5_7h, vrndnq_f64(vmulq_f64(t5_7h, i7)), m7), t5_7l);
            const float64x2_t t6_7 = vbslq_f64(k7, vnegq_f64(vfmaq_f64(t5_7, two, t3_7)), t3_7);
            const float64x2_t t7_7 = vbslq_f64(k7, vfmsq_f64(t3_7, two, t5_7), t5_7);
            Ax7 = t6_7;
            Ay7 = t7_7;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
        vst1q_f64(Ax + g + 8, Ax4); vst1q_f64(Ay + g + 8, Ay4);
        vst1q_f64(Ax + g + 10, Ax5); vst1q_f64(Ay + g + 10, Ay5);
        vst1q_f64(Ax + g + 12, Ax6); vst1q_f64(Ay + g + 12, Ay6);
        vst1q_f64(Ax + g + 14, Ax7); vst1q_f64(Ay + g + 14, Ay7);
    }
}
static void pown_g4(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 8) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vsubq_f64(vfmaq_f64(magic, t3_0h, i0), magic), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vsubq_f64(vfmaq_f64(magic, t5_0h, i0), magic), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            Ax0 = t6_0;
            Ay0 = t7_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vsubq_f64(vfmaq_f64(magic, t3_1h, i1), magic), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vsubq_f64(vfmaq_f64(magic, t5_1h, i1), magic), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            Ax1 = t6_1;
            Ay1 = t7_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vsubq_f64(vfmaq_f64(magic, t3_2h, i2), magic), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vsubq_f64(vfmaq_f64(magic, t5_2h, i2), magic), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            Ax2 = t6_2;
            Ay2 = t7_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vsubq_f64(vfmaq_f64(magic, t3_3h, i3), magic), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vsubq_f64(vfmaq_f64(magic, t5_3h, i3), magic), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            Ax3 = t6_3;
            Ay3 = t7_3;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
    }
}
static void pown_g8(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 16) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        float64x2_t Ax4 = vld1q_f64(Ax + g + 8), Ay4 = vld1q_f64(Ay + g + 8);
        const float64x2_t m4 = vld1q_f64(Md + g + 8), i4 = vld1q_f64(IM + g + 8); const uint64x2_t e4 = vld1q_u64((const uint64_t *)E + g + 8);
        float64x2_t Ax5 = vld1q_f64(Ax + g + 10), Ay5 = vld1q_f64(Ay + g + 10);
        const float64x2_t m5 = vld1q_f64(Md + g + 10), i5 = vld1q_f64(IM + g + 10); const uint64x2_t e5 = vld1q_u64((const uint64_t *)E + g + 10);
        float64x2_t Ax6 = vld1q_f64(Ax + g + 12), Ay6 = vld1q_f64(Ay + g + 12);
        const float64x2_t m6 = vld1q_f64(Md + g + 12), i6 = vld1q_f64(IM + g + 12); const uint64x2_t e6 = vld1q_u64((const uint64_t *)E + g + 12);
        float64x2_t Ax7 = vld1q_f64(Ax + g + 14), Ay7 = vld1q_f64(Ay + g + 14);
        const float64x2_t m7 = vld1q_f64(Md + g + 14), i7 = vld1q_f64(IM + g + 14); const uint64x2_t e7 = vld1q_u64((const uint64_t *)E + g + 14);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vsubq_f64(vfmaq_f64(magic, t3_0h, i0), magic), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vsubq_f64(vfmaq_f64(magic, t5_0h, i0), magic), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            Ax0 = t6_0;
            Ay0 = t7_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vsubq_f64(vfmaq_f64(magic, t3_1h, i1), magic), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vsubq_f64(vfmaq_f64(magic, t5_1h, i1), magic), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            Ax1 = t6_1;
            Ay1 = t7_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vsubq_f64(vfmaq_f64(magic, t3_2h, i2), magic), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vsubq_f64(vfmaq_f64(magic, t5_2h, i2), magic), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            Ax2 = t6_2;
            Ay2 = t7_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vsubq_f64(vfmaq_f64(magic, t3_3h, i3), magic), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vsubq_f64(vfmaq_f64(magic, t5_3h, i3), magic), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            Ax3 = t6_3;
            Ay3 = t7_3;
            const uint64x2_t k4 = vtstq_u64(e4, bt);
            const float64x2_t t1_4 = vaddq_f64(Ax4, Ay4);
            const float64x2_t t2_4 = vsubq_f64(Ax4, Ay4);
            const float64x2_t t3_4h = vmulq_f64(t1_4, t2_4), t3_4l = vfmsq_f64(t3_4h, t1_4, t2_4);     // l = h - a b
            const float64x2_t t3_4 = vsubq_f64(vfmsq_f64(t3_4h, vsubq_f64(vfmaq_f64(magic, t3_4h, i4), magic), m4), t3_4l);
            const float64x2_t t4_4 = vaddq_f64(Ax4, Ax4);
            const float64x2_t t5_4h = vmulq_f64(t4_4, Ay4), t5_4l = vfmsq_f64(t5_4h, t4_4, Ay4);     // l = h - a b
            const float64x2_t t5_4 = vsubq_f64(vfmsq_f64(t5_4h, vsubq_f64(vfmaq_f64(magic, t5_4h, i4), magic), m4), t5_4l);
            const float64x2_t t6_4 = vbslq_f64(k4, vnegq_f64(vfmaq_f64(t5_4, two, t3_4)), t3_4);
            const float64x2_t t7_4 = vbslq_f64(k4, vfmsq_f64(t3_4, two, t5_4), t5_4);
            Ax4 = t6_4;
            Ay4 = t7_4;
            const uint64x2_t k5 = vtstq_u64(e5, bt);
            const float64x2_t t1_5 = vaddq_f64(Ax5, Ay5);
            const float64x2_t t2_5 = vsubq_f64(Ax5, Ay5);
            const float64x2_t t3_5h = vmulq_f64(t1_5, t2_5), t3_5l = vfmsq_f64(t3_5h, t1_5, t2_5);     // l = h - a b
            const float64x2_t t3_5 = vsubq_f64(vfmsq_f64(t3_5h, vsubq_f64(vfmaq_f64(magic, t3_5h, i5), magic), m5), t3_5l);
            const float64x2_t t4_5 = vaddq_f64(Ax5, Ax5);
            const float64x2_t t5_5h = vmulq_f64(t4_5, Ay5), t5_5l = vfmsq_f64(t5_5h, t4_5, Ay5);     // l = h - a b
            const float64x2_t t5_5 = vsubq_f64(vfmsq_f64(t5_5h, vsubq_f64(vfmaq_f64(magic, t5_5h, i5), magic), m5), t5_5l);
            const float64x2_t t6_5 = vbslq_f64(k5, vnegq_f64(vfmaq_f64(t5_5, two, t3_5)), t3_5);
            const float64x2_t t7_5 = vbslq_f64(k5, vfmsq_f64(t3_5, two, t5_5), t5_5);
            Ax5 = t6_5;
            Ay5 = t7_5;
            const uint64x2_t k6 = vtstq_u64(e6, bt);
            const float64x2_t t1_6 = vaddq_f64(Ax6, Ay6);
            const float64x2_t t2_6 = vsubq_f64(Ax6, Ay6);
            const float64x2_t t3_6h = vmulq_f64(t1_6, t2_6), t3_6l = vfmsq_f64(t3_6h, t1_6, t2_6);     // l = h - a b
            const float64x2_t t3_6 = vsubq_f64(vfmsq_f64(t3_6h, vsubq_f64(vfmaq_f64(magic, t3_6h, i6), magic), m6), t3_6l);
            const float64x2_t t4_6 = vaddq_f64(Ax6, Ax6);
            const float64x2_t t5_6h = vmulq_f64(t4_6, Ay6), t5_6l = vfmsq_f64(t5_6h, t4_6, Ay6);     // l = h - a b
            const float64x2_t t5_6 = vsubq_f64(vfmsq_f64(t5_6h, vsubq_f64(vfmaq_f64(magic, t5_6h, i6), magic), m6), t5_6l);
            const float64x2_t t6_6 = vbslq_f64(k6, vnegq_f64(vfmaq_f64(t5_6, two, t3_6)), t3_6);
            const float64x2_t t7_6 = vbslq_f64(k6, vfmsq_f64(t3_6, two, t5_6), t5_6);
            Ax6 = t6_6;
            Ay6 = t7_6;
            const uint64x2_t k7 = vtstq_u64(e7, bt);
            const float64x2_t t1_7 = vaddq_f64(Ax7, Ay7);
            const float64x2_t t2_7 = vsubq_f64(Ax7, Ay7);
            const float64x2_t t3_7h = vmulq_f64(t1_7, t2_7), t3_7l = vfmsq_f64(t3_7h, t1_7, t2_7);     // l = h - a b
            const float64x2_t t3_7 = vsubq_f64(vfmsq_f64(t3_7h, vsubq_f64(vfmaq_f64(magic, t3_7h, i7), magic), m7), t3_7l);
            const float64x2_t t4_7 = vaddq_f64(Ax7, Ax7);
            const float64x2_t t5_7h = vmulq_f64(t4_7, Ay7), t5_7l = vfmsq_f64(t5_7h, t4_7, Ay7);     // l = h - a b
            const float64x2_t t5_7 = vsubq_f64(vfmsq_f64(t5_7h, vsubq_f64(vfmaq_f64(magic, t5_7h, i7), magic), m7), t5_7l);
            const float64x2_t t6_7 = vbslq_f64(k7, vnegq_f64(vfmaq_f64(t5_7, two, t3_7)), t3_7);
            const float64x2_t t7_7 = vbslq_f64(k7, vfmsq_f64(t3_7, two, t5_7), t5_7);
            Ax7 = t6_7;
            Ay7 = t7_7;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
        vst1q_f64(Ax + g + 8, Ax4); vst1q_f64(Ay + g + 8, Ay4);
        vst1q_f64(Ax + g + 10, Ax5); vst1q_f64(Ay + g + 10, Ay5);
        vst1q_f64(Ax + g + 12, Ax6); vst1q_f64(Ay + g + 12, Ay6);
        vst1q_f64(Ax + g + 14, Ax7); vst1q_f64(Ay + g + 14, Ay7);
    }
}
static void poww_n4(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 8) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vrndnq_f64(vmulq_f64(t3_0h, i0)), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vrndnq_f64(vmulq_f64(t5_0h, i0)), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vfmsq_f64(t6_0, vrndnq_f64(vmulq_f64(t6_0, i0)), m0);
            const float64x2_t t8_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            const float64x2_t t9_0 = vfmsq_f64(t8_0, vrndnq_f64(vmulq_f64(t8_0, i0)), m0);
            Ax0 = t7_0;
            Ay0 = t9_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vrndnq_f64(vmulq_f64(t3_1h, i1)), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vrndnq_f64(vmulq_f64(t5_1h, i1)), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vfmsq_f64(t6_1, vrndnq_f64(vmulq_f64(t6_1, i1)), m1);
            const float64x2_t t8_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            const float64x2_t t9_1 = vfmsq_f64(t8_1, vrndnq_f64(vmulq_f64(t8_1, i1)), m1);
            Ax1 = t7_1;
            Ay1 = t9_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vrndnq_f64(vmulq_f64(t3_2h, i2)), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vrndnq_f64(vmulq_f64(t5_2h, i2)), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vfmsq_f64(t6_2, vrndnq_f64(vmulq_f64(t6_2, i2)), m2);
            const float64x2_t t8_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            const float64x2_t t9_2 = vfmsq_f64(t8_2, vrndnq_f64(vmulq_f64(t8_2, i2)), m2);
            Ax2 = t7_2;
            Ay2 = t9_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vrndnq_f64(vmulq_f64(t3_3h, i3)), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vrndnq_f64(vmulq_f64(t5_3h, i3)), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vfmsq_f64(t6_3, vrndnq_f64(vmulq_f64(t6_3, i3)), m3);
            const float64x2_t t8_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            const float64x2_t t9_3 = vfmsq_f64(t8_3, vrndnq_f64(vmulq_f64(t8_3, i3)), m3);
            Ax3 = t7_3;
            Ay3 = t9_3;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
    }
}
static void poww_n8(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 16) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        float64x2_t Ax4 = vld1q_f64(Ax + g + 8), Ay4 = vld1q_f64(Ay + g + 8);
        const float64x2_t m4 = vld1q_f64(Md + g + 8), i4 = vld1q_f64(IM + g + 8); const uint64x2_t e4 = vld1q_u64((const uint64_t *)E + g + 8);
        float64x2_t Ax5 = vld1q_f64(Ax + g + 10), Ay5 = vld1q_f64(Ay + g + 10);
        const float64x2_t m5 = vld1q_f64(Md + g + 10), i5 = vld1q_f64(IM + g + 10); const uint64x2_t e5 = vld1q_u64((const uint64_t *)E + g + 10);
        float64x2_t Ax6 = vld1q_f64(Ax + g + 12), Ay6 = vld1q_f64(Ay + g + 12);
        const float64x2_t m6 = vld1q_f64(Md + g + 12), i6 = vld1q_f64(IM + g + 12); const uint64x2_t e6 = vld1q_u64((const uint64_t *)E + g + 12);
        float64x2_t Ax7 = vld1q_f64(Ax + g + 14), Ay7 = vld1q_f64(Ay + g + 14);
        const float64x2_t m7 = vld1q_f64(Md + g + 14), i7 = vld1q_f64(IM + g + 14); const uint64x2_t e7 = vld1q_u64((const uint64_t *)E + g + 14);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vrndnq_f64(vmulq_f64(t3_0h, i0)), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vrndnq_f64(vmulq_f64(t5_0h, i0)), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vfmsq_f64(t6_0, vrndnq_f64(vmulq_f64(t6_0, i0)), m0);
            const float64x2_t t8_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            const float64x2_t t9_0 = vfmsq_f64(t8_0, vrndnq_f64(vmulq_f64(t8_0, i0)), m0);
            Ax0 = t7_0;
            Ay0 = t9_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vrndnq_f64(vmulq_f64(t3_1h, i1)), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vrndnq_f64(vmulq_f64(t5_1h, i1)), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vfmsq_f64(t6_1, vrndnq_f64(vmulq_f64(t6_1, i1)), m1);
            const float64x2_t t8_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            const float64x2_t t9_1 = vfmsq_f64(t8_1, vrndnq_f64(vmulq_f64(t8_1, i1)), m1);
            Ax1 = t7_1;
            Ay1 = t9_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vrndnq_f64(vmulq_f64(t3_2h, i2)), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vrndnq_f64(vmulq_f64(t5_2h, i2)), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vfmsq_f64(t6_2, vrndnq_f64(vmulq_f64(t6_2, i2)), m2);
            const float64x2_t t8_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            const float64x2_t t9_2 = vfmsq_f64(t8_2, vrndnq_f64(vmulq_f64(t8_2, i2)), m2);
            Ax2 = t7_2;
            Ay2 = t9_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vrndnq_f64(vmulq_f64(t3_3h, i3)), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vrndnq_f64(vmulq_f64(t5_3h, i3)), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vfmsq_f64(t6_3, vrndnq_f64(vmulq_f64(t6_3, i3)), m3);
            const float64x2_t t8_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            const float64x2_t t9_3 = vfmsq_f64(t8_3, vrndnq_f64(vmulq_f64(t8_3, i3)), m3);
            Ax3 = t7_3;
            Ay3 = t9_3;
            const uint64x2_t k4 = vtstq_u64(e4, bt);
            const float64x2_t t1_4 = vaddq_f64(Ax4, Ay4);
            const float64x2_t t2_4 = vsubq_f64(Ax4, Ay4);
            const float64x2_t t3_4h = vmulq_f64(t1_4, t2_4), t3_4l = vfmsq_f64(t3_4h, t1_4, t2_4);     // l = h - a b
            const float64x2_t t3_4 = vsubq_f64(vfmsq_f64(t3_4h, vrndnq_f64(vmulq_f64(t3_4h, i4)), m4), t3_4l);
            const float64x2_t t4_4 = vaddq_f64(Ax4, Ax4);
            const float64x2_t t5_4h = vmulq_f64(t4_4, Ay4), t5_4l = vfmsq_f64(t5_4h, t4_4, Ay4);     // l = h - a b
            const float64x2_t t5_4 = vsubq_f64(vfmsq_f64(t5_4h, vrndnq_f64(vmulq_f64(t5_4h, i4)), m4), t5_4l);
            const float64x2_t t6_4 = vbslq_f64(k4, vnegq_f64(vfmaq_f64(t5_4, two, t3_4)), t3_4);
            const float64x2_t t7_4 = vfmsq_f64(t6_4, vrndnq_f64(vmulq_f64(t6_4, i4)), m4);
            const float64x2_t t8_4 = vbslq_f64(k4, vfmsq_f64(t3_4, two, t5_4), t5_4);
            const float64x2_t t9_4 = vfmsq_f64(t8_4, vrndnq_f64(vmulq_f64(t8_4, i4)), m4);
            Ax4 = t7_4;
            Ay4 = t9_4;
            const uint64x2_t k5 = vtstq_u64(e5, bt);
            const float64x2_t t1_5 = vaddq_f64(Ax5, Ay5);
            const float64x2_t t2_5 = vsubq_f64(Ax5, Ay5);
            const float64x2_t t3_5h = vmulq_f64(t1_5, t2_5), t3_5l = vfmsq_f64(t3_5h, t1_5, t2_5);     // l = h - a b
            const float64x2_t t3_5 = vsubq_f64(vfmsq_f64(t3_5h, vrndnq_f64(vmulq_f64(t3_5h, i5)), m5), t3_5l);
            const float64x2_t t4_5 = vaddq_f64(Ax5, Ax5);
            const float64x2_t t5_5h = vmulq_f64(t4_5, Ay5), t5_5l = vfmsq_f64(t5_5h, t4_5, Ay5);     // l = h - a b
            const float64x2_t t5_5 = vsubq_f64(vfmsq_f64(t5_5h, vrndnq_f64(vmulq_f64(t5_5h, i5)), m5), t5_5l);
            const float64x2_t t6_5 = vbslq_f64(k5, vnegq_f64(vfmaq_f64(t5_5, two, t3_5)), t3_5);
            const float64x2_t t7_5 = vfmsq_f64(t6_5, vrndnq_f64(vmulq_f64(t6_5, i5)), m5);
            const float64x2_t t8_5 = vbslq_f64(k5, vfmsq_f64(t3_5, two, t5_5), t5_5);
            const float64x2_t t9_5 = vfmsq_f64(t8_5, vrndnq_f64(vmulq_f64(t8_5, i5)), m5);
            Ax5 = t7_5;
            Ay5 = t9_5;
            const uint64x2_t k6 = vtstq_u64(e6, bt);
            const float64x2_t t1_6 = vaddq_f64(Ax6, Ay6);
            const float64x2_t t2_6 = vsubq_f64(Ax6, Ay6);
            const float64x2_t t3_6h = vmulq_f64(t1_6, t2_6), t3_6l = vfmsq_f64(t3_6h, t1_6, t2_6);     // l = h - a b
            const float64x2_t t3_6 = vsubq_f64(vfmsq_f64(t3_6h, vrndnq_f64(vmulq_f64(t3_6h, i6)), m6), t3_6l);
            const float64x2_t t4_6 = vaddq_f64(Ax6, Ax6);
            const float64x2_t t5_6h = vmulq_f64(t4_6, Ay6), t5_6l = vfmsq_f64(t5_6h, t4_6, Ay6);     // l = h - a b
            const float64x2_t t5_6 = vsubq_f64(vfmsq_f64(t5_6h, vrndnq_f64(vmulq_f64(t5_6h, i6)), m6), t5_6l);
            const float64x2_t t6_6 = vbslq_f64(k6, vnegq_f64(vfmaq_f64(t5_6, two, t3_6)), t3_6);
            const float64x2_t t7_6 = vfmsq_f64(t6_6, vrndnq_f64(vmulq_f64(t6_6, i6)), m6);
            const float64x2_t t8_6 = vbslq_f64(k6, vfmsq_f64(t3_6, two, t5_6), t5_6);
            const float64x2_t t9_6 = vfmsq_f64(t8_6, vrndnq_f64(vmulq_f64(t8_6, i6)), m6);
            Ax6 = t7_6;
            Ay6 = t9_6;
            const uint64x2_t k7 = vtstq_u64(e7, bt);
            const float64x2_t t1_7 = vaddq_f64(Ax7, Ay7);
            const float64x2_t t2_7 = vsubq_f64(Ax7, Ay7);
            const float64x2_t t3_7h = vmulq_f64(t1_7, t2_7), t3_7l = vfmsq_f64(t3_7h, t1_7, t2_7);     // l = h - a b
            const float64x2_t t3_7 = vsubq_f64(vfmsq_f64(t3_7h, vrndnq_f64(vmulq_f64(t3_7h, i7)), m7), t3_7l);
            const float64x2_t t4_7 = vaddq_f64(Ax7, Ax7);
            const float64x2_t t5_7h = vmulq_f64(t4_7, Ay7), t5_7l = vfmsq_f64(t5_7h, t4_7, Ay7);     // l = h - a b
            const float64x2_t t5_7 = vsubq_f64(vfmsq_f64(t5_7h, vrndnq_f64(vmulq_f64(t5_7h, i7)), m7), t5_7l);
            const float64x2_t t6_7 = vbslq_f64(k7, vnegq_f64(vfmaq_f64(t5_7, two, t3_7)), t3_7);
            const float64x2_t t7_7 = vfmsq_f64(t6_7, vrndnq_f64(vmulq_f64(t6_7, i7)), m7);
            const float64x2_t t8_7 = vbslq_f64(k7, vfmsq_f64(t3_7, two, t5_7), t5_7);
            const float64x2_t t9_7 = vfmsq_f64(t8_7, vrndnq_f64(vmulq_f64(t8_7, i7)), m7);
            Ax7 = t7_7;
            Ay7 = t9_7;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
        vst1q_f64(Ax + g + 8, Ax4); vst1q_f64(Ay + g + 8, Ay4);
        vst1q_f64(Ax + g + 10, Ax5); vst1q_f64(Ay + g + 10, Ay5);
        vst1q_f64(Ax + g + 12, Ax6); vst1q_f64(Ay + g + 12, Ay6);
        vst1q_f64(Ax + g + 14, Ax7); vst1q_f64(Ay + g + 14, Ay7);
    }
}
static void poww_g4(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 8) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vsubq_f64(vfmaq_f64(magic, t3_0h, i0), magic), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vsubq_f64(vfmaq_f64(magic, t5_0h, i0), magic), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vfmsq_f64(t6_0, vsubq_f64(vfmaq_f64(magic, t6_0, i0), magic), m0);
            const float64x2_t t8_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            const float64x2_t t9_0 = vfmsq_f64(t8_0, vsubq_f64(vfmaq_f64(magic, t8_0, i0), magic), m0);
            Ax0 = t7_0;
            Ay0 = t9_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vsubq_f64(vfmaq_f64(magic, t3_1h, i1), magic), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vsubq_f64(vfmaq_f64(magic, t5_1h, i1), magic), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vfmsq_f64(t6_1, vsubq_f64(vfmaq_f64(magic, t6_1, i1), magic), m1);
            const float64x2_t t8_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            const float64x2_t t9_1 = vfmsq_f64(t8_1, vsubq_f64(vfmaq_f64(magic, t8_1, i1), magic), m1);
            Ax1 = t7_1;
            Ay1 = t9_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vsubq_f64(vfmaq_f64(magic, t3_2h, i2), magic), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vsubq_f64(vfmaq_f64(magic, t5_2h, i2), magic), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vfmsq_f64(t6_2, vsubq_f64(vfmaq_f64(magic, t6_2, i2), magic), m2);
            const float64x2_t t8_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            const float64x2_t t9_2 = vfmsq_f64(t8_2, vsubq_f64(vfmaq_f64(magic, t8_2, i2), magic), m2);
            Ax2 = t7_2;
            Ay2 = t9_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vsubq_f64(vfmaq_f64(magic, t3_3h, i3), magic), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vsubq_f64(vfmaq_f64(magic, t5_3h, i3), magic), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vfmsq_f64(t6_3, vsubq_f64(vfmaq_f64(magic, t6_3, i3), magic), m3);
            const float64x2_t t8_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            const float64x2_t t9_3 = vfmsq_f64(t8_3, vsubq_f64(vfmaq_f64(magic, t8_3, i3), magic), m3);
            Ax3 = t7_3;
            Ay3 = t9_3;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
    }
}
static void poww_g8(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){
    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64(6755399441055744.0); (void)magic;
    for (int g = 0; g < NL; g += 16) {
        float64x2_t Ax0 = vld1q_f64(Ax + g + 0), Ay0 = vld1q_f64(Ay + g + 0);
        const float64x2_t m0 = vld1q_f64(Md + g + 0), i0 = vld1q_f64(IM + g + 0); const uint64x2_t e0 = vld1q_u64((const uint64_t *)E + g + 0);
        float64x2_t Ax1 = vld1q_f64(Ax + g + 2), Ay1 = vld1q_f64(Ay + g + 2);
        const float64x2_t m1 = vld1q_f64(Md + g + 2), i1 = vld1q_f64(IM + g + 2); const uint64x2_t e1 = vld1q_u64((const uint64_t *)E + g + 2);
        float64x2_t Ax2 = vld1q_f64(Ax + g + 4), Ay2 = vld1q_f64(Ay + g + 4);
        const float64x2_t m2 = vld1q_f64(Md + g + 4), i2 = vld1q_f64(IM + g + 4); const uint64x2_t e2 = vld1q_u64((const uint64_t *)E + g + 4);
        float64x2_t Ax3 = vld1q_f64(Ax + g + 6), Ay3 = vld1q_f64(Ay + g + 6);
        const float64x2_t m3 = vld1q_f64(Md + g + 6), i3 = vld1q_f64(IM + g + 6); const uint64x2_t e3 = vld1q_u64((const uint64_t *)E + g + 6);
        float64x2_t Ax4 = vld1q_f64(Ax + g + 8), Ay4 = vld1q_f64(Ay + g + 8);
        const float64x2_t m4 = vld1q_f64(Md + g + 8), i4 = vld1q_f64(IM + g + 8); const uint64x2_t e4 = vld1q_u64((const uint64_t *)E + g + 8);
        float64x2_t Ax5 = vld1q_f64(Ax + g + 10), Ay5 = vld1q_f64(Ay + g + 10);
        const float64x2_t m5 = vld1q_f64(Md + g + 10), i5 = vld1q_f64(IM + g + 10); const uint64x2_t e5 = vld1q_u64((const uint64_t *)E + g + 10);
        float64x2_t Ax6 = vld1q_f64(Ax + g + 12), Ay6 = vld1q_f64(Ay + g + 12);
        const float64x2_t m6 = vld1q_f64(Md + g + 12), i6 = vld1q_f64(IM + g + 12); const uint64x2_t e6 = vld1q_u64((const uint64_t *)E + g + 12);
        float64x2_t Ax7 = vld1q_f64(Ax + g + 14), Ay7 = vld1q_f64(Ay + g + 14);
        const float64x2_t m7 = vld1q_f64(Md + g + 14), i7 = vld1q_f64(IM + g + 14); const uint64x2_t e7 = vld1q_u64((const uint64_t *)E + g + 14);
        for (int t = sh - 1; t >= 0; t--) {
            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);
            const uint64x2_t k0 = vtstq_u64(e0, bt);
            const float64x2_t t1_0 = vaddq_f64(Ax0, Ay0);
            const float64x2_t t2_0 = vsubq_f64(Ax0, Ay0);
            const float64x2_t t3_0h = vmulq_f64(t1_0, t2_0), t3_0l = vfmsq_f64(t3_0h, t1_0, t2_0);     // l = h - a b
            const float64x2_t t3_0 = vsubq_f64(vfmsq_f64(t3_0h, vsubq_f64(vfmaq_f64(magic, t3_0h, i0), magic), m0), t3_0l);
            const float64x2_t t4_0 = vaddq_f64(Ax0, Ax0);
            const float64x2_t t5_0h = vmulq_f64(t4_0, Ay0), t5_0l = vfmsq_f64(t5_0h, t4_0, Ay0);     // l = h - a b
            const float64x2_t t5_0 = vsubq_f64(vfmsq_f64(t5_0h, vsubq_f64(vfmaq_f64(magic, t5_0h, i0), magic), m0), t5_0l);
            const float64x2_t t6_0 = vbslq_f64(k0, vnegq_f64(vfmaq_f64(t5_0, two, t3_0)), t3_0);
            const float64x2_t t7_0 = vfmsq_f64(t6_0, vsubq_f64(vfmaq_f64(magic, t6_0, i0), magic), m0);
            const float64x2_t t8_0 = vbslq_f64(k0, vfmsq_f64(t3_0, two, t5_0), t5_0);
            const float64x2_t t9_0 = vfmsq_f64(t8_0, vsubq_f64(vfmaq_f64(magic, t8_0, i0), magic), m0);
            Ax0 = t7_0;
            Ay0 = t9_0;
            const uint64x2_t k1 = vtstq_u64(e1, bt);
            const float64x2_t t1_1 = vaddq_f64(Ax1, Ay1);
            const float64x2_t t2_1 = vsubq_f64(Ax1, Ay1);
            const float64x2_t t3_1h = vmulq_f64(t1_1, t2_1), t3_1l = vfmsq_f64(t3_1h, t1_1, t2_1);     // l = h - a b
            const float64x2_t t3_1 = vsubq_f64(vfmsq_f64(t3_1h, vsubq_f64(vfmaq_f64(magic, t3_1h, i1), magic), m1), t3_1l);
            const float64x2_t t4_1 = vaddq_f64(Ax1, Ax1);
            const float64x2_t t5_1h = vmulq_f64(t4_1, Ay1), t5_1l = vfmsq_f64(t5_1h, t4_1, Ay1);     // l = h - a b
            const float64x2_t t5_1 = vsubq_f64(vfmsq_f64(t5_1h, vsubq_f64(vfmaq_f64(magic, t5_1h, i1), magic), m1), t5_1l);
            const float64x2_t t6_1 = vbslq_f64(k1, vnegq_f64(vfmaq_f64(t5_1, two, t3_1)), t3_1);
            const float64x2_t t7_1 = vfmsq_f64(t6_1, vsubq_f64(vfmaq_f64(magic, t6_1, i1), magic), m1);
            const float64x2_t t8_1 = vbslq_f64(k1, vfmsq_f64(t3_1, two, t5_1), t5_1);
            const float64x2_t t9_1 = vfmsq_f64(t8_1, vsubq_f64(vfmaq_f64(magic, t8_1, i1), magic), m1);
            Ax1 = t7_1;
            Ay1 = t9_1;
            const uint64x2_t k2 = vtstq_u64(e2, bt);
            const float64x2_t t1_2 = vaddq_f64(Ax2, Ay2);
            const float64x2_t t2_2 = vsubq_f64(Ax2, Ay2);
            const float64x2_t t3_2h = vmulq_f64(t1_2, t2_2), t3_2l = vfmsq_f64(t3_2h, t1_2, t2_2);     // l = h - a b
            const float64x2_t t3_2 = vsubq_f64(vfmsq_f64(t3_2h, vsubq_f64(vfmaq_f64(magic, t3_2h, i2), magic), m2), t3_2l);
            const float64x2_t t4_2 = vaddq_f64(Ax2, Ax2);
            const float64x2_t t5_2h = vmulq_f64(t4_2, Ay2), t5_2l = vfmsq_f64(t5_2h, t4_2, Ay2);     // l = h - a b
            const float64x2_t t5_2 = vsubq_f64(vfmsq_f64(t5_2h, vsubq_f64(vfmaq_f64(magic, t5_2h, i2), magic), m2), t5_2l);
            const float64x2_t t6_2 = vbslq_f64(k2, vnegq_f64(vfmaq_f64(t5_2, two, t3_2)), t3_2);
            const float64x2_t t7_2 = vfmsq_f64(t6_2, vsubq_f64(vfmaq_f64(magic, t6_2, i2), magic), m2);
            const float64x2_t t8_2 = vbslq_f64(k2, vfmsq_f64(t3_2, two, t5_2), t5_2);
            const float64x2_t t9_2 = vfmsq_f64(t8_2, vsubq_f64(vfmaq_f64(magic, t8_2, i2), magic), m2);
            Ax2 = t7_2;
            Ay2 = t9_2;
            const uint64x2_t k3 = vtstq_u64(e3, bt);
            const float64x2_t t1_3 = vaddq_f64(Ax3, Ay3);
            const float64x2_t t2_3 = vsubq_f64(Ax3, Ay3);
            const float64x2_t t3_3h = vmulq_f64(t1_3, t2_3), t3_3l = vfmsq_f64(t3_3h, t1_3, t2_3);     // l = h - a b
            const float64x2_t t3_3 = vsubq_f64(vfmsq_f64(t3_3h, vsubq_f64(vfmaq_f64(magic, t3_3h, i3), magic), m3), t3_3l);
            const float64x2_t t4_3 = vaddq_f64(Ax3, Ax3);
            const float64x2_t t5_3h = vmulq_f64(t4_3, Ay3), t5_3l = vfmsq_f64(t5_3h, t4_3, Ay3);     // l = h - a b
            const float64x2_t t5_3 = vsubq_f64(vfmsq_f64(t5_3h, vsubq_f64(vfmaq_f64(magic, t5_3h, i3), magic), m3), t5_3l);
            const float64x2_t t6_3 = vbslq_f64(k3, vnegq_f64(vfmaq_f64(t5_3, two, t3_3)), t3_3);
            const float64x2_t t7_3 = vfmsq_f64(t6_3, vsubq_f64(vfmaq_f64(magic, t6_3, i3), magic), m3);
            const float64x2_t t8_3 = vbslq_f64(k3, vfmsq_f64(t3_3, two, t5_3), t5_3);
            const float64x2_t t9_3 = vfmsq_f64(t8_3, vsubq_f64(vfmaq_f64(magic, t8_3, i3), magic), m3);
            Ax3 = t7_3;
            Ay3 = t9_3;
            const uint64x2_t k4 = vtstq_u64(e4, bt);
            const float64x2_t t1_4 = vaddq_f64(Ax4, Ay4);
            const float64x2_t t2_4 = vsubq_f64(Ax4, Ay4);
            const float64x2_t t3_4h = vmulq_f64(t1_4, t2_4), t3_4l = vfmsq_f64(t3_4h, t1_4, t2_4);     // l = h - a b
            const float64x2_t t3_4 = vsubq_f64(vfmsq_f64(t3_4h, vsubq_f64(vfmaq_f64(magic, t3_4h, i4), magic), m4), t3_4l);
            const float64x2_t t4_4 = vaddq_f64(Ax4, Ax4);
            const float64x2_t t5_4h = vmulq_f64(t4_4, Ay4), t5_4l = vfmsq_f64(t5_4h, t4_4, Ay4);     // l = h - a b
            const float64x2_t t5_4 = vsubq_f64(vfmsq_f64(t5_4h, vsubq_f64(vfmaq_f64(magic, t5_4h, i4), magic), m4), t5_4l);
            const float64x2_t t6_4 = vbslq_f64(k4, vnegq_f64(vfmaq_f64(t5_4, two, t3_4)), t3_4);
            const float64x2_t t7_4 = vfmsq_f64(t6_4, vsubq_f64(vfmaq_f64(magic, t6_4, i4), magic), m4);
            const float64x2_t t8_4 = vbslq_f64(k4, vfmsq_f64(t3_4, two, t5_4), t5_4);
            const float64x2_t t9_4 = vfmsq_f64(t8_4, vsubq_f64(vfmaq_f64(magic, t8_4, i4), magic), m4);
            Ax4 = t7_4;
            Ay4 = t9_4;
            const uint64x2_t k5 = vtstq_u64(e5, bt);
            const float64x2_t t1_5 = vaddq_f64(Ax5, Ay5);
            const float64x2_t t2_5 = vsubq_f64(Ax5, Ay5);
            const float64x2_t t3_5h = vmulq_f64(t1_5, t2_5), t3_5l = vfmsq_f64(t3_5h, t1_5, t2_5);     // l = h - a b
            const float64x2_t t3_5 = vsubq_f64(vfmsq_f64(t3_5h, vsubq_f64(vfmaq_f64(magic, t3_5h, i5), magic), m5), t3_5l);
            const float64x2_t t4_5 = vaddq_f64(Ax5, Ax5);
            const float64x2_t t5_5h = vmulq_f64(t4_5, Ay5), t5_5l = vfmsq_f64(t5_5h, t4_5, Ay5);     // l = h - a b
            const float64x2_t t5_5 = vsubq_f64(vfmsq_f64(t5_5h, vsubq_f64(vfmaq_f64(magic, t5_5h, i5), magic), m5), t5_5l);
            const float64x2_t t6_5 = vbslq_f64(k5, vnegq_f64(vfmaq_f64(t5_5, two, t3_5)), t3_5);
            const float64x2_t t7_5 = vfmsq_f64(t6_5, vsubq_f64(vfmaq_f64(magic, t6_5, i5), magic), m5);
            const float64x2_t t8_5 = vbslq_f64(k5, vfmsq_f64(t3_5, two, t5_5), t5_5);
            const float64x2_t t9_5 = vfmsq_f64(t8_5, vsubq_f64(vfmaq_f64(magic, t8_5, i5), magic), m5);
            Ax5 = t7_5;
            Ay5 = t9_5;
            const uint64x2_t k6 = vtstq_u64(e6, bt);
            const float64x2_t t1_6 = vaddq_f64(Ax6, Ay6);
            const float64x2_t t2_6 = vsubq_f64(Ax6, Ay6);
            const float64x2_t t3_6h = vmulq_f64(t1_6, t2_6), t3_6l = vfmsq_f64(t3_6h, t1_6, t2_6);     // l = h - a b
            const float64x2_t t3_6 = vsubq_f64(vfmsq_f64(t3_6h, vsubq_f64(vfmaq_f64(magic, t3_6h, i6), magic), m6), t3_6l);
            const float64x2_t t4_6 = vaddq_f64(Ax6, Ax6);
            const float64x2_t t5_6h = vmulq_f64(t4_6, Ay6), t5_6l = vfmsq_f64(t5_6h, t4_6, Ay6);     // l = h - a b
            const float64x2_t t5_6 = vsubq_f64(vfmsq_f64(t5_6h, vsubq_f64(vfmaq_f64(magic, t5_6h, i6), magic), m6), t5_6l);
            const float64x2_t t6_6 = vbslq_f64(k6, vnegq_f64(vfmaq_f64(t5_6, two, t3_6)), t3_6);
            const float64x2_t t7_6 = vfmsq_f64(t6_6, vsubq_f64(vfmaq_f64(magic, t6_6, i6), magic), m6);
            const float64x2_t t8_6 = vbslq_f64(k6, vfmsq_f64(t3_6, two, t5_6), t5_6);
            const float64x2_t t9_6 = vfmsq_f64(t8_6, vsubq_f64(vfmaq_f64(magic, t8_6, i6), magic), m6);
            Ax6 = t7_6;
            Ay6 = t9_6;
            const uint64x2_t k7 = vtstq_u64(e7, bt);
            const float64x2_t t1_7 = vaddq_f64(Ax7, Ay7);
            const float64x2_t t2_7 = vsubq_f64(Ax7, Ay7);
            const float64x2_t t3_7h = vmulq_f64(t1_7, t2_7), t3_7l = vfmsq_f64(t3_7h, t1_7, t2_7);     // l = h - a b
            const float64x2_t t3_7 = vsubq_f64(vfmsq_f64(t3_7h, vsubq_f64(vfmaq_f64(magic, t3_7h, i7), magic), m7), t3_7l);
            const float64x2_t t4_7 = vaddq_f64(Ax7, Ax7);
            const float64x2_t t5_7h = vmulq_f64(t4_7, Ay7), t5_7l = vfmsq_f64(t5_7h, t4_7, Ay7);     // l = h - a b
            const float64x2_t t5_7 = vsubq_f64(vfmsq_f64(t5_7h, vsubq_f64(vfmaq_f64(magic, t5_7h, i7), magic), m7), t5_7l);
            const float64x2_t t6_7 = vbslq_f64(k7, vnegq_f64(vfmaq_f64(t5_7, two, t3_7)), t3_7);
            const float64x2_t t7_7 = vfmsq_f64(t6_7, vsubq_f64(vfmaq_f64(magic, t6_7, i7), magic), m7);
            const float64x2_t t8_7 = vbslq_f64(k7, vfmsq_f64(t3_7, two, t5_7), t5_7);
            const float64x2_t t9_7 = vfmsq_f64(t8_7, vsubq_f64(vfmaq_f64(magic, t8_7, i7), magic), m7);
            Ax7 = t7_7;
            Ay7 = t9_7;
        }
        vst1q_f64(Ax + g + 0, Ax0); vst1q_f64(Ay + g + 0, Ay0);
        vst1q_f64(Ax + g + 2, Ax1); vst1q_f64(Ay + g + 2, Ay1);
        vst1q_f64(Ax + g + 4, Ax2); vst1q_f64(Ay + g + 4, Ay2);
        vst1q_f64(Ax + g + 6, Ax3); vst1q_f64(Ay + g + 6, Ay3);
        vst1q_f64(Ax + g + 8, Ax4); vst1q_f64(Ay + g + 8, Ay4);
        vst1q_f64(Ax + g + 10, Ax5); vst1q_f64(Ay + g + 10, Ay5);
        vst1q_f64(Ax + g + 12, Ax6); vst1q_f64(Ay + g + 12, Ay6);
        vst1q_f64(Ax + g + 14, Ax7); vst1q_f64(Ay + g + 14, Ay7);
    }
}
#endif
