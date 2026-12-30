#!/usr/bin/env python3
"""kgen: a very small language for the inner loops of the pi program (first version, 29 Dec 2026).

A kernel is a few lines that say what happens to one prime; kgen then
  1. checks the sizes: every value is tracked as  |v| <= bm * m + ba  (m the prime) and every modular multiplication
     must keep its quotient below 2^47.5, the size up to which the rounding step is known to be right
     (ERROR_BOUNDS.md). A kernel that breaks this is refused, or repaired with an extra reduction if repair=True;
  2. writes the loop for many primes at a time, in one of three forms:
       c       portable C, the same shape as the hand-written loops (the compiler vectorises it);
       avx512  explicit 512-bit instructions, four vectors (32 primes) kept in registers, same rounding as c;
       fused   as avx512, but the quotient is rounded inside one fused multiply-add (one instruction fewer per
               multiplication; now and then it picks the other of two valid remainders, so the sums are
               equal modulo p but not bit for bit);
       neon    the Mac's instruction set: two primes per register, 4 or 8 registers side by side (n4, n8),
               and the same with fused rounding (g4, g8).
Usage:  python3 kgen.py > kgen_out.h
"""
import sys

QLIM = 2 ** 47.5
MAGIC = "6755399441055744.0"                       # 1.5 * 2^52: adding and subtracting it rounds to a whole number


class V:
    def __init__(self, name, bm, ba=0.0):
        self.name, self.bm, self.ba = name, bm, ba

    def at(self, m):
        return self.bm * m + self.ba


class Kernel:
    def __init__(self, name, mbits, mlow_bits=21, repair=False):
        self.name, self.mhi, self.mlo, self.repair = name, 2.0 ** mbits, 2.0 ** mlow_bits, repair
        self.ops, self.states, self.n, self.report = [], [], 0, []

    def _new(self, bm, ba=0.0):
        self.n += 1
        return V(f"t{self.n}", bm, ba)

    def state(self, name, bm):                     # a value carried round the loop, with the bound it must keep
        v = V(name, bm)
        self.states.append((v, bm))
        return v

    def add(self, a, b):
        r = self._new(a.bm + b.bm, a.ba + b.ba); self.ops.append(("add", r, a, b)); return r

    def sub(self, a, b):
        r = self._new(a.bm + b.bm, a.ba + b.ba); self.ops.append(("sub", r, a, b)); return r

    def red(self, a):
        q = max(a.at(self.mlo) / self.mlo, a.at(self.mhi) / self.mhi)
        assert q < 2 ** 51, "reduction of a value that is too large"
        r = self._new(0.5 + 2.0 ** -50 * q + 1e-9); self.ops.append(("red", r, a)); return r

    def mulmod(self, a, b):
        def q(a, b):
            return max(a.at(m) * b.at(m) / m for m in (self.mlo, self.mhi))
        if q(a, b) >= QLIM:
            if not self.repair:
                raise ValueError(f"{self.name}: quotient 2^{__import__('math').log2(q(a, b)):.2f} is above 2^47.5")
            a, b = (self.red(a), b) if a.at(self.mhi) >= b.at(self.mhi) else (a, self.red(b))
            if q(a, b) >= QLIM:
                a, b = self.red(a), self.red(b)
            self.report.append("a reduction was added before a multiplication")
            assert q(a, b) < QLIM
        qq = q(a, b)
        r = self._new(0.5 + 3 * 2.0 ** -53 * qq)
        self.ops.append(("mulmod", r, a, b)); self.report.append(f"mulmod quotient below 2^{__import__('math').log2(qq):.2f}")
        return r

    def sel_m2(self, x, sign, y):                  # where the exponent bit is set: -2x + sign*y, elsewhere x
        r = self._new(max(x.bm, 2 * x.bm + y.bm), max(x.ba, 2 * x.ba + y.ba)); self.ops.append(("sel_m2", r, x, sign, y)); return r

    def update(self, st, v):
        bound = next(b for s, b in self.states if s is st)
        if v.at(self.mhi) > bound * self.mhi * (1 + 1e-12):
            if not self.repair:
                raise ValueError(f"{self.name}: {st.name} would grow to {v.bm:.3f} m, above its bound {bound} m")
            v = self.red(v); self.report.append(f"a reduction was added to keep {st.name} in bounds")
        self.ops.append(("update", st, v))

    # ---- writing the loop --------------------------------------------------------------------------------
    def emit_c(self):
        o = [f"static void {self.name}_c(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){{",
             "    for (int t = sh - 1; t >= 0; t--) {", "        for (int v = 0; v < NL; v++) {",
             "            const int bit = (int)((E[v] >> t) & 1);"]
        nm = lambda x: f"{x.name}[v]" if any(x is s for s, _ in self.states) else x.name
        for op in self.ops:
            if op[0] == "add": o.append(f"            const double {op[1].name} = {nm(op[2])} + {nm(op[3])};")
            elif op[0] == "sub": o.append(f"            const double {op[1].name} = {nm(op[2])} - {nm(op[3])};")
            elif op[0] == "red": o.append(f"            const double {op[1].name} = red({nm(op[2])}, Md[v], IM[v]);")
            elif op[0] == "mulmod": o.append(f"            const double {op[1].name} = mm({nm(op[2])}, {nm(op[3])}, Md[v], IM[v]);")
            elif op[0] == "sel_m2": o.append(f"            const double {op[1].name} = bit ? FMA(-2.0, {nm(op[2])}, {'-' if op[3] < 0 else ''}{nm(op[4])}) : {nm(op[2])};")
        for op in self.ops:
            if op[0] == "update": o.append(f"            {op[1].name}[v] = {nm(op[2])};")
        o += ["        }", "    }", "}"]
        return "\n".join(o)

    def emit_avx512(self, fused, U=4):
        suf = "f" if fused else "v"
        o = [f"static void {self.name}_{suf}(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){{",
             f"    const __m512d two = _mm512_set1_pd(2.0), magic = _mm512_set1_pd({MAGIC}); (void)magic;",
             f"    for (int g = 0; g < NL; g += {8 * U}) {{"]
        for u in range(U):
            o.append(f"        __m512d Ax{u} = _mm512_loadu_pd(Ax + g + {8 * u}), Ay{u} = _mm512_loadu_pd(Ay + g + {8 * u});")
            o.append(f"        const __m512d m{u} = _mm512_loadu_pd(Md + g + {8 * u}), i{u} = _mm512_loadu_pd(IM + g + {8 * u}); const __m512i e{u} = _mm512_loadu_si512(E + g + {8 * u});")
        o.append("        for (int t = sh - 1; t >= 0; t--) {")
        o.append("            const __m512i bt = _mm512_set1_epi64((long long)((u64)1 << t));")
        for u in range(U):
            nm = lambda x: f"{x.name}{u}" if any(x is s for s, _ in self.states) else f"{x.name}_{u}"
            o.append(f"            const __mmask8 k{u} = _mm512_test_epi64_mask(e{u}, bt);")
            for op in self.ops:
                d = op[1]
                if op[0] == "add": o.append(f"            const __m512d {nm(d)} = _mm512_add_pd({nm(op[2])}, {nm(op[3])});")
                elif op[0] == "sub": o.append(f"            const __m512d {nm(d)} = _mm512_sub_pd({nm(op[2])}, {nm(op[3])});")
                elif op[0] == "red":
                    a = nm(op[2])
                    if fused: o.append(f"            const __m512d {nm(d)}q = _mm512_sub_pd(_mm512_fmadd_pd({a}, i{u}, magic), magic);")
                    else: o.append(f"            const __m512d {nm(d)}q = _mm512_roundscale_pd(_mm512_mul_pd({a}, i{u}), _MM_FROUND_CUR_DIRECTION);")
                    o.append(f"            const __m512d {nm(d)} = _mm512_fnmadd_pd({nm(d)}q, m{u}, {a});")
                elif op[0] == "mulmod":
                    a, b = nm(op[2]), nm(op[3])
                    o.append(f"            const __m512d {nm(d)}h = _mm512_mul_pd({a}, {b}), {nm(d)}l = _mm512_fmsub_pd({a}, {b}, {nm(d)}h);")
                    if fused: o.append(f"            const __m512d {nm(d)}q = _mm512_sub_pd(_mm512_fmadd_pd({nm(d)}h, i{u}, magic), magic);")
                    else: o.append(f"            const __m512d {nm(d)}q = _mm512_roundscale_pd(_mm512_mul_pd({nm(d)}h, i{u}), _MM_FROUND_CUR_DIRECTION);")
                    o.append(f"            const __m512d {nm(d)} = _mm512_add_pd(_mm512_fnmadd_pd({nm(d)}q, m{u}, {nm(d)}h), {nm(d)}l);")
                elif op[0] == "sel_m2":
                    f = "_mm512_mask_fnmsub_pd" if op[3] < 0 else "_mm512_mask_fnmadd_pd"
                    o.append(f"            const __m512d {nm(d)} = {f}({nm(op[2])}, k{u}, two, {nm(op[4])});")
            for op in self.ops:
                if op[0] == "update": o.append(f"            {op[1].name}{u} = {nm(op[2])};")
        o.append("        }")
        for u in range(U):
            o.append(f"        _mm512_storeu_pd(Ax + g + {8 * u}, Ax{u}); _mm512_storeu_pd(Ay + g + {8 * u}, Ay{u});")
        o += ["    }", "}"]
        return "\n".join(o)


    def emit_neon(self, fused, U):
        """The Mac's instruction set (NEON): two primes per register, U registers side by side."""
        suf = ("g" if fused else "n") + str(U)
        o = [f"static void {self.name}_{suf}(double *restrict Ax, double *restrict Ay, const double *restrict Md, const double *restrict IM, const u64 *restrict E, int sh){{",
             f"    const float64x2_t two = vdupq_n_f64(2.0), magic = vdupq_n_f64({MAGIC}); (void)magic;",
             f"    for (int g = 0; g < NL; g += {2 * U}) {{"]
        for u in range(U):
            o.append(f"        float64x2_t Ax{u} = vld1q_f64(Ax + g + {2 * u}), Ay{u} = vld1q_f64(Ay + g + {2 * u});")
            o.append(f"        const float64x2_t m{u} = vld1q_f64(Md + g + {2 * u}), i{u} = vld1q_f64(IM + g + {2 * u}); const uint64x2_t e{u} = vld1q_u64((const uint64_t *)E + g + {2 * u});")
        o.append("        for (int t = sh - 1; t >= 0; t--) {")
        o.append("            const uint64x2_t bt = vdupq_n_u64((uint64_t)1 << t);")
        for u in range(U):
            nm = lambda x: f"{x.name}{u}" if any(x is s for s, _ in self.states) else f"{x.name}_{u}"
            rnd = (lambda x, i: f"vsubq_f64(vfmaq_f64(magic, {x}, {i}), magic)") if fused else (lambda x, i: f"vrndnq_f64(vmulq_f64({x}, {i}))")
            o.append(f"            const uint64x2_t k{u} = vtstq_u64(e{u}, bt);")
            for op in self.ops:
                d = op[1]
                if op[0] == "add": o.append(f"            const float64x2_t {nm(d)} = vaddq_f64({nm(op[2])}, {nm(op[3])});")
                elif op[0] == "sub": o.append(f"            const float64x2_t {nm(d)} = vsubq_f64({nm(op[2])}, {nm(op[3])});")
                elif op[0] == "red":
                    a = nm(op[2])
                    o.append(f"            const float64x2_t {nm(d)} = vfmsq_f64({a}, {rnd(a, f'i{u}')}, m{u});")
                elif op[0] == "mulmod":
                    a, b = nm(op[2]), nm(op[3])
                    o.append(f"            const float64x2_t {nm(d)}h = vmulq_f64({a}, {b}), {nm(d)}l = vfmsq_f64({nm(d)}h, {a}, {b});     // l = h - a b")
                    o.append(f"            const float64x2_t {nm(d)} = vsubq_f64(vfmsq_f64({nm(d)}h, {rnd(nm(d) + 'h', f'i{u}')}, m{u}), {nm(d)}l);")
                elif op[0] == "sel_m2":
                    x, y = nm(op[2]), nm(op[4])
                    lin = f"vnegq_f64(vfmaq_f64({y}, two, {x}))" if op[3] < 0 else f"vfmsq_f64({y}, two, {x})"
                    o.append(f"            const float64x2_t {nm(d)} = vbslq_f64(k{u}, {lin}, {x});")
            for op in self.ops:
                if op[0] == "update": o.append(f"            {op[1].name}{u} = {nm(op[2])};")
        o.append("        }")
        for u in range(U):
            o.append(f"        vst1q_f64(Ax + g + {2 * u}, Ax{u}); vst1q_f64(Ay + g + {2 * u}, Ay{u});")
        o += ["    }", "}"]
        return "\n".join(o)


def power(name, mbits, repair, keep=1.71):
    """E = beta^e: square, and multiply by beta = -2 + i where the exponent's bit is set."""
    k = Kernel(name, mbits, repair=repair)
    Ax, Ay = k.state("Ax", keep), k.state("Ay", keep)
    P = k.mulmod(k.add(Ax, Ay), k.sub(Ax, Ay))                 # real part of the square
    Q = k.mulmod(k.add(Ax, Ax), Ay)                            # imaginary part
    k.update(Ax, k.sel_m2(P, -1, Q))                           # times beta: -2P - Q
    k.update(Ay, k.sel_m2(Q, +1, P))                           #             P - 2Q
    return k


if __name__ == "__main__":
    out = ["// written by kgen.py: do not edit"]
    notes = []; x86, arm, plain = [], [], []
    try:
        power("pow47_strict", 47, repair=False)
        notes.append("power loop, primes up to 2^47, as written: accepted (unexpected)")
    except ValueError as err:
        notes.append(f"power loop, primes up to 2^47, as written: REFUSED ({err})")
    import math
    lo, hi = 40.0, 47.0                                        # the largest prime size for which the plain loop is safe
    for _ in range(40):
        mid = (lo + hi) / 2
        try:
            power("probe", mid, repair=False); lo = mid
        except ValueError:
            hi = mid
    notes.append(f"the plain power loop is safe for primes below 2^{lo:.2f}")
    for name, mbits, repair, keep in (("pown", 43.9, False, 1.71), ("poww", 47, True, 0.57)):
        k = power(name, mbits, repair, keep)
        notes.append(f"{name} (primes below 2^{mbits}): " + "; ".join(sorted(set(k.report))) + f"; {sum(1 for o in k.ops if o[0] == 'mulmod')} multiplications and {sum(1 for o in k.ops if o[0] == 'red')} reductions per step")
        plain.append(k.emit_c()); x86 += [k.emit_avx512(False), k.emit_avx512(True)]
        arm += [k.emit_neon(False, 4), k.emit_neon(False, 8), k.emit_neon(True, 4), k.emit_neon(True, 8)]
    out += plain + ["#if defined(__AVX512F__)", "#include <immintrin.h>"] + x86 + ["#endif", "#if defined(__aarch64__)", "#include <arm_neon.h>"] + arm + ["#endif"]
    print("\n".join(out))
    for x in notes:
        print("kgen:", x, file=sys.stderr)
