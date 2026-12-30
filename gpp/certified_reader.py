"""Certified digit reading in the complex base beta = -n + i (digits 0 .. n*n).

Given a point x of the plane modulo Z[i] and a rigorous error radius eps, find the leading digits that
EVERY point within eps of x has in EVERY one of its expansions.

Idea. Let F be the set of all 0.d1 d2 d3 ... (the fractional parts). A point y has an expansion that starts
with the integer part n0 and the digits d1..dj exactly when  beta^j * y - nj  lies in F, where
nj = beta*n(j-1) + dj.  F lies in the disk of centre cF = (n*n/2)/(beta-1) and radius rho = (n*n/2)/(|beta|-1).
So an expansion of a point of the ball can only pass through Gaussian integers nj with
    | beta^j * x - nj - cF |  <=  rho + |beta|^j * eps.
We follow all such chains with exact rational arithmetic. Wrong chains die after a few steps; the digits that
all surviving chains share are certain. Nothing is rounded, so there is no "spoiled tail".
"""
from fractions import Fraction
from math import isqrt

def _consts(n):
    N = n * n + 1                                   # |beta|^2
    s_lo = Fraction(isqrt(N * 10**24), 10**12)      # lower bound of sqrt(N)
    s_up = s_lo + Fraction(1, 10**12)               # upper bound of sqrt(N)
    rho_up = Fraction(n * n, 2) / (s_lo - 1)        # upper bound of the radius of F
    # centre (n*n/2)/(beta-1), beta-1 = -(n+1) + i
    den = (n + 1) ** 2 + 1
    cx, cy = Fraction(-n * n * (n + 1), 2 * den), Fraction(-n * n, 2 * den)
    return N, s_up, rho_up, cx, cy

def certified_digits(x, y, eps, n=2, max_depth=400, stop_radius=Fraction(1, 2)):
    """x, y: Fractions (the point, any representative modulo Z[i]); eps: Fraction, error radius.
    Returns (digits, alive, depth): the certified leading digits (a list), the number of chains alive at the
    end, and the depth reached. Raises ValueError if no chain survives (then eps was too small)."""
    N, s_up, rho_up, cx, cy = _consts(n)
    x, y, eps = Fraction(x), Fraction(y), Fraction(eps)
    lim = rho_up + eps
    chains = []
    ax, ay = round(x - cx), round(y - cy)
    span = int(rho_up) + 2
    for a in range(ax - span, ax + span + 1):
        for b in range(ay - span, ay + span + 1):
            ux, uy = x - a, y - b
            if (ux - cx) ** 2 + (uy - cy) ** 2 <= lim * lim:
                chains.append((ux, uy, ()))
    depth, r = 0, eps
    while chains and depth < max_depth:
        r_next = eps * Fraction(N) ** ((depth + 1) // 2) * (s_up if (depth + 1) % 2 else 1)
        if r_next > stop_radius:
            break
        lim = rho_up + r_next
        lim2 = lim * lim
        new = []
        for ux, uy, ds in chains:
            bx, by = -n * ux - uy, ux - n * uy          # beta * u
            for dgt in range(N):
                vx = bx - dgt
                if (vx - cx) ** 2 + (by - cy) ** 2 <= lim2:
                    new.append((vx, by, ds + (dgt,)))
        chains, depth, r = new, depth + 1, r_next
    if not chains:
        raise ValueError("no expansion is consistent with this point and error radius")
    first = chains[0][2]
    m = len(first)
    for _, _, ds in chains[1:]:
        j = 0
        while j < m and ds[j] == first[j]:
            j += 1
        m = j
    return list(first[:m]), len(chains), depth
