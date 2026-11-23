"""Interval certificates for the constants R_{J,c} of the paper.

For a finite set J of levels with d = max J and K = J - {d}, Lemma 2.2 and the proof of Theorem 2.3 give, for every
choice of multipliers t_k > 0 (k in K),

    H[f] / I[f] <= R_{J,c}(t) = max_{j in J} ( A_j + B_j * beta_j(t) ),
    beta_j(t) = (ln(1/t_j) - 1) 1{j in K} + sum_{k in K, k <= j} C(j,k) t_k,

with A_j = 2 - c/j and B_j = 2/(j ln 2). Any positive t gives a valid bound, so the bound is rigorous once the
maximum is evaluated in outward-rounded interval arithmetic at a fixed rational t.

solve() finds t by equalising the active terms: for a target value lam it chooses t_j in increasing j so that
term j equals lam (beta_j decreases in t_j on (0, 1] and later terms increase in t_j, so the smallest admissible
t_j is optimal and the greedy pass decides feasibility), and bisects on lam. certify() rounds t to 30-digit
decimals and evaluates every term in mpmath.iv at 60 digits; the upper endpoint of the maximum is the bound.

primal() evaluates, in the same arithmetic, the ratio rho(W) = (2I - cV + 2L(W))/I of the level profile
W_d = 1, W_k = t_k/(1 - t_k) sum_{j>k} C(j,k) W_j. Since rho(W) <= R_{J,c}(t') for every t', this is a rigorous
lower bound on R_{J,c} = inf_t R_{J,c}(t). A profile is a list of weights, not a Boolean function.
"""
import math
from fractions import Fraction

import mpmath as mp
from mpmath import iv

mp.mp.dps = 40
iv.dps = 60
LN2 = mp.log(2)
LN2_IV = iv.log(2)


def greedy(J, K, A, B, lam):
    t = {}
    for j in J:
        s = sum(math.comb(j, k) * t[k] for k in K if k < j)
        if j in K:
            R = (lam - A[j]) / B[j] - s  # need ln(1/t) - 1 + t = R
            if R < 0:
                return None
            if R == 0:
                t[j] = mp.mpf(1)
                continue
            lo, hi = mp.mpf(-200), mp.mpf(0)  # bisection on log t
            for _ in range(150):
                mid = (lo + hi) / 2
                if -mid - 1 + mp.e ** mid > R:
                    lo = mid
                else:
                    hi = mid
            t[j] = mp.e ** hi
        elif s > (lam - A[j]) / B[j]:
            return None
    return t


def solve(J, K, A, B, lo, hi):
    for _ in range(110):
        mid = (lo + hi) / 2
        if greedy(J, K, A, B, mid) is None:
            lo = mid
        else:
            hi = mid
    return hi, greedy(J, K, A, B, hi)


def certify(J, K, A_iv, B_iv, t):
    """Rigorous upper bound on R_{J,c}(t) at t rounded to 30 digits; returns (bound, rounded t)."""
    ti = {k: iv.mpf(mp.nstr(v, 30)) for k, v in t.items()}
    ub = None
    for j in J:
        b = (iv.log(1 / ti[j]) - 1) if j in K else iv.mpf(0)
        for k in K:
            if k <= j:
                b += math.comb(j, k) * ti[k]
        val = A_iv[j] + B_iv[j] * b
        ub = val.b if ub is None else max(ub, val.b)
    return ub, ti


def primal(J, K, ti, c_iv):
    """rho(W) of the recurrence profile, as an interval (needs every t_k < 1)."""
    W = {J[-1]: iv.mpf(1)}
    for k in reversed(J[:-1]):
        W[k] = ti[k] / (1 - ti[k]) * sum((math.comb(j, k) * W[j] for j in J if j > k), iv.mpf(0))
    L = iv.mpf(0)
    for k in K:
        S = sum((math.comb(j, k) * W[j] for j in J if j >= k), iv.mpf(0))
        L += W[k] * iv.log(S / W[k]) / LN2_IV
    I = sum((j * W[j] for j in J), iv.mpf(0))
    V = sum((W[j] for j in J), iv.mpf(0))
    return (2 * I - c_iv * V + 2 * L) / I


def dec(x, places, up):
    """Decimal string of the interval endpoint x with `places` digits after the point, rounded up (up=True) or
    down, so that the printed number is itself an upper (lower) bound. The conversion is exact."""
    sign, man, exp, _ = x._mpi_[1] if up else x._mpi_[0]
    v = Fraction(int(man)) * Fraction(2) ** int(exp) * (-1 if sign else 1)
    n = math.ceil(v * 10 ** places) if up else math.floor(v * 10 ** places)
    s = str(abs(n)).rjust(places + 1, "0")
    return ("-" if n < 0 else "") + s[:-places] + "." + s[-places:]


def gap(ub, lb):
    """Upper end of the interval ub - lb, as a float (for printing and for the tolerance check)."""
    with mp.workprec(400):
        return float(mp.mpf((ub - lb)._mpi_[1]))


def bounds(J, c_name):
    """Certified upper bound and primal lower bound of R_{J,c}, c = c0 = 2 - 1/ln 2 or c = 2."""
    K = J[:-1]
    c = mp.mpf(2) if c_name == "2" else 2 - 1 / LN2
    c_iv = iv.mpf(2) if c_name == "2" else 2 - 1 / LN2_IV
    A = {j: 2 - c / j for j in J}
    B = {j: 2 / (j * LN2) for j in J}
    lam, t = solve(J, K, A, B, mp.mpf(0), mp.mpf(30))
    A_iv = {j: 2 - c_iv / j for j in J}
    B_iv = {j: 2 / (j * LN2_IV) for j in J}
    ub, ti = certify(J, K, A_iv, B_iv, t)
    return ub, primal(J, K, ti, c_iv).a
