"""Check on all 65,536 Boolean functions of 4 variables: Lemma 2.1, inequality (2), the first inequality of
Lemma 2.2 with J = {1, ..., deg f}, Theorem 2.3 (H <= R_d I) and Corollary 2.5 (odd, even and balanced even
functions against R_{J,c}). Floating point; a consistency check, not a proof."""
import math
import numpy as np
from scipy.optimize import minimize

n = 4
N = 1 << n
LN2 = math.log(2)
C0 = 2 - 1 / LN2
EPS = 1e-9
pts = np.array([[1 - 2 * ((x >> i) & 1) for i in range(n)] for x in range(N)])
masks = list(range(N))
size = [bin(S).count("1") for S in masks]
chi = np.array([[np.prod(pts[x][[i for i in range(n) if (S >> i) & 1]]) for S in masks] for x in range(N)])


def beta(j, J, t):
    K = sorted(J)[:-1]
    b = (math.log(1 / t[j]) - 1) if j in K else 0.0
    return b + sum(math.comb(j, k) * t[k] for k in K if k <= j)


def RJc(J, c):
    J = sorted(J)
    K = J[:-1]
    if not K:
        return 2 - c / J[0]

    def obj(u):
        t = {k: math.exp(u[i]) for i, k in enumerate(K)}
        return max(2 - c / j + 2 / (j * LN2) * beta(j, J, t) for j in J)
    best = min((minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-13, "maxiter": 20000})
                for x0 in ([-1.0 - 0.5 * i for i in range(len(K))], [-2.0] * len(K), [-0.5] * len(K))),
               key=lambda r: r.fun)
    return best.fun


R = {("all", d): RJc(range(1, d + 1), C0) for d in range(2, 5)}
R[("odd", 3)] = RJc([1, 3], 2)
R[("even", 4)] = RJc([2, 4], C0)
R[("baleven", 4)] = RJc([2, 4], 2)
R[("even", 2)] = RJc([2], C0)
R[("baleven", 2)] = RJc([2], 2)
for (cls, d), v in R.items():
    print("R (float) %-8s d=%d  %.6f" % (cls, d, float(v)))

viol = {"gran": 0, "eq2": 0, "lem22": 0, "thm": 0, "cor": 0}
worst = {}
for code in range(1 << N):
    f = np.array([1 - 2 * ((code >> x) & 1) for x in range(N)])
    fh = chi.T @ f / N
    w = fh ** 2
    I = sum(size[S] * w[S] for S in masks)
    if I < EPS:
        continue
    V = 1 - w[0]
    H = sum(-w[S] * math.log2(w[S]) for S in masks if w[S] > EPS)
    Hp = sum(-w[S] * math.log2(w[S]) for S in masks if S and w[S] > EPS)
    U = {S: sum(w[T] for T in masks if T & S == S) for S in masks}
    Bp = sum(w[S] * math.log2(U[S] / w[S]) for S in masks if S and w[S] > EPS)
    W = [sum(w[S] for S in masks if size[S] == k) for k in range(n + 1)]
    d = max(k for k in range(n + 1) if W[k] > EPS)
    if Hp > 2 * (I - V) + 2 * Bp + EPS:
        viol["gran"] += 1
    if H > 2 * I - C0 * V + 2 * Bp + EPS:
        viol["eq2"] += 1
    if d >= 2:
        J = list(range(1, d + 1))
        mid = sum(W[k] * math.log2(sum(math.comb(j, k) * W[j] for j in J if j >= k) / W[k]) for k in J[:-1] if W[k] > EPS)
        if Bp > mid + EPS:
            viol["lem22"] += 1
        if H > R[("all", d)] * I + 1e-7:
            viol["thm"] += 1
        worst[("all", d)] = max(worst.get(("all", d), 0), H / I)
    odd = all(W[k] < EPS for k in range(0, n + 1, 2))
    even = all(W[k] < EPS for k in range(1, n + 1, 2))
    cls = None
    if odd and d >= 2:
        cls = ("odd", 3)
    elif even and d >= 2:
        cls = ("baleven" if w[0] < EPS else "even", 4 if d > 2 else 2)
    if cls:
        worst[cls] = max(worst.get(cls, 0), H / I)
        if H > R[cls] * I + 1e-7:
            viol["cor"] += 1
print("violations: " + ", ".join("%s %d" % kv for kv in viol.items()))
for (cls, d), v in sorted(worst.items()):
    print("max H/I    %-8s d=%d  %.6f   (R %.6f)" % (cls, d, float(v), float(R[(cls, d)])))
raise SystemExit(1 if any(viol.values()) else 0)
