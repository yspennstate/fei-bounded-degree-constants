"""Table 2: for each class, R_{J,c} at the last degree below 2 + 4/ln 2 (certified upper bound) and at the next
admissible degree (profile lower bound). Checks the printed values, that the two degrees straddle 2 + 4/ln 2, and
that at both degrees the upper and lower bounds agree to within TOL."""
import mpmath as mp

from certify import LN2_IV, bounds, dec, gap

TOL = 1e-26
CAP = 2 + 4 / LN2_IV
ROWS = [("all f", lambda d: list(range(1, d + 1)), "c0", 41, 7.731784, 42, 7.783666),
        ("odd f", lambda d: list(range(1, d + 1, 2)), "2", 53, 7.714173, 55, 7.802434),
        ("even f", lambda d: list(range(2, d + 1, 2)), "c0", 50, 7.752504, 52, 7.844396),
        ("balanced even f", lambda d: list(range(2, d + 1, 2)), "2", 54, 7.712496, 56, 7.800255)]
ok = True
print("2 + 4/ln 2 = %s" % dec(CAP.a, 10, False))
for name, levels, c, d1, up, d2, low in ROWS:
    ub1, lb1 = bounds(levels(d1), c)
    ub2, lb2 = bounds(levels(d2), c)
    g1, g2 = gap(ub1, lb1), gap(ub2, lb2)
    good = (ub1 <= up < ub1 + mp.mpf("1e-6") and ub1 < CAP.a and low <= lb2 < low + mp.mpf("1e-6") and lb2 > CAP.b
            and g1 < TOL and g2 < TOL)
    ok &= good
    print("%-16s d=%2d  R <= %s (printed %.6f, gap %.1e)   d=%2d  R >= %s (printed %.6f, gap %.1e)  %s"
          % (name, d1, dec(ub1, 10, True), up, g1, d2, dec(lb2, 10, False), low, g2, "ok" if good else "MISMATCH"))
print("all rows agree" if ok else "MISMATCH FOUND")
raise SystemExit(0 if ok else 1)
