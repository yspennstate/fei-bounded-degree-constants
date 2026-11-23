"""Table 1: R_d for 2 <= d <= 10 (J = {1,...,d}, c = c0), the bound d - 1 + 1/ln 2 from (1), and the right side
of (3). The table prints every entry rounded up in the fourth decimal; this script checks each printed entry
against its own computation: for R_d, that the printed value is at or above the certified upper bound and within
one unit of the last digit, and that the profile lower bound agrees with the upper bound to within TOL; for the
other two rows, that it is the 40-digit value rounded up."""
import mpmath as mp

from certify import bounds, dec, gap

TOL = 1e-26
PRINTED_R = [2.6852, 3.2943, 3.7110, 4.0345, 4.3020, 4.5319, 4.7346, 4.9167, 5.0826]
PRINTED_KMS = [2.4427, 3.4427, 4.4427, 5.4427, 6.4427, 7.4427, 8.4427, 9.4427, 10.4427]
PRINTED_CLOSED = [6.1191, 5.9601, 6.1191, 6.3323, 6.5487, 6.7553, 6.9491, 7.1300, 7.2989]


def up4(x):
    return mp.ceil(x * 10 ** 4) / 10 ** 4


ok = True
print(" d  certified R_d <=  primal R_d >=   gap      printed  d-1+1/ln2  printed  (3)     printed")
for i, d in enumerate(range(2, 11)):
    ub, lb = bounds(list(range(1, d + 1)), "c0")
    kms = up4(d - 1 + 1 / mp.log(2))
    closed = up4(2 * mp.log(d / mp.log(d), 2) + 2 + 2 / (mp.e * mp.log(2)))
    g = gap(ub, lb)
    good = (ub <= PRINTED_R[i] < ub + mp.mpf("1e-4") and g < TOL
            and abs(kms - mp.mpf(str(PRINTED_KMS[i]))) < mp.mpf("1e-9")
            and abs(closed - mp.mpf(str(PRINTED_CLOSED[i]))) < mp.mpf("1e-9"))
    ok &= good
    print("%2d  %s  %s  %.1e  %.4f  %9.4f  %7.4f  %7.4f  %7.4f  %s"
          % (d, dec(ub, 12, True), dec(lb, 12, False), g, PRINTED_R[i], float(kms), PRINTED_KMS[i],
             float(closed), PRINTED_CLOSED[i], "ok" if good else "MISMATCH"))
print("all entries agree" if ok else "MISMATCH FOUND")
raise SystemExit(0 if ok else 1)
