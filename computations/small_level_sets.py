"""Interval certificates for the small level sets that occur at four variables (odd: J = {1,3}, c = 2; even:
J = {2,4}, c = c0; balanced even: J = {2,4}, c = 2), to compare with the floating-point values of four_variables.py."""

from certify import bounds, dec

for J, c in (([1, 3], "2"), ([2, 4], "c0"), ([2, 4], "2")):
    ub, lb = bounds(J, c)
    print("J=%s c=%s  upper %s  lower %s" % (J, c, dec(ub, 25, True), dec(lb, 25, False)))
