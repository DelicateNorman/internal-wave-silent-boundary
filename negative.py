"""Diagnostic checks of the strict counterexample test."""

import json
from verify import sign, disprove
from flint import arb

with open("trials.json") as f:
    c, p, n = json.load(f)
cases = [
    c,
    p,
    n,
    dict(n, N=32),
    dict(c, V=[["-80", "11"]]),
    dict(c, W=[["100", "0"]]),
    dict(c, A=[["2", "0"]]),
    dict(c, r="1"),
    dict(n, strip="2"),
    dict(c, r=0.125),
]
for z in cases:
    try:
        disprove(z)
    except ValueError:
        continue
    raise AssertionError("accepted a non-certificate")
print("Rejected controls:", len(cases))
# Exact shifts with K=d; the exact solution has zero nonconstant modes.
for d in ["1/7", "1", "2", "3"]:
    z = dict(N=512, A=[], r=0, d=d, V=[], W=[], strip="1/8")
    t, pos, dent, mid, rad = sign(z)
    assert t == 1 and pos and not dent and (mid - arb(d)).contains(0)
print("Exact shift controls passed: 4")
