"""Certify signs of the real welding constant and check the geometry."""

import json
from fractions import Fraction as Q
from flint import acb, arb, ctx


def rat(x):
    if type(x) not in (str, int):
        raise ValueError("rational expected")
    x = Q(x)
    return arb(x.numerator) / x.denominator


def complex_list(pairs):
    return [acb(rat(u), rat(v)) for u, v in pairs]


def poly(z, p):
    ans = acb(0)
    for c in reversed(p):
        ans = z * (c + ans)
    return ans


def magnitude(coeff, x):
    return sum((abs(c) * (j * x).exp() for j, c in enumerate(coeff, 1)), arb(0))


def geom(a, d, A):
    D = d
    p = arb(1)
    pp = arb(0)
    for j, c in enumerate(A, 1):
        u, v = (j * a).cos(), (j * a).sin()
        z = c.real * u + c.imag * v
        D += z
        p += j * (c.real * v - c.imag * u)
        pp += j * j * z
    return D, p, pp


def certificate(obj):
    ctx.prec = max(128, int(obj.get("bits", 128)))
    N = obj["N"]
    if type(N) is not int or N < 4:
        raise ValueError("bad grid")
    r, d, b = map(rat, (obj["r"], obj["d"], obj["strip"]))
    if not (0 <= r < 1 and b > 0):
        raise ValueError("invalid parameters")
    A, V, W = map(complex_list, (obj["A"], obj["V"], obj["W"]))
    Z = [w / acb(0, j) for j, w in enumerate(W, 1)]
    pi = arb.pi()
    L = d + sum(abs(c) * (j * b).cosh() for j, c in enumerate(A, 1))
    G = b + sum(abs(c) * (j * b).sinh() for j, c in enumerate(A, 1))
    M = 1 + sum(j * abs(c) * (j * b).cosh() for j, c in enumerate(A, 1))
    t = r * G.exp()
    if not t < 1:
        raise ValueError("strip may contain a pole")
    C = L - (1 - t).log() + magnitude(Z, G)
    B = 1 + magnitude(V, b) + M * (1 / (1 - t) + magnitude(W, G))
    I = acb(0, 1)
    u = energy = arb(0)
    positive = True
    dent = False
    for j in range(N):
        s = 2 * pi * j / N
        D, p, _ = geom(s, d, A)
        z = (I * (s - D)).exp()
        a = 1 - r * z.conjugate()
        u += D - (-I * a.log() + poly(z, Z)).real
        err = 1 + poly((-I * s).exp(), V) - p * (1 / a + poly(z, W))
        energy += abs(err) ** 2
        cell = s + arb(0, 1) * pi / N
        D, p, pp = geom(cell, d, A)
        if not (0 < D < pi and p > 0):
            raise ValueError("base angle or derivative")
        g = cell - D
        den = 1 + r * r - 2 * r * g.cos()
        if not den > 0:
            raise ValueError("unresolved denominator")
        P = (1 - r * r) / den
        hp = P * p
        hpp = P * (pp - 2 * r * p * p * g.sin() / den)
        ch = ((1 + r * r) * g.cos() - 2 * r) / den
        sh = P * g.sin()
        curv = cell.sin() * (ch * hp**2 + sh * hpp) - cell.cos() * sh * hp
        if not curv > 0:
            positive = False
        if curv < 0:
            dent = True
    tail = 2 / ((b * N).exp() - 1)
    delta = 1 + M * (1 + r) / (1 - r)
    rad = tail * C + (2 * (energy / N + tail * B**2)).sqrt() * delta
    mid = u / N + poly(acb(r), Z).real
    return mid, rad, positive, dent


def sign(obj):
    mid, rad, convex, dent = certificate(obj)
    if not (rad >= 0 and mid.is_finite() and rad.is_finite()):
        raise ValueError("unresolved enclosure")
    side = 1 if mid > rad else (-1 if mid < -rad else 0)
    return side, convex, dent, mid, rad


def disprove(obj):
    val, convex, _, mid, rad = sign(obj)
    if val != -1 or not convex:
        raise ValueError("need both positive curvature and negative real part")
    print("Negative sign at positive curvature", mid, rad)


def reference():
    with open("trials.json") as f:
        data = json.load(f)
    if len(data) != 3:
        raise ValueError("three examples required")
    for obj, goal in zip(data, [(1, True, False), (1, False, True), (-1, False, True)]):
        res = sign(obj)
        if res[:3] != goal:
            raise ArithmeticError(res)
        print(obj["label"], res)
    for obj, r in zip(data[1:], ["4/5", "91/100"]):
        if not (
            Q(obj["r"]) == Q(r) and Q(obj["d"]) == Q("9/100") and len(obj["A"]) == 2
        ):
            raise ValueError("wrong family")
        if [[Q(x) for x in pair] for pair in obj["A"]] != [[0, 0], [Q(-2, 25), 0]]:
            raise ValueError("wrong polynomial")


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 1:
        reference()
    else:
        with open(sys.argv[1]) as f:
            disprove(json.load(f))
