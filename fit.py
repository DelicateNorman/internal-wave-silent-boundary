"""Construct candidate boundary decompositions by Fourier projection. Float only."""

import json
import numpy as np
from fractions import Fraction


def solve(name, r, d, c, s, n=28, m=144, grid=1024):
    mesh = 4096
    a = 2 * np.pi * np.arange(mesh) / mesh
    g = a - d
    gp = np.ones(mesh)
    for j, (x, y) in enumerate(zip(c, s), 1):
        g -= x * np.cos(j * a) + y * np.sin(j * a)
        gp += j * (x * np.sin(j * a) - y * np.cos(j * a))
    idx = np.arange(1, n + 1)
    base = gp / (1 - r * np.exp(-1j * g))
    B = np.exp(1j * np.outer(idx, g)) * gp
    fourier = lambda y: np.fft.fft(y, axis=-1) / mesh
    W = np.linalg.lstsq(fourier(B)[:, idx].T, -fourier(base)[idx], rcond=1e-13)[0]
    V = fourier(base + W @ B)[-np.arange(1, m + 1)]
    enc = lambda z: str(Fraction(float(z)).limit_denominator(10**10))
    pair = lambda z: [enc(z.real), enc(z.imag)]
    R = lambda z: str(Fraction(str(z)).limit_denominator(10**8))
    return dict(
        label=name,
        r=R(r),
        d=R(d),
        A=[[R(x), R(y)] for x, y in zip(c, s)],
        V=list(map(pair, V)),
        W=list(map(pair, W)),
        N=grid,
        strip="1/32",
    )


if __name__ == "__main__":
    cases = [
        solve("convex", 0.03, 1.05, [0.05, -0.04], [0.035, 0.04], 16, 32, 512),
        solve("positive", 0.8, 0.09, [0, -0.08], [0, 0], 20, 120, 1024),
        solve("negative", 0.91, 0.09, [0, -0.08], [0, 0], 20, 300, 2048),
    ]
    with open("trials.json", "w") as f:
        json.dump(cases, f, indent=1)
        f.write("\n")
