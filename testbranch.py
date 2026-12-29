"""Numerical exploration of the nonconvex branch, not a proof."""

import numpy as np
from scipy.optimize import brentq


def trial(eps, N=192, mesh=4096):
    j = np.arange(mesh)
    s = 2 * np.pi * j / mesh
    u = 1 - 8 * np.cos(2 * s) / 9
    g = s - eps * u
    n = np.arange(1, N + 1)
    # Enforce integral of exp(ik*g) against density = r^k.
    # Using all modes up to 1.5 N gives a rectangular system.
    k = np.arange(1, N * 3 // 2 + 1)
    a = np.fft.fft(np.exp(1j * np.outer(k, g)), axis=1) / mesh
    mat = a[:, n]
    inv = np.linalg.pinv(mat, rcond=1e-11)

    def ev(r):
        h = g - 2 * np.angle(1 - r * np.exp(1j * g))
        w = np.zeros(mesh, dtype=complex)
        w[0] = 1
        w[n] = inv @ (r**k - a[:, 0])
        p = np.fft.fft(w)
        return np.mean((s - h) * p), p, h, w[n]

    r = brentq(lambda r: ev(r)[0].real, 0.78, 0.93)
    K, p, h, b = ev(r)
    residual = max(abs(np.mean(np.exp(1j * m * h) * p)) for m in range(1, 33))
    return r, K, residual, b


if __name__ == "__main__":
    for eps in [0.003, 0.01, 0.03, 0.05, 0.1]:
        r, K, err, _ = trial(eps)
        print(eps, r, K, 4 * np.exp(K.imag), err)


def original_kernel(eps=0.05, N=192):
    # Direct quadrature at interior probes; split at all four characteristic feet.
    from scipy.integrate import quad_vec
    from scipy.optimize import brentq

    r, K, residual, b = trial(eps, N)
    n = np.arange(1, N + 1)

    def h(s):
        g = s - eps * (1 - 8 * np.cos(2 * s) / 9)
        return g - 2 * np.angle(1 - r * np.exp(1j * g))

    def p(s):
        return 1 + b @ np.exp(-1j * n * s)

    errors = []
    for angle in [0.3, 0.77, 1.32, 1.8, 2.5]:
        X = np.cos(angle)
        Y = (np.cos(h(angle)) + np.cos(h(-angle))) / 2
        Q = np.arccos(Y)
        cuts = [angle, 2 * np.pi - angle]
        for t in (Q, 2 * np.pi - Q):
            t = h(0) + (t - h(0)) % (2 * np.pi)
            cuts.append(brentq(lambda s: h(s) - t, 0, 2 * np.pi, xtol=1e-15))

        def f(s):
            A = (X - np.cos(s)) * (Y - np.cos(h(s)))
            return p(s) * (np.log(abs(A)) + 1j * np.pi * (A < 0))

        integral = quad_vec(f, 0, 2 * np.pi, points=cuts, epsabs=2e-8, epsrel=2e-10)[
            0
        ] / (2 * np.pi)
        errors.append(abs(integral + np.log(4) + K.imag))
    return errors


if __name__ == "__main__":
    errors = original_kernel()
    print("Direct logarithm quadrature: five interior probes", max(errors))
    assert max(errors) < 1e-7
