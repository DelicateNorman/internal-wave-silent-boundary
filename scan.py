"""Explore asymmetric deformations approaching loss of curvature. Float only."""

import numpy as np


def scan(total=360, seed=84316):
    rng = np.random.default_rng(seed)
    s = np.arange(1024) * (2 * np.pi / 1024)
    j = np.arange(1, 9)[:, None]
    E = np.exp(1j * j * s)

    def fourier(t):
        return np.fft.fft(t, axis=-1) / len(s)

    def feasible(d, p, q):
        return (
            min(p) > 0
            and 0 < min(d)
            and max(d) < np.pi
            and np.min(
                np.sin(s) * (np.cos(s - d) * p * p + np.sin(s - d) * q)
                - np.cos(s) * np.sin(s - d) * p
            )
            > 0
        )

    def approx(d, m):
        ix = np.arange(1, m + 1)
        B = fourier(np.exp(1j * np.outer(ix, s - d)))
        v = np.linalg.lstsq(B[:, ix].T, fourier(d)[ix], rcond=1.0e-12)[0]
        return d.mean() - v @ B[:, 0]

    results = []
    for k in range(total):
        t = np.exp(rng.uniform(np.log(0.06), np.log(2.6)))
        a = (rng.normal(size=8) + 1j * rng.normal(size=8)) / j[:, 0] ** rng.uniform(
            1.2, 3.0
        )
        D = (a @ E).real
        p = (a @ (1j * j * E)).real
        q = (a @ (-j * j * E)).real
        lo, hi = 0.0, 10.0 / max(abs(D))
        for _ in range(28):
            z = (lo + hi) / 2
            if feasible(t + z * D, 1 - z * p, -z * q):
                lo = z
            else:
                hi = z
        d = t + 0.99 * lo * D
        if not feasible(d, 1 - 0.99 * lo * p, -0.99 * lo * q):
            continue
        x = approx(d, 24)
        y = approx(d, 48)
        results.append([y.real / t, y.real, abs(x - y)])
    A = np.asarray(results)
    print(
        "Sampled curvature checks",
        len(A),
        "smallest x/mean",
        min(A[:, 0]),
        "smallest x",
        min(A[:, 1]),
        "largest complex difference",
        max(A[:, 2]),
    )


if __name__ == "__main__":
    scan()
