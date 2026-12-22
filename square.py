"""The renormalized square q(r) = <phi^2> outside a black hole. Units 2M = 1.

Hartle-Hawking: q_H = (1 + s + s^2 + s^3)/(192 pi^2) + D(r)/(16 pi^2), s = 1/r, with the mode sum
  D = S_0 + 2 sum_{n>=1} (S_n + n/(2F)),   S_n = sum_l [ (2l+1) g_nl(r) - 1/sqrt(r(r-1)) ].
g_nl is the radial Green function of the Euclidean black hole at coincident points.
Unruh: q_U = q_H - sum_l (2l+1)/(8 pi^2 r^2) int dk/k nu(k) |psi_in|^2,  nu = 1/(e^{4 pi k} - 1).
Writes square.csv.
"""

import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.special import lambertw

from modes import PAGE, PI, Mode, jets, local_green, tortoise

RADII = np.array([1.02, 1.05, 1.1, 1.15, 1.2, 1.3, 1.4, 1.5, 1.65, 1.8, 2.0, 2.25, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 13.0, 16.0, 20.0])


def radius(x):
    """r-1 and r for given x."""
    x = np.asarray(x, float)
    big = x > 200
    z = np.empty_like(x)
    z[~big] = lambertw(np.exp(x[~big] - 1)).real
    y = x[big]
    r = y - np.log(y)
    for _ in range(6):
        r = y - np.log(r - 1)
    z[big] = r - 1
    return z, z + 1


def low_degrees(xs, step, n, l, split=1):  # noqa: E741
    """psi_1 psi_2 / Wronskian at the points xs, from psi'/psi of the two regular solutions (piecewise constant potential)."""
    L = l * (l + 1.0)
    kn = 0.5 * n

    def pot(x):
        z, r = radius(np.atleast_1d(x))
        F = z / r
        return (F * (L[:, None] / r**2 + 1 / r**3) + kn**2).T

    def run(points, y, a, stretch):
        out, x = [], a
        for b in points:
            m = split * max(1, int(np.ceil(abs(b - x) / (step * max(1.0, stretch * min(abs(b), abs(x)))))))
            h = (b - x) / m
            for w2 in pot(x + h * (np.arange(m) + 0.5)):
                w = np.sqrt(w2)
                t = np.tanh(w * h)
                y = w * (y + w * t) / (w + y * t)
            x = b
            out.append(y)
        return np.array(out)

    up = run(xs, np.full(l.shape, kn) if n else pot(-30.0)[0], -30.0, 0.0)
    if n:
        dn = run(xs[::-1], -np.sqrt(pot(xs[-1] + 40.0)[0]), xs[-1] + 40.0, 0.0)[::-1]
    else:  # static solutions fall like r^(-l): start far out, with steps growing with x
        far = np.geomspace(xs[-1] + 1, 1e5, 120)[::-1]
        dn = run(np.concatenate([far[1:], xs[::-1]]), -l / radius(far[:1])[1][0], far[0], 0.03)[-len(xs):][::-1]
    return 1 / (up - dn)


def euclid_job(n, low=24, top=6000):
    r = RADII
    l = np.arange(low).astype(float)  # noqa: E741
    c, f = (low_degrees(tortoise(r), 0.016, n, l, m) for m in (1, 2))
    g = (4 * f - c) / 3 / r[:, None] ** 2
    if n == 0:
        g[:, 0] = np.log(r / (r - 1))
    A, B = r * (r - 1), 0.25 * n * n * r**4
    s = ((2 * l + 1) * g).sum(1) - low / np.sqrt(A)
    lam = np.arange(low, top) + 0.5
    ja, jb = jets(r, 13)
    W = (lam**2 - 0.25)[None, None, :] * ja[:, :, None] + jb[:, :, None]
    W[0] += 0.25 * n * n
    high = local_green(W, 6)[0] / r[:, None] ** 2
    lead = 1 / np.sqrt(A[:, None] * lam**2 + B[:, None]) / 2
    d = 2 * lam * (high - lead)
    s += d.sum(1) + d[:, -1] * lam[-1] ** 2 / top
    # lead alone: Euler-Maclaurin for f(lam) = lam/sqrt(A lam^2 + B) - 1/sqrt(A), midpoints from lam = low on
    x, q = float(low), np.sqrt(A * low**2 + B)
    s += -(q / A - x / np.sqrt(A)) + B / q**3 / 24 - 7 / 5760 * 3 * A * B * (4 * A * x**2 - B) / q**7
    return n, s


def in_job(args):
    k, l = args  # noqa: E741
    m = Mode(k, l, phase=False)
    a, b, _ = m.psi(tortoise(RADII))
    return k, l, abs(a) ** 2, abs(b) ** 2


def edge_job(args):
    k, l = args  # noqa: E741
    return k, l, abs(Mode(k, l, phase=False).T) ** 2


def nodes(n=48, top=1.6):
    y, w = np.polynomial.legendre.leggauss(n)
    y = 0.5 * (y + 1)
    return top * y**2, top * y * w


def main():
    N = 12
    with ProcessPoolExecutor(10) as pool:
        tab = np.array([x[1] for x in sorted(pool.map(euclid_job, range(N + 1)), key=lambda x: x[0])])
        F = 1 - 1 / RADII
        rest = tab[1:] + np.arange(1, N + 1)[:, None] / (2 * F)
        # the terms fall like n^-5 (the coefficients of 1/n and 1/n^3 vanish, Appendix C): sum of (N/n)^5 over n > N
        tail = rest[-1] * N**5 * (1 / (4 * N**4) - 1 / (2 * N**5) + 5 / (12 * N**6) - 7 / (24 * N**8))
        D = tab[0] + 2 * (rest.sum(0) + tail)
        k, wk = nodes()
        lmax = 40
        jobs = [(q, l) for l in range(lmax + 1) for q in k if q * 20 + 8 > l]  # noqa: E741
        insum, upsum, last = np.zeros(len(RADII)), np.zeros(len(RADII)), np.zeros(len(RADII))
        W = dict(zip(k, wk))
        for q, l, a, b in pool.map(in_job, jobs, chunksize=8):  # noqa: E741
            c = (2 * l + 1) / (8 * PI**2 * RADII**2) * W[q] / q / np.expm1(4 * PI * q)
            insum += c * a
            upsum += c * b
            if l == lmax:
                last += c * a
        hor = [m for m in pool.map(edge_job, [(q, l) for l in range(9) for q in k])]
    s = 1 / RADII
    ends = np.array([[(2 * l + 1) / (8 * PI**2) * W[q] / q / np.expm1(4 * PI * q) * g for q, l, g in hor]]).sum()
    print(f"   in-sum at the horizon = r^2 times the outgoing thermal sum at infinity: {ends/PAGE:.6f} PAGE")
    page = PAGE * (1 + s + s**2 + s**3)
    qH = page + D / (16 * PI**2)
    print("   n-terms at r = 2:", " ".join(f"{x:.1e}" for x in rest[:, 10]))
    print("   r, D/(16 pi^2)/PAGE, q_H/PAGE, in-sum/PAGE, q_U/PAGE, r^2 q_U/PAGE, q_B r^3/PAGE, last l")
    rows = []
    for i, r in enumerate(RADII):
        qU = qH[i] - insum[i]
        qB = qU - upsum[i]
        print(f"   {r:6.2f} {D[i]/(16*PI**2)/PAGE:+.5f} {qH[i]/PAGE:.5f} {insum[i]/PAGE:.5f} {qU/PAGE:.5f} {r*r*qU/PAGE:.5f} {qB*r**3/PAGE:+.5f} {last[i]/PAGE:.1e}")
        rows.append([r, page[i], qH[i], qU, upsum[i], qB])
    with open("square.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["r", "page", "hartle_hawking", "unruh", "outgoing_thermal", "boulware"])
        w.writerow([f"{x:.8e}" for x in (1.0, 4 * PAGE, 4 * PAGE, 4 * PAGE - ends, 0.0, 0.0)][:4] + ["", ""])
        w.writerows([[f"{x:.8e}" for x in row] for row in rows])
        w.writerow(["inf", f"{PAGE:.8e}", f"{PAGE:.8e}", "0", f"{ends:.8e}", ""])


if __name__ == "__main__":
    main()
