"""Checks for the paper (paper.typ). Units 2M = 1. Run square.py and size.py first; they write the data used here.

modes     flux conservation, Gamma_0 -> 4 k^2, and the uniform bound: sup |psi_k(x)| over k and x
degrees   the bounds that hold uniformly in the degree l: |psi|/(l+1), |psi_in| <= sqrt(2) |T| phi_0, tunnelling
square    the local square: horizon identity, comparison at r = 40 with the outgoing thermal sum, two interpolations
flux      luminosity and its first-order change with a finer frequency grid and with half of the radii
theorem   finite differences in the potential against the formula for d Gamma
low       the logarithm of d Gamma_0 / Gamma_0 at low frequency
packets   both first-order terms from their spacetime integrals; the two-point term against the spectral formula
gauss     low-frequency law of the four-point function: Im A(k,k,-k,-k) -> -(4 log 2/pi^2) k^3
modesum   flat space: flux of order lambda in degree l for a potential c(u)/(2 r^2), and its law 1/(3 l (l+1))
proven    emission.csv against the proven intervals in proof/intervals.csv, by degree
rate      null-shell collapse, no interaction: power of T with which the variance of a reading settles
collapse  null-shell collapse with the potential F/r^2: the reading at late times against the Unruh state
"""

import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.interpolate import CubicSpline

from modes import PAGE, PI, Mode, tortoise
from size import CURVE, change, grid



def bound_job(args):
    k, l = args  # noqa: E741
    m = Mode(k, l, rmin=1.01, phase=False)
    x = np.unique(np.concatenate([np.linspace(m.x0, min(m.x1, 60), 1500), np.geomspace(20, m.x1, 1500)]))
    x = x[(x >= m.x0) & (x <= m.x1)]
    a, b, _ = m.psi(x)
    return l, k, abs(a).max(), abs(b).max(), abs(m.T) ** 2, abs(abs(m.T) ** 2 + abs(m.R) ** 2 - 1)


def modes(pool):
    ks = np.geomspace(1e-3, 3, 40)
    r = list(pool.map(bound_job, [(k, l) for l in range(5) for k in ks], chunksize=4))
    for l in range(5):  # noqa: E741
        q = [x for x in r if x[0] == l]
        print(f"   l = {l}: largest |psi_in| {max(x[2] for x in q):.3f}, |psi_up| {max(x[3] for x in q):.3f}; largest |T/k| {max(np.sqrt(x[4])/x[1] for x in q):.3f}")
    worst = max(x[5] for x in r)
    low = r[0][4] / (4 * r[0][1] ** 2)
    print(f"   flux error {worst:.0e}; Gamma_0/(4k^2) at k = 0.001: {low:.4f} (Coulomb factor 1 + pi k = {1+PI*1e-3:.4f})")
    assert worst < 1e-9 and abs(low - 1 - PI * 1e-3) < 2e-4
    print("a. modes conserve flux and are bounded uniformly in k and x")


def degree_job(args):
    from scipy.special import eval_legendre

    k, l = args  # noqa: E741
    m = Mode(k, l, rmin=1.01, phase=False)
    x = np.unique(np.concatenate([np.linspace(m.x0, min(m.x1, 60), 1500), np.geomspace(20, m.x1, 1500)]))
    x = x[(x >= m.x0) & (x <= m.x1)]
    a, b, r = m.psi(x)
    phi0 = r * eval_legendre(l, 2 * r - 1)
    ok = phi0 < 1e200
    return l, k, max(abs(a).max(), abs(b).max()) / (l + 1), abs(m.T), np.max(abs(a[ok]) / (np.sqrt(2) * abs(m.T) * phi0[ok]))


def degrees(pool):
    ls = (0, 1, 2, 4, 7, 11, 16)
    r = list(pool.map(degree_job, [(k, l) for l in ls for k in np.geomspace(1e-3, 6, 26)], chunksize=2))
    tun = []
    for l in ls:  # noqa: E741
        q = [x for x in r if x[0] == l]
        tun.append(max([x[3] for x in q if x[1] <= (l + 1) / 8]))
        print(f"   l = {l}: |psi|/(l+1) <= {max(x[2] for x in q):.2f}; |T/k| <= {max(x[3]/x[1] for x in q):.2f}; |psi_in|/bound <= {max(x[4] for x in q):.4f}; |T| for k <= (l+1)/8: {tun[-1]:.1e}")
    assert max(x[2] for x in r) < 2.01 and max(x[4] for x in r) <= 1 and all(b < a for a, b in zip(tun, tun[1:]))
    print("h. the bounds of the mode lemmas hold uniformly in the degree")


def gauss_job(k):
    m = Mode(k, 0, rmin=1.0005)
    y, w = np.polynomial.legendre.leggauss(10)
    e = np.concatenate([np.arange(m.x0, 40, 1.0), np.geomspace(40, m.x1, 4000)])
    e = np.concatenate([np.linspace(a, b, int((b - a) * k / 0.3) + 2)[:-1] for a, b in zip(e, e[1:])] + [[m.x1]])
    h = np.diff(e) / 2
    a, b, r = m.psi(((e[:-1] + h)[:, None] + h[:, None] * y).ravel())
    n = 1 / (1 - np.exp(-4 * PI * k))
    g = (n * m.T * np.conj(b) + m.R * np.conj(a)) * (1 - n) * np.conj(m.T) * b
    return np.sum((h[:, None] * w).ravel() * g**2 * (1 - 1 / r) / r**2).imag


def gauss(pool):
    ks = (1e-2, 3e-3, 1e-3, 3e-4)
    q = [v / (-4 * np.log(2) / PI**2 * k**3) for k, v in zip(ks, pool.map(gauss_job, ks))]
    print("   Im A(k,k,-k,-k) divided by -(4 log 2/pi^2) k^3 at k = 0.01, 0.003, 0.001, 0.0003:", " ".join(f"{x:.4f}" for x in q))
    assert all(abs(b - 1) < abs(a - 1) for a, b in zip(q, q[1:])) and abs(q[-1] - 1) < 1e-3
    print("i. the four-point function follows its low-frequency law, so it is not zero")


def modesum(pool):
    from scipy.special import ive

    t, w = np.polynomial.legendre.leggauss(60)
    y, wy = np.polynomial.legendre.leggauss(24)
    e = np.concatenate([[0], np.geomspace(1e-3, 1e7, 160)])
    h = np.diff(e) / 2
    Y, W = ((e[:-1] + h)[:, None] + h[:, None] * y).ravel(), (h[:, None] * wy).ravel()
    out = []
    for l in (5, 10, 20, 40):  # noqa: E741
        def i(x):
            return np.sqrt(PI / (2 * x)) * ive(l + 0.5, x)  # e^(-x) i_l(x)
        s = 4 * sum(0.5 * b * a * (1 - a) * np.sum(W * i(a * Y) * i((1 - a) * Y)) for a, b in zip(0.5 * (t + 1), w)) + 1 / Y[-1]
        out.append(3 * l * (l + 1) * s)
    print("   3 l (l+1) s_l for l = 5, 10, 20, 40:", " ".join(f"{x:.4f}" for x in out))
    assert all(abs(b - 1) < abs(a - 1) for a, b in zip(out, out[1:])) and abs(out[-1] - 1) < 1e-3
    print("j. at a finite time the flux of order lambda falls only like 1/l^2 in flat space, so its sum over modes diverges")


def far_job(args):
    k, l, r = args  # noqa: E741
    m = Mode(k, l, phase=False)
    if tortoise(r) > m.x1:  # beyond the grid: |psi_up|^2 = Gamma (1 + l(l+1)/(2 k^2 r^2))
        return k, l, abs(m.T) ** 2 * (1 + l * (l + 1) / (2 * k * k * r * r))
    return k, l, abs(m.psi(np.array([tortoise(r)]))[1][0]) ** 2


def square(pool):
    k, w = grid(48, 1.6)
    W = dict(zip(k, w))
    for r in (40.0,):
        up = sum((2 * l + 1) / (8 * PI**2) * W[q] / q / np.expm1(4 * PI * q) * a for q, l, a in pool.map(far_job, [(q, l, r) for l in range(9) for q in k], chunksize=4))
        full = CURVE(1 / r)
        print(f"   r = {r:.0f}: r^2 q_U = {full/PAGE:.5f} PAGE, outgoing thermal part {up/PAGE:.5f}, rest times r {(full-up)*r/PAGE:.3f} (3.20 at r = 20)")
        assert 3.0 < (full - up) * r / PAGE < 3.8
    s = CURVE(1.0) + CURVE(0.0)
    print(f"   q_U(horizon) + lim r^2 q_U = {s:.8f}, 1/(48 pi^2) = {1/(48*PI**2):.8f}")
    assert abs(s * 48 * PI**2 - 1) < 1e-6
    print("b. the local square has the expected behavior at both ends")


HALF = CubicSpline(np.concatenate([[0.0], np.sort(1 / np.array([1.0, 1.05, 1.15, 1.3, 1.5, 1.8, 2.25, 3.0, 4.0, 6.0, 10.0, 16.0]))]),
                   CURVE(np.concatenate([[0.0], np.sort(1 / np.array([1.0, 1.05, 1.15, 1.3, 1.5, 1.8, 2.25, 3.0, 4.0, 6.0, 10.0, 16.0]))])))
BARE = CubicSpline(np.linspace(0, 1, 200), CURVE(np.linspace(0, 1, 200)))


def flux_job(args):
    k, l, which = args  # noqa: E741
    return change(k, l, HALF if which else CURVE)


def flux(pool):
    out = {}
    for name, n, half in (("60 frequencies", 60, 0), ("100 frequencies", 100, 0), ("60, half of the radii", 60, 1)):
        k, w = grid(n, 2.2)
        r = np.array(list(pool.map(flux_job, [(q, l, half) for l in range(5) for q in k], chunksize=4))).reshape(5, n, 2)
        c = (2 * np.arange(5) + 1)[:, None] / (2 * PI) * w / np.expm1(4 * PI * k)
        L, dL, N, dN = (np.sum(c * k**p * r[:, :, j]) * (0.5 if j else 1) for p, j in ((1, 0), (1, 1), (0, 0), (0, 1)))
        out[name] = (dL / L, dN / N)
        print(f"   {name}: L = {L/4:.6e}/M^2, dN/dt = {N/2:.6e}/M, d ln L = {dL/L:.5e}, d ln N = {dN/N:.5e} per unit lambda")
        assert abs(L / 4 - 7.44e-5) < 1e-7
    v = np.array(list(out.values()))
    assert np.max(abs(v / v[0] - 1)) < 2e-3
    print("c. luminosity as in the literature; its first-order change is stable to 0.2%")


def proven(pool):
    import csv

    e = np.loadtxt("emission.csv", delimiter=",", skiprows=1)
    k, n = e[:, 0], (e.shape[1] - 2) // 2
    w = (2 * np.arange(n) + 1) / (2 * PI) * (e[:, 1] / np.expm1(4 * PI * k))[:, None]
    rows = [(float(x["center"]), float(x["radius"])) for x in csv.DictReader(open("proof/intervals.csv"))]
    inside, close = [], []
    for p, unit, part in ((1, 0.25, rows[:10]), (0, 0.5, rows[10:])):
        G, dG = ((w * k[:, None] ** p * e[:, a : a + n]).sum(0) for a in (2, 2 + n))
        mine = [unit * G.sum(), dG.sum() / G.sum()] + [x for l in range(4) for x in (G[l] / G.sum(), dG[l] / G[l])]
        close += [abs(x / c - 1) for x, (c, _) in zip(mine[::2], part[::2])]
        inside += [abs(x - c) / r for x, (c, r) in zip(mine[1::2], part[1::2])]
    print(f"   {len(inside)} first-order changes: distance from the center at most {max(inside):.2f} of the proven radius")
    print(f"   {len(close)} free rates and shares: relative difference at most {max(close):.0e}")
    assert len(rows) == 20 and max(inside) < 1 and max(close) < 1e-5
    print("k. the separate program without error bounds gives values in the proven intervals")


def fd_job(args):
    """Gamma for the potential V_l + e U by solving the mode equation again, U = curve F / (2 r^2)."""
    from scipy.integrate import solve_ivp

    k, l, e = args  # noqa: E741
    x0, X = -30.0, 4000.0
    from square import radius

    def rhs(x, y):
        r = y[4]
        F = 1 - 1 / r if x > -20 else np.exp(x - 1)
        q = F * (l * (l + 1) / r**2 + 1 / r**3 + 0.5 * e * CURVE(1 / r) / r**2) - k * k
        return [y[2], y[3], q * y[0], q * y[1], F]

    f = np.exp(-1j * k * x0)
    s = solve_ivp(rhs, (x0, X), [f.real, f.imag, (-1j * k * f).real, (-1j * k * f).imag, radius(np.array([x0]))[1][0]], method="DOP853", rtol=1e-11, atol=1e-14)
    a, b = s.y[0, -1] + 1j * s.y[1, -1], s.y[2, -1] + 1j * s.y[3, -1]
    # local wave number at X removes the 1/r^2 tail of the potential to leading order
    kk = np.sqrt(k * k - (l * (l + 1) + 0.5 * e * CURVE(0.0)) / X**2)
    return 4 * k * kk / abs(1j * kk * a - b) ** 2


def theorem(pool):
    cases = [(0.1, 0), (0.3, 0), (0.4, 1), (0.8, 2)]
    e = 10.0
    r = list(pool.map(fd_job, [(k, l, s * e) for k, l in cases for s in (1, -1)]))
    f = list(pool.map(change, *zip(*[(k, l, CURVE) for k, l in cases])))
    for i, (k, l) in enumerate(cases):
        d = (r[2 * i] - r[2 * i + 1]) / (2 * e)
        print(f"   k = {k}, l = {l}: difference quotient {d:.6e}, formula {0.5*f[i][1]:.6e}")
        assert abs(d / (0.5 * f[i][1]) - 1) < 2e-3
    print("d. the formula for the change of the transmission probability agrees with difference quotients")


def low(pool):
    ks = [4e-4 * 2**i for i in range(5)]
    y = [0.5 * d / g for g, d in pool.map(change, ks, [0] * 5, [CURVE] * 5)]
    c = float(CURVE(0.0))
    s = [(b - a) / np.log(2) / c for a, b in zip(y, y[1:])]
    print("   slope of d ln Gamma_0 / d lambda in log k, divided by lim r^2 q_U:", " ".join(f"{v:.4f}" for v in s))
    assert abs(s[0] - 1) < 4e-3 and all(abs(a - 1) < abs(b - 1) for a, b in zip(s, s[1:]))
    print("e. at low frequency d ln Gamma_0 / d lambda = c log k + O(1) with c = lim r^2 q_U")


def packets(pool):
    from packets import packet

    a, b = packet(pool, 3.0, 240, 14.0), packet(pool, 3.0, 480, 40.0)
    assert abs(b[1] / b[2] - 1) < 1e-3 and abs(b[1] - b[2]) < 0.5 * abs(a[1] - a[2]) and abs(a[3] / b[3] - 1) < 2e-3
    c = packet(pool, 6.0, 480, 40.0)
    assert abs(c[1] / c[2] - 1) < 1e-3
    print("f. spacetime integral and spectral formula agree; the connected four-point function is not zero")


def rate(pool):
    from collapse import first_job

    T = (32.0, 48.0, 64.0, 160.0)
    v = np.array([[x[1][0, 0] for x in pool.map(first_job, [(h, 160.0, (t,)) for t in T])] for h in (0.4, 0.2)])
    v = (4 * v[1] - v[0]) / 3
    c = (v[1] - v[2]) / (48.0**-4 - 64.0**-4)  # the difference behaves like c / T^4
    d = v[:3] - (v[3] - c / 160.0**4)
    slope = -np.log(d[1] / d[2]) / np.log(48 / 64)
    print(f"   distance to the late value at T = 32, 48, 64: {d[0]:.3e} {d[1]:.3e} {d[2]:.3e}; local power {slope:.2f}")
    assert 3.8 < slope < 4.3
    print("g. in the null-shell model the free reading settles like T^(-4)")


def collapse(pool):
    from collapse import first

    first(pool)


PARTS = {"modes": modes, "square": square, "flux": flux, "theorem": theorem, "low": low, "packets": packets, "rate": rate,
         "degrees": degrees, "gauss": gauss, "modesum": modesum, "proven": proven, "collapse": collapse}
if __name__ == "__main__":
    names = sys.argv[1:] or list(PARTS)
    with ProcessPoolExecutor(10) as pool:
        for name in names:
            PARTS[name](pool)
    print("all checks passed" if len(names) == len(PARTS) else "selected checks passed")
