"""Proven intervals for the luminosity, the emission rate and their first-order changes (Theorem 4 and Appendix C of the paper).

Units 2M = 1. python bounds.py computes the parts that are not yet in the folder parts (about five minutes on ten cores; set
OMP_NUM_THREADS=1), then adds them up and writes intervals.csv. python bounds.py NAME ... computes only the parts named.
"""
import csv, os, pickle, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import tails
from balls import *
from euclid import THETA
from thermal import J, hartle_hawking, panel_r
from highmodes import check, first_orders_cancel, powers
from transmission import run, zero_free
from vacuum import PAGE, crude, vacuum

STAGE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "parts")
JF = 32      # nodes per panel beyond r = 128
LMAX, LFAR, KMIN, KMAX, KFAR = 12, 6, 1e-10, 2.6, 1.6
Q = 7 / 9

def mesh():
    inner = Q ** np.arange(62, -1, -1)
    ex = [1.0]
    while ex[-1] < 7: ex.append(ex[-1] + min(ex[-1] / 3.5, 0.9))
    ex[-1] = 7.0
    near = np.concatenate([inner, ex[1:]])
    seg, a = [], 7.0
    for b, w in ((15.0, 0.03), (31.0, 0.018), (63.0, 0.01), (127.0, 0.005)):
        m = int(np.ceil((b - a) / 0.9)); start = np.linspace(7, a, int(np.ceil((a - 7) / 0.9)) + 1)[:-1]
        seg.append((np.concatenate([near[(near > 0.2) & (near < 7)], start, np.linspace(a, b, m + 1)]), m, w)); a = b
    return near, seg

def near_bound(za):
    """Upper bound of D for 0 < z <= za. For z between za (28/(N+1))^4 and za (28/N)^4 the terms n <= N are bounded by the
    comparison with the Legendre operator (F_c = value of F at 6 z), the others by the comparison function."""
    worst = 0.0
    for N in range(28, 3000):
        z1, z0 = za * (28 / N) ** 4, za * (28 / (N + 1)) ** 4
        n = np.arange(1.0, N + 1)
        F = z0 / (1 + z0)
        first = 2 * np.sum(n * (z1 / 2 + 1 - (1 + 6 * z1) ** -4 + ((1 + 6 * z1) / (6 * (1 + z0))) ** n))
        worst = max(worst, first + 2 * (2 * (32 / (5 * F) / (4 * N**4) + 0.24 / np.sqrt(F) * 64 / (5 * N**5))))
    P = powers(hull(np.array([1.0]), np.array([1 + za])))
    for k, x in P.items():
        p = k[1] if isinstance(k, tuple) else k
        worst += 2 * (x if isinstance(k, tuple) else x.up())[0] * 2.0**p * 28.0 ** (1 - p) / (p - 1)
    # for larger N every term is smaller: N (N+1) z1, 1/(N^4 z0) and the powers of N all decrease
    return worst


def integrate(h, wt, q, eq, sq, K, eK, sK):
    """(1/2) int q K dr over one panel. q, K: balls at the nodes, eq, eK: errors that hold on the panel, sq, sK: bounds on the disc."""
    g = gauss_error(1.0, J, THETA) * h
    I = (q * K * wt).sum() * h
    Aq, AK = (np.sqrt(2 * h * (((x * x * wt).sum() * h).up() + g * s * s)) for x, s in ((q, sq), (K, sK)))
    return Ball(0.5 * I.c, 0.5 * (I.r + g * sq * sK + eq * AK + eK * Aq + 2 * h * eq * eK) * (1 + 1e-12))

def far_edges(): return 127 * (9 / 7) ** np.arange(0, 74.0)

def load(name):
    with open(os.path.join(STAGE, name + ".pickle"), "rb") as f: return pickle.load(f)

def compute(name, pool):
    """One independent part of the computation; the result is stored in the folder STAGE."""
    near, seg = mesh()
    if name == "horizon": o = hartle_hawking(near[21:63], pool)[3:]
    elif name == "vacuum": o = vacuum(np.concatenate([near[62:]] + [s[0][-s[1]:] for s in seg]), 1e-10, pool)
    elif name == "vacuum_far": o = vacuum(far_edges(), 1e-17, pool, JF, 14)
    elif name == "poles":                                       # the discs of all k panels lie in these boxes
        k = 5e-11 * (2.7 / 5e-11) ** (np.arange(63) / 62)
        o = list(pool.map(zero_free, [(p, q * (1 + 1e-9), LMAX, 0.005, 0.34, 0.065) for p, q in zip(k, k[1:])]))
        assert all(n == 0 for n, _ in o)
        print("largest phase error", max(x for _, x in o))
    elif name == "inner": o = run(pool, near, 0, LMAX, KMIN, KMAX, 0.04)
    else:
        e, m, w = seg[int(name[-1])]
        o = run(pool, e, len(e) - 1 - m, LFAR, KMIN, KFAR, w)
    os.makedirs(STAGE, exist_ok=True)
    with open(os.path.join(STAGE, name + ".pickle"), "wb") as f: pickle.dump(o, f)

PARTS = ["poles", "horizon", "vacuum", "vacuum_far", "inner", "outer0", "outer1", "outer2", "outer3"]

def main(log=print):
    t0 = time.time()
    c, size = check()
    assert max(c) < 0 and size[0] < 0.13 and size[1] < 0.22 and first_orders_cancel()
    near, seg = mesh()
    tau, wt, nerr = gauss(J)
    za = near[21]
    Dtop = near_bound(za); assert Dtop < 1.6
    load("poles")
    ze = far_edges()
    r1, D, eD, sD = load("horizon"); r2, qB, eB, sB = load("vacuum"); rv, qv, ev, sv = load("vacuum_far")
    A = load("inner"); far = [load(f"outer{i}") for i in range(len(seg))]
    k0 = A["kmin"]
    # what is left out
    T = tails.high(LMAX + 1)                                          # l > LMAX
    ks = [A["kmax"] * (1 - 1e-12), 2.8, 3, 3.3, 3.7, 4.2, 5, 6, 8, 10, 15, 20]
    k1 = max([k0] + [o["kmin"] for o in far]) * (1 + 1e-12)
    low = {l: tails.cell(l, 0, k1) for l in range(LMAX + 1)}
    E = {l: tails.total(l, l, lambda l: [(0, k1)] + list(zip(ks, ks[1:]))) for l in range(LMAX + 1)}
    left = lambda nm: np.array([E[l][nm] for l in range(LMAX + 1)])
    out = {x: Ball(A[x].c, A[x].r + left(x)) for x in ("L", "N", "C")}
    # panels
    res = {x: Ball(np.zeros(LMAX + 1), np.zeros(LMAX + 1)) for x in ("L", "N")}
    show = []
    def add(x, l, I): res[x].c[l] += I.c; res[x].r[l] += I.r + 1e-16 * abs(res[x].c[l])
    n1 = len(near) - 1
    pi2 = 1 / (16 * PI * PI)
    c1, h1, rn = panel_r(near, tau, nerr)
    eT = {x: T[x] + sum(E[l][x] for l in range(LMAX + 1)) for x in ("in", "up")}
    upl = Ball(A["up"][0].c[-1, -1], A["up"][0].r[-1, -1] + A["up"][1][-1] + left("up"))          # r^2 S_up by degree near r = 8
    bL = A["bL"]                                                                                # int nu Gamma |f|^2 dk near r = 8
    def panel(h, r, q, eq, sq, K, eK, sK, extra):
        for x in "LN":
            nl = K["K" + x].c.shape[1]
            for l in range(nl):
                add(x, l, integrate(h, wt, q, eq, sq, K["K" + x][:, l], eK["K" + x][l], sK["K" + x][l]))
            # degrees that are not resolved: bound of |K| times int |q|
            g = gauss_error(1.0, J, THETA) * h
            Aq = np.sqrt(2 * h * (((q * q * wt).sum() * h).up() + g * sq * sq)) + 2 * h * eq
            res[x].r[-1] += 0.5 * Aq * extra[x]
    for j in range(n1):
        r = rn[j]; s = 1 / r; h = h1[j]; rmin = 1 + near[j]; rd = 1 + max(c1[j] - THETA * h, 0)
        if j < 62:
            if j >= 21: d, ed, sd = D[j - 21], eD[j - 21], sD[j - 21]
            else: d, ed, sd = Ball(np.full(J, 19 / 30)), 29 / 30 + 1e-9, 1.0
            S = Ball(A["in"][0].c[j], A["in"][0].r[j]).sum(1)
            q = PAGE * (1 + s + s * s + s * s * s) + d * pi2 - S * s * s
            eq = ed * pi2.hi() + (A["in"][1][j].sum() + eT["in"]) / rmin**2
            sq = 4 * PAGE.hi() + sd * pi2.hi() + A["in"][2][j].sum() / rd**2
        else:
            S = Ball(A["up"][0].c[j], A["up"][0].r[j]).sum(1)
            q = S * s * s + qB[j - 62]
            eq = eB[j - 62] + (A["up"][1][j].sum() + eT["up"]) / rmin**2
            sq = sB[j - 62] + A["up"][2][j].sum() / rd**2
        eq *= 1 + 1e-9; sq *= 1 + 1e-9
        K = {x: Ball(A[x][0].c[j], A[x][0].r[j]) for x in ("KL", "KN")}
        eK = {x: A[x][1][j] + left(x) for x in ("KL", "KN")}
        panel(h, r, q, eq, sq, K, eK, {x: A[x][2][j] for x in ("KL", "KN")}, {"L": T["KL"], "N": T["KN"]})
        show.append((r.c[J // 2], q.c[J // 2], q.r[J // 2], eq))
    j0 = n1 - 62
    for (e, m, w), o in zip(seg, far):
        ed = e[-m - 1:]; c_, h_, rr = panel_r(ed, tau, nerr)
        # k > KFAR and l <= LFAR, r >= 8: V <= k^2/2, so |psi_in| <= sqrt 8, |psi_up| <= 2 |T| <= 2
        assert tails.V(8.0, LFAR * (LFAR + 1)) < KFAR**2 / 2
        dg = 2 * np.arange(LFAR + 1) + 1.0
        nuint = np.exp(-4 * np.pi * KFAR) / (4 * np.pi) * 1.001
        eKf = {"KL": dg / (2 * np.pi) * 5.7 * nuint, "KN": dg / (2 * np.pi) * 5.7 * nuint / KFAR}
        eup = dg.sum() / (8 * np.pi**2) * 4 * nuint / KFAR + sum(upl.hi()[LFAR + 1:]) + T["up"] + sum(E[l]["up"] for l in range(LFAR + 1))
        ex = {"N": 8 * np.pi * upl.hi()[LFAR + 1:].sum() + T["KN"], "L": 2 * ((2 * np.arange(LFAR + 1, LMAX + 1) + 1) / (2 * np.pi) * (bL[LFAR + 1:] + 4 * nuint + np.array([low[l]["U0"] for l in range(LFAR + 1, LMAX + 1)]))).sum() + T["KL"]}
        for i in range(m):
            r, h = rr[i], h_[i]; s = 1 / r; rmin = 1 + ed[i]; rd = 1 + c_[i] - THETA * h
            S = Ball(o["up"][0].c[i], o["up"][0].r[i]).sum(1)
            q = S * s * s + qB[j0]
            eq = (eB[j0] + (o["up"][1][i].sum() + eup) / rmin**2) * (1 + 1e-9)
            sq = (sB[j0] + o["up"][2][i].sum() / rd**2) * (1 + 1e-9)
            K = {x: Ball(o[x][0].c[i], o[x][0].r[i]) for x in ("KL", "KN")}
            eK = {x: o[x][1][i] + left(x)[: LFAR + 1] + eKf[x] for x in ("KL", "KN")}
            panel(h, r, q, eq, sq, K, eK, {x: o[x][2][i] for x in ("KL", "KN")}, ex)
            show.append((r.c[J // 2], q.c[J // 2], q.r[J // 2], eq)); j0 += 1
    # r > R: the outgoing part by the second mean value theorem, the vacuum part absolutely
    o = far[-1]; R = rr.c[-1, -1] * (1 - 1e-12)
    sigma = o["up"][0].c[-1, -1].sum() + o["up"][0].r[-1, -1].sum() + o["up"][1][-1].sum() + eup
    dg = 2 * np.arange(LFAR + 1) + 1.0
    lowU = {x: np.array([low[l][u] for l in range(LMAX + 1)]) for x, u in (("L", "U0"), ("N", "U1"))}      # int nu k^-a b_up^2 dk, k < k1
    rest = {x: 0.5 * dg / (2 * np.pi) * sigma * (o["h" + x] + (4 * nuint + lowU[x][: LFAR + 1]) / R) for x in "LN"}
    _, wv, _ = gauss(JF)
    hv = 0.5 * (ze[1:] - ze[:-1]) * (1 + 1e-13)
    IB = sum(np.sqrt(2 * hh * (((qv[i] * qv[i] * wv).sum() * hh).up() + gauss_error(1.0, JF, THETA) * hh * sv[i] ** 2)) + 2 * hh * ev[i] for i, hh in enumerate(hv)) + 100 / (1 + ze[-1])     # crude() times r^2 varies only by a factor 1 + O(1/r) beyond the last radius
    assert crude(1 + ze[-1]) < 99
    Kbar = {"N": 8 * np.pi * sigma, "L": 2 * (dg / (2 * np.pi) * (o["bL"] + 4 * nuint + lowU["L"][: LFAR + 1])).sum() + ex["L"]}
    for x in "LN":
        res[x].r[: LFAR + 1] += rest[x]
        res[x].r[0] += 0.5 * IB * Kbar[x]
        res[x].r[-1] += 0.5 * sigma / R * ex[x]
    # r < 1 + zb
    qm = (4 * PAGE.hi() + 1.6 * pi2.hi())
    lam = np.arange(LMAX + 1) + 0.5; R0 = np.sqrt(2 * (lam**2 + 1))
    res["N"].r += 0.5 * near[0] * qm * (1.5 * ((2.83 + 4.3 * R0) * 4 * np.pi * out["C"].hi() + 8 * out["N"].hi()) + T["KN"])
    res["L"].r += 0.5 * near[0] * qm * (1.5 * ((2.83 + 4.3 * R0) * out["N"].hi() + 8 * out["L"].hi()) + T["KL"])
    log(f"near the horizon D <= {Dtop:.3f}; {time.time()-t0:.0f} s")
    rows = []
    def row(name, unit, x):
        rows.append([name, unit, f"{x.c:.10e}", f"{x.r * (1 + 1e-9) + 1e-10 * abs(x.c):.2e}"])
        log("   %-26s %-6s %s +- %s" % tuple(rows[-1]))
    tot = {}
    for x, nm, f, u in (("L", "luminosity", 0.25, "1/M^2"), ("N", "quanta per time", 0.5, "1/M")):
        tot[x] = out[x].sum(); tot[x].r += T[x]
        row(nm, u, tot[x] * f)
        row("change of its logarithm", "lambda", res[x].sum() / tot[x])
        for l in range(4):
            row(f"degree {l}: share", "", out[x][l] / tot[x])
            row(f"degree {l}: change", "lambda", res[x][l] / out[x][l])
    return rows, np.array(show)

if __name__ == "__main__":
    t = time.time()
    names = sys.argv[1:] or [n for n in PARTS if not os.path.exists(os.path.join(STAGE, n + ".pickle"))]
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 10))) as pool:
        for name in names:
            compute(name, pool)
            print(f"   {name}: done after {time.time() - t:.0f} s", flush=True)
    if not sys.argv[1:]:
        rows, _ = main()
        with open(os.path.join(os.path.dirname(STAGE), "intervals.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["quantity", "unit", "center", "radius"])
            w.writerows(rows)
