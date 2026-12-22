"""Tests of the proof code. They are not part of the proof. Run bounds.py first."""
import csv, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numpy.polynomial import legendre
from balls import PI, Ball, gauss
from bounds import J, load, mesh
from thermal import hartle_hawking
from transmission import zero_free
from vacuum import PAGE, vacuum

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(HERE))

def main():
    near, _ = mesh(); A = load("inner"); pi2 = 1 / (16 * PI * PI)
    js = [j for j in range(len(near) - 1) if near[j] > 0.45 and near[j + 1] < 1.3]; e = near[js[0]: js[-1] + 2]
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 10))) as pool:
        r, D, eD, _ = hartle_hawking(e, pool)[3:]; _, qB, eB, _ = vacuum(e, 1e-10, pool)
    worst = 0
    for i, j in enumerate(js):
        s = 1 / r[i]; I, U = (Ball(A[x][0].c[j], A[x][0].r[j]).sum(1) for x in ("in", "up"))
        a, b = PAGE * (1 + s + s * s + s * s * s) + D[i] * pi2 - I * s * s, U * s * s + qB[i]
        d = np.abs(a.c - b.c); allowed = a.r + b.r + eD[i] * pi2.hi() + eB[i] + A["in"][1][j].sum() + A["up"][1][j].sum()
        assert np.all(d <= allowed); worst = max(worst, (d / np.abs(a.c)).max())
    print(f"a. two formulas for q_U, Euclidean at temperature 1/(4 pi) and at temperature 0, agree for {1+e[0]:.2f} < r < {1+e[-1]:.2f}: relative difference at most {worst:.0e}")
    n = [zero_free((0.15, 0.3, 0, 0.004, 1.2, d))[0] for d in (0.3, 0.18)]
    assert n == [1, 0]
    print("b. the zero count finds the resonance k = 0.221 - 0.210i of degree 0 exactly when the box contains it")
    r1, D, eD, _ = load("horizon"); r2, qB, eB, _ = load("vacuum"); tau = gauss(J)[0]; worst = 0
    for x in csv.DictReader(open(os.path.join(HERE, "..", "square.csv"))):
        z = 0 if x["r"] == "inf" else float(x["r"]) - 1
        if not 0 < z < 7: continue
        j = np.searchsorted(near, z, side="left" if z <= 1 else "right") - 1
        R = r1[j - 21] if j < 62 else r2[j - 62]; s = 1 / R
        S = Ball(A["in" if j < 62 else "up"][0].c[j], A["in" if j < 62 else "up"][0].r[j]).sum(1) * s * s
        q = PAGE * (1 + s + s * s + s * s * s) + D[j - 21] * pi2 - S if j < 62 else S + qB[j - 62]
        t = (z - (near[j] + near[j + 1]) / 2) / ((near[j + 1] - near[j]) / 2)
        v = (legendre.legvander([t], J - 1) @ np.linalg.solve(legendre.legvander(tau, J - 1), q.c))[0]
        worst = max(worst, abs(float(x["unruh"]) / v - 1))
    assert worst < 1e-4
    print(f"c. square.csv, computed by the separate code in ../square.py, agrees with the proven values: relative difference at most {worst:.0e}")

if __name__ == "__main__":
    main(); print("all tests passed")
