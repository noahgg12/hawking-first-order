"""Bounds for what the mode computations leave out: degrees l > lmax, frequencies below kmin and above kmax.

b_in = |psi_in|, b_up = |psi_up| (Lemmas of Appendix C). If k^2 <= V(rl), with V convex and increasing on r <= rl, then b_in
does not decrease up to the outer turning point; if k^2 <= V(2.2), then b_up does not increase from the inner turning point on.
In the barrier V >= k^2 both are convex with slope at most 2k. So for [xa, xb] inside the barrier and V - k^2 >= kappa_i^2 on pieces of
length d_i:  b_in(xa) <= 2 k (xb - xa)/(G - 1),  b_up(xb) <= 2 k (xb - xa)/(G - 1),  G = prod cosh(kappa_i d_i);  and |T| <= b_in.
Everywhere b <= sqrt(8) + 2 k Lam, Lam = 4 + max(0, re + log(3 re)), re = sqrt(2 (lam^2 + 1))/k.
"""
import numpy as np

LAST = 300      # degrees above this one are bounded by REST
REST = 1e-20

def x(r): return r + np.log(r - 1)
def V(r, L): return (1 - 1 / r) * (L / r**2 + 1 / r**3)

def convex(r, L):
    """V_xx = s^4 F (L (6 - 20 s + 15 s^2) + s (12 - 35 s + 24 s^2)), s = 1/r; the sign of the bracket."""
    s = 1 / r
    return L * (6 - 20 * s + 15 * s * s) + s * (12 - 35 * s + 24 * s * s)

def c_bound(pts, L, k1):
    """c with b <= c k for all k <= k1; infinite if the interval is not inside the barrier."""
    G = 1.0
    for a, b in zip(pts, pts[1:]):
        m = min(V(a, L), V(b, L)) * (1 - 1e-12) - k1 * k1        # V has a single maximum
        if m <= 0: return np.inf
        G = min(G, 1e100) * np.cosh(min(np.sqrt(m) * (x(b) - x(a)) * (1 - 1e-12), 300.0))
    return 2 * (x(pts[-1]) - x(pts[0])) / (G - 1) * (1 + 1e-9)

def best(ra, rb, L, k1):
    return min(c_bound(np.geomspace(ra - 1, rb - 1, n + 1) + 1, L, k1) for n in (1, 2, 3, 5))

def left(r, L, k1):
    """b_in(r) <= c k for k <= k1."""
    rl = 1.135 if L >= 12 else 1.1
    if k1 * k1 >= V(rl, L) * (1 - 1e-12): return np.inf
    return min(best(r, r * q, L, k1) for q in (1.3, 1.6, 2, 2.5, 3, 4, 6, 10))

def right(r, L, k1):
    """b_up(r) <= c k for k <= k1."""
    if k1 * k1 >= V(2.2, L) * (1 - 1e-12): return np.inf
    return min(best(a, r, L, k1) for a in (1.02, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5, 1.7) if a < r)

def B(l, k1):
    """b <= B for all k <= k1."""
    c = np.sqrt(2 * ((l + 0.5) ** 2 + 1))
    m = min(k1, 3 * c / np.e)                                     # k log(3c/k) is largest here
    return np.sqrt(8) + 2 * (4 * k1 + c + m * np.log(3 * c / m)) * (1 + 1e-12)

def cell(l, k0, k1):
    """Bounds for one degree and k0 < k < k1 of the contributions to: L, N, C = r^2 S_in at r = 1, r^2 S_in for r <= 2,
    r^2 S_up for r >= 2, |K_L| and |K_N| for all r, and U_a = int nu k^-a b_up^2 dk for r >= 2."""
    L = l * (l + 1.0)
    w = (2 * l + 1) / (2 * np.pi)
    b = B(l, k1)
    def nk(p):
        if k0 == 0: return k1**p / (4 * np.pi * p)               # nu <= 1/(4 pi k)
        return (k1 - k0) * max(k0**p, k1**p) / np.expm1(min(4 * np.pi * k0, 700.0))
    ct, ci, cu = left(1.15, L, k1), left(2.0, L, k1), right(2.0, L, k1)
    T, I, Up = [(c, 1) if np.isfinite(c) else (m, 0) for c, m in ((ct, 1.0), (ci, b), (cu, b))]     # each is at most c k^p
    mul = lambda e, *f: np.prod([c for c, _ in f]) * nk(sum(p for _, p in f) + e)
    out = {"L": w * mul(1, T, T), "N": w * mul(0, T, T), "C": w / (4 * np.pi) * mul(-1, T, T),
           "in": w / (4 * np.pi) * mul(-1, I, I), "up": w / (4 * np.pi) * mul(-1, Up, Up), "U0": mul(0, Up, Up), "U1": mul(-1, Up, Up)}
    for nm, e in (("KL", 0), ("KN", -1)):
        out[nm] = max(w * mul(e, T, I, (b, 0)), w * mul(e, T, Up, (b, 0)))
    return out

def beyond(l, k):
    """The same for all frequencies above k >= 5: b(k') <= b(k) k'/k and nu <= 1.01 e^{-4 pi k'}."""
    v = (2 * l + 1) * B(l, k) ** 2 * k * np.exp(-min(4 * np.pi * k, 700.0))
    return {n: v for n in ("L", "N", "C", "in", "up", "U0", "U1", "KL", "KN")}

def total(l0, l1, cells):
    s = {}
    for l in range(l0, l1 + 1):
        c = cells(l)
        for o in [cell(l, a, b) for a, b in c] + ([beyond(l, c[-1][1])] if c[-1][1] >= 5 else []):
            for k, v in o.items(): s[k] = s.get(k, 0.0) + v
    return {k: v * (1 + 1e-9) for k, v in s.items()}

AL = [0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.22, 0.24, 0.26, 0.3, 0.35, 0.4, 0.5, 0.6, 0.8, 1, 1.5, 2, 3, 5]
def cells(l):
    """All frequencies, in steps proportional to l + 1/2."""
    k = np.concatenate([[0.0], np.array(AL) * (l + 0.5)])
    return list(zip(k, k[1:]))

def high(l0):
    s = total(l0, LAST, cells)
    return {k: v + REST for k, v in s.items()}

if __name__ == "__main__":
    f = lambda d: {k: "%.1e" % v for k, v in d.items()}
    assert convex(1.1, 0) > 0 and convex(1.1, 2) > 0 and convex(1.135, 12) > 0 and convex(2.2, 0) > 0 and convex(2.2, 2) > 0
    print("l > 12", f(high(13))); print("l = 300", f(total(300, 300, cells)))
    ks = [2.6, 2.8, 3, 3.3, 3.7, 4.2, 5, 6, 8, 10, 15, 20]
    print("k > 2.6, l <= 12", f(total(0, 12, lambda l: list(zip(ks, ks[1:])))))
    print("k < 1e-10, l = 0", f(cell(0, 0, 1e-10)), "\nl = 1..12", f(total(1, 12, lambda l: [(0, 1e-10)])))
