"""Largest vertex dissection of the projected-cyclic 4-polytope, exact conflicts.
Interiors of two full 4-simplices are disjoint iff some hyperplane through 4
affinely independent points among their vertices weakly separates them.
Volumes are exact rationals; the ILP optimum is re-checked exactly."""
import itertools, sys
from fractions import Fraction as Fr
from math import comb, lcm
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.spatial import Delaunay

sys.path.insert(0, ".")
from exact_cells import det  # Fraction determinant


def build(n, eps):
    X = {t: [Fr(t) ** k for k in range(1, 6)] for t in range(1, n + 1)}
    bary = [sum(X[i][k] for i in (1, 2, 3)) / 3 for k in range(5)]
    p = bary[:]; p[4] -= eps
    # q = g(t)(t^2+1), g=(t-1)(t-2)(t-3): coefficients of t^0..t^5
    c = [Fr(-6), Fr(11), Fr(-12), Fr(12), Fr(-6), Fr(1)]
    q = lambda x: c[0] + sum(c[k] * x[k - 1] for k in range(1, 6))
    pts = [[(X[t][i] - p[i]) / (q(X[t]) - q(p)) for i in range(4)] for t in range(1, n + 1)]
    D = lcm(*[v.denominator for P in pts for v in P])
    return [[int(v * D) for v in P] for P in pts]


def side(P, H, y):
    a = P[H[0]]
    return det([[Fr(P[i][k] - a[k]) for k in range(4)] for i in H[1:]] + [[Fr(y[k] - a[k]) for k in range(4)]])


def disjoint(P, s, t):
    U = sorted(set(s) | set(t))
    for H in itertools.combinations(U, 4):
        a = P[H[0]]
        rows = [[Fr(P[i][k] - a[k]) for k in range(4)] for i in H[1:]]
        # affinely independent: some point off the hyperplane in U
        vs = [side(P, H, P[j]) for j in s]
        vt = [side(P, H, P[j]) for j in t]
        if all(v == 0 for v in vs + vt):
            continue
        if (all(v >= 0 for v in vs) and all(v <= 0 for v in vt)) or \
           (all(v <= 0 for v in vs) and all(v >= 0 for v in vt)):
            return True
    return False


def vol(P, s):
    a = P[s[0]]
    return abs(det([[Fr(P[i][k] - a[k]) for k in range(4)] for i in s[1:]]))


def main(n, eps):
    P = build(n, eps)
    simp = [s for s in itertools.combinations(range(n), 5) if vol(P, s) != 0]
    vols = [vol(P, s) for s in simp]
    tri = Delaunay(np.array(P, float))
    volP = sum(vol(P, list(s)) for s in tri.simplices)
    m = len(simp); rows = []
    for a in range(m):
        for b in range(a + 1, m):
            if not disjoint(P, simp[a], simp[b]):
                r = np.zeros(m); r[a] = 1; r[b] = 1; rows.append(r)
    cons = [LinearConstraint(np.array(rows), -np.inf, 1),
            LinearConstraint(np.array([[float(v / volP) for v in vols]]), 1 - 1e-12, 1 + 1e-12)]
    res = milp(-np.ones(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(0, 1))
    ch = [i for i in range(m) if res.x is not None and res.x[i] > 0.5]
    exact = sum(vols[i] for i in ch) == volP
    pair_ok = all(disjoint(P, simp[i], simp[j]) for i, j in itertools.combinations(ch, 2))
    b = (n - 4) ** 2
    print("n", n, "eps", eps, "simplices", m, "conflicts", len(rows), "max dissection", len(ch),
          "bound", b, "exact cover", exact, "pairwise disjoint", pair_ok,
          "ATTAINED" if len(ch) == b and exact and pair_ok else "CHECK", flush=True)


if __name__ == "__main__":
    for n in (7, 8):
        main(n, Fr(1, 2))
