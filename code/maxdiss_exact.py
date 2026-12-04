"""Largest vertex dissections of 4-polytopes with integer vertices, all tests exact.
Configurations: the cyclic 4-polytope (t, t^2, t^3, t^4), t = 1..n, and four random
polytopes with vertices on a paraboloid (same generator and seed as maxdiss.py).
Two full simplices have disjoint interiors iff a hyperplane through 4 affinely
independent points among their vertices weakly separates them (integer Bareiss
determinants). Volumes are exact integers. The ILP optimum is re-checked exactly."""
import itertools, random, sys
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.spatial import Delaunay


def det_int(m):
    # Bareiss fraction-free elimination, exact for integer matrices
    m = [row[:] for row in m]; n = len(m); sign = 1; prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if m[r][k] != 0), None)
            if sw is None:
                return 0
            m[k], m[sw] = m[sw], m[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def orient(P, H, y):
    a = P[H[0]]
    return det_int([[P[i][k] - a[k] for k in range(4)] for i in H[1:]] + [[y[k] - a[k] for k in range(4)]])


def disjoint(P, s, t):
    U = sorted(set(s) | set(t))
    for H in itertools.combinations(U, 4):
        vs = [orient(P, H, P[j]) for j in s]
        vt = [orient(P, H, P[j]) for j in t]
        if all(v == 0 for v in vs + vt):
            continue
        if (all(v >= 0 for v in vs) and all(v <= 0 for v in vt)) or (all(v <= 0 for v in vs) and all(v >= 0 for v in vt)):
            return True
    return False


def vol(P, s):
    a = P[s[0]]
    return abs(det_int([[P[i][k] - a[k] for k in range(4)] for i in s[1:]]))


def solve(P):
    n = len(P)
    simp = [s for s in itertools.combinations(range(n), 5) if vol(P, s) != 0]
    vols = [vol(P, s) for s in simp]
    volP = sum(vol(P, list(s)) for s in Delaunay(np.array(P, float)).simplices)
    m = len(simp); rows = []
    for a in range(m):
        for b in range(a + 1, m):
            if not disjoint(P, simp[a], simp[b]):
                r = np.zeros(m); r[a] = 1; r[b] = 1; rows.append(r)
    cons = [LinearConstraint(np.array(rows), -np.inf, 1),
            LinearConstraint(np.array([[v / volP for v in vols]]), 1 - 1e-12, 1 + 1e-12)]
    res = milp(-np.ones(m), constraints=cons, integrality=np.ones(m), bounds=Bounds(0, 1))
    ch = [i for i in range(m) if res.x is not None and res.x[i] > 0.5]
    exact = sum(vols[i] for i in ch) == volP
    pair_ok = all(disjoint(P, simp[i], simp[j]) for i, j in itertools.combinations(ch, 2))
    return len(ch), m, len(rows), exact, pair_ok


def cyclic(n):
    return [[t, t * t, t ** 3, t ** 4] for t in range(1, n + 1)]


def parab(n, rng):
    while True:
        pts = set()
        while len(pts) < n:
            pts.add(tuple(rng.randint(-6, 6) for _ in range(3)))
        P = [list(x) + [sum(v * v for v in x)] for x in pts]
        if all(vol(P, s) > 0 for s in itertools.combinations(range(n), 5)):
            return P


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    for n in (7, 8, 9):
        cases = [("cyclic", cyclic(n))] + [("parab%d" % k, parab(n, rng)) for k in range(4)]
        for name, P in cases:
            size, m, nconf, exact, pair_ok = solve(P)
            b = 2 * comb(n - 3, 2) - (n - 4)
            print(n, name, "max dissection", size, "bound", b, "simplices", m, "conflicts", nconf,
                  "exact cover", exact, "pairwise disjoint", pair_ok,
                  "OK" if size <= b and exact and pair_ok else "CHECK", flush=True)
