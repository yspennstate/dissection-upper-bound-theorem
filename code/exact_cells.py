"""Exact count of the facets of C(n,5) (moment points t=1..n) not visible from the
viewpoint p = barycenter(x(1),x(2),x(3)) - eps*e5 of RESULT_CYCLIC_CAP.
Central projection from p sends these facets to the cells of the claimed
triangulation; their number should be 2*C(n-3,2) - (n-4) = (n-4)^2.
Also checks that every vertex lies on some invisible and some visible facet."""
import itertools, sys
from fractions import Fraction as Fr
from math import comb


def det(m):
    m = [row[:] for row in m]; n = len(m); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            m[c], m[p] = m[p], m[c]; d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            for k in range(c, n):
                m[r][k] -= f * m[c][k]
    return d


def run(n, eps):
    X = [[Fr(t) ** k for k in range(1, 6)] for t in range(1, n + 1)]
    bary = [sum(X[i][k] for i in range(3)) / 3 for k in range(5)]
    p = bary[:]; p[4] -= eps
    inv = vis = 0
    on_inv = set(); on_vis = set()
    for S in itertools.combinations(range(n), 5):
        base = X[S[0]]
        rows = [[X[i][k] - base[k] for k in range(5)] for i in S[1:]]
        a = lambda y: det(rows + [[y[k] - base[k] for k in range(5)]])
        vals = [a(X[j]) for j in range(n) if j not in S]
        if not (all(v > 0 for v in vals) or all(v < 0 for v in vals)):
            continue
        sgn = 1 if vals[0] > 0 else -1  # inward orientation
        ap = sgn * a(p)
        assert ap != 0
        if ap > 0:
            inv += 1; on_inv.update(S)
        else:
            vis += 1; on_vis.update(S)
    return inv, vis, len(on_inv) == n and len(on_vis) == n


if __name__ == "__main__":
  for eps in (Fr(1, 2), Fr(1, 10), Fr(1, 100), Fr(1, 1000)):
    for n in range(7, 13):
        inv, vis, allv = run(n, eps)
        tot = 2 * comb(n - 3, 2)
        print("eps", eps, "n", n, "facets", inv + vis, "expected", tot, "invisible", inv,
              "(n-4)^2", (n - 4) ** 2, "visible", vis, "n-4", n - 4, "every vertex on both", allv,
              "OK" if (inv + vis == tot and inv == (n - 4) ** 2 and vis == n - 4 and allv) else "MISMATCH",
              flush=True)
