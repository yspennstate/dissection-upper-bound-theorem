# An upper bound theorem for dissections of convex polytopes

[Paper (PDF)](main.pdf)

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24805435

Paper: `main.tex`, `main.pdf`. Scripts: `code/`.

A dissection of a convex d-polytope is a set of d-simplices spanned by its vertices, with disjoint interiors, whose
union is the polytope. Unlike in a triangulation, two simplices need not meet in a common face.

De Loera, Santos and Takeuchi bounded the size of a dissection of a 3-polytope with n vertices by C(n-2,2), and asked
for the correct upper bound in dimension d >= 4. The paper proves that for d >= 3 and n >= d+2 a dissection has at
most N_{d+1}(n) - (n - d) simplices, where N_{d+1}(n) is the number of facets of the cyclic (d+1)-polytope with n
vertices, and that the bound is attained. For d = 4 the bound is (n-4)^2. For triangulations a bound of this form also
follows from a theorem of Adiprasito and Sanyal on simplicial balls, given the generalized lower bound inequalities
for the boundary sphere.

The scripts use exact rational arithmetic and are not part of the proofs.

- `code/exact_cells.py` (standard library only) checks the attaining construction for d = 4 and n = 7..12. It counts
  the facets of the cyclic 5-polytope that are visible and invisible from the projection point.
- `code/exact_ilp.py` (numpy, scipy) computes the largest dissection of the projected polytope for n = 7 and 8 by
  integer programming. Disjointness of interiors is decided by exact separating hyperplanes, and the optimum's volume
  and disjointness are checked exactly.
- `code/maxdiss_exact.py` (numpy, scipy) computes, with the same exact tests, the largest dissections of the cyclic 4-polytope and of random 4-polytopes
  with vertices on a paraboloid, for n = 7, 8 and 9. `exact_ilp.py` imports `exact_cells.py`; run the scripts from `code/`.
  Their outputs are the `.out` files.

`CREDITS.md` lists the results of others that the paper uses.
