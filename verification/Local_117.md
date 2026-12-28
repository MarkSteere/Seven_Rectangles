# A neighborhood where 117 is optimal

Given Claude’s Family C in Section 5 of the paper, independently rotate each square by at most 1/72 radian (about 0.796 degrees) about its center and move each center by Euclidean distance at most 2 in the printed coordinates, where the side length is 230. **Every such arrangement has at most 117 patterns.** Equality holds at C. The conclusion even allows rectangles of different sizes provided that, for each row, the center displacement plus the larger absolute change of its two half-lengths is at most 2.

The following is a computer-assisted proof. It uses only integer arithmetic and finite search. Run `python3 local_117.py` with Python 3.10 or newer. One worthwhile distinction is that the necessary conditions allow every one of the 126 nontrivial patterns individually. The bound comes from incompatibilities between them.

## Numbering and perturbations

Number the 28 nominal unit outward normals in counterclockwise order, starting at the first positive direction from the x-axis. Their owners are rows 7, 6, 5, 1, 3, 2, 4 in the original Family C, repeated four times. In each quarter the first angle is 2 arctan(34/109) plus the corresponding multiple of a quarter-turn. Consecutive normals have determinant greater than 1/36, checked by integer arithmetic. Since sin(t) ≤ t for positive t, no two consecutive normals can exchange order under these rotations. Opposite pairs remain opposite. In particular, indices i through i+13 still lie in an open semicircle. All indices below are modulo 28.

Write the original side conditions as nᵢ·p < hᵢ, with nᵢ unit and hᵢ = nᵢ·cᵢ + 115 for the nominal center cᵢ. The origin remains strictly inside all rectangles, since every nominal center has length below 54. For a witness p of any nonempty pattern, its distance to at least one nominal center is at most 117√2, by adding the center shift and the radius bound for the altered rectangle. The diameter of the nominal centers is √2512. Thus the distance to every nominal center is less than 216, since 117√2 < 165.5 and √2512 < 50.2. The change of each signed slack hᵢ − nᵢ·p is therefore strictly less than 2 + 216/72 = 5. Here the norm of the change in each unit normal is at most the absolute angle change.

## Necessary conditions for each pattern

For a nontrivial pattern select all four sides of every included rectangle as inside constraints. For each excluded rectangle select one strictly violated side as an outside constraint. The outside normals must be in a common open semicircle, since each actual outside normal has positive dot product with p. The script enumerates these selections. The tests that follow can discard a selection, leaving other selections for the same pattern.

For three normals in counterclockwise order i, j, k within an open semicircle, write

    A = det(nⱼ,nₖ),  B = det(nᵢ,nₖ),  C = det(nᵢ,nⱼ).

All three numbers are positive and A nᵢ − B nⱼ + C nₖ = 0. Define F = A hᵢ − B hⱼ + C hₖ and W = A + B + C. Substituting signed slacks for h in F gives the same number. Two possible requirements follow.

* When i and k are inside and j is outside, the nominal value must satisfy F > −5W. For the actual rectangle data, using the actual determinants and offsets, the corresponding expression must be strictly positive.
* When i and k are outside and j is inside, the nominal value must satisfy F < 5W. The actual expression must be strictly negative.

These follow directly from the signs of the three actual slacks, the bound on their changes, and the positive coefficients. To check nominal comparisons the script multiplies through by the product of the three positive normal denominators. The sign required for each actual triple is recorded separately.

## Finite search

The nominal tests leave 482 selections for the 126 nontrivial patterns. Any pair of selections that require opposite signs for an actual triple is incompatible. For 118 patterns in total one would need at least 116 nontrivial patterns, hence 116 mutually compatible selections, one per pattern. A branch-and-bound search excludes this.

Each search state holds one row of remaining selections per undecided pattern and an allowance for omitted rows. Each empty row consumes one omission. A row containing a selection with no conflicts can be satisfied immediately. For a remaining row the search branches over its selections, deleting incompatible selections elsewhere, and also tries omitting the row if the allowance permits. The order of branching affects only the running time. The search uses no assumption that all compatible selections are realizable.

This proves a local bound. It leaves open the maximum for seven congruent squares in unrestricted positions.
