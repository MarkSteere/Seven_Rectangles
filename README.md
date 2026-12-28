# Seven rectangles realize at most 121 patterns

**Mark Steere (with AI assistance)** · Preprint v1.0 · 28 December 2026

[Read the paper](Seven_Rectangles.pdf) · [LaTeX source](Seven_Rectangles.tex) · [Verification files](verification/) · [Interactive diagram](Seven_Patterns.html)

Seven rectangles give a point seven yes-or-no questions. Which rectangles contain it? There are 128 conceivable answers. **At least seven answers must be missing**, even when the rectangles can have arbitrary sizes and orientations. Seven identical 48 × 54 rectangles attain the bound of 121.

This rules out a Venn diagram made of seven rectangles, a question Jeremy Carroll raised in [Drawing Venn Triangles](https://shiftleft.com/mirrors/www.hpl.hp.com/techreports/2000/HPL-2000-73.pdf) in 2000. Six is the largest number of congruent squares that can realize every pattern. A pattern counts once even if it occurs in several separate regions. Points on boundaries are excluded.

## What the paper proves

- Sections 1–4 give a proof by hand and a construction using rational coordinates.
- Section 5 gives six congruent squares with 64 patterns and seven congruent squares with 117.
- Sections 6–8 determine the maximum for every aspect ratio when one rectangle is rotated in seven equally spaced steps about a common point. The possible maxima are 100, 107, 114 and 121. The full 121 occurs precisely between two thresholds, approximately 1.091723 and 1.177470, with both endpoints excluded.
- Section 9 proves that small independent changes to the seven-square example cannot improve its count.
- Section 10 discusses related work, credits and verification.

## Related work

Joshua Wicoff’s [preprint on seven congruent squares](https://hexagonmath.org/pdf/2612.10021v1), dated 27 December 2026, reports a computer-assisted proof of the exact global maximum of 117. It also concludes that the largest independent family of congruent squares has size six. We have not independently verified his computation.

The two approaches have a common radial ordering and an equivalent count of 91 target patterns. This paper gives an explicit potential on five integers to bound the number of marked exchanges by 84. Wicoff also cites a manuscript on seven rectangles as unpublished. We have not reviewed it and make no priority claim.

## Reproduce the results

Download the repository and run the following commands with Python 3.10 or later. Only the standard library is required.

```sh
cd verification
python3 run_checks.py
```

Compare the output with [expected_output.txt](verification/expected_output.txt). The six numerical thresholds are displayed as decimals, with exact expressions checked in the code.

| Check | Purpose |
| --- | --- |
| `check_points.py` | Verifies explicit rational witnesses in the CSV files. |
| `cuts.py` | Checks the 28 vertical lines in Section 4. |
| `slabs.py` | Recounts the fixed examples by exact vertical subdivision. |
| `potential.py` | Tests the local inequalities for the finite range relevant to rectangles. |
| `sevenfold_steps.py` | Checks the two tables in Section 6 by subdividing 7,332 cells. |
| `full_arrangement.py` | Repeats the computation using a different parameterization and 120,582 cells. |
| `five_crossings.py` | Checks the direct construction throughout the open interval for 121. |
| `local_117.py` | Checks the local upper bound described in [Local_117.md](verification/Local_117.md). |

The fixed examples in `data.py` use the paper’s coordinates. A is the rectangle construction in Section 4. B is an additional example of seven rectangles of different shapes. Each CSV row gives a mask, two coordinate numerators and a common positive denominator. Row i of the geometry table has bit value 2^(i−1).

Download [Seven_Patterns.html](Seven_Patterns.html) and open it locally in a browser. Select an arrangement, then select a pattern or a region. For the rotated families, button j+1 corresponds to normal label j. The drawing uses screen precision.

To rebuild the paper, run `tectonic Seven_Rectangles.tex` in the repository root. [SHA256SUMS](SHA256SUMS) records the exact distributed files. Rebuilding the PDF can change its binary metadata.

## Contributions

Mark Steere selected the problem and coordinated the work. OpenAI’s Astra generated the upper-bound proof, the six-square example, the enumerations, the interpolation certificate, the local bound and the manuscript. Anthropic’s Claude checked the upper-bound proof, found the rectangle and seven-square constructions and conjectured the six thresholds. The mathematical proofs and code were AI-generated. Independent human verification and peer review are pending.
