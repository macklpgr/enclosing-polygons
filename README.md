# Smallest enclosing copies of triangles and regular polygons

[Read the paper](paper/main.pdf) · [TeX source](paper/main.tex) · [Check output](checks/expected.txt) · [Citation](#citation)

Draw n independent uniform points in a convex polygon K. A smallest similar copy covering them may turn slightly and stick out. Let Pₙ(K) be the probability that some minimiser fits inside K and p(K) its limit as n grows.

The starting point is [Vamshi Jandhyala’s preprint](https://hexagonmath.org/2612.02586v1). It establishes existence and gives integral formulas. The new paper starts at those formulas. It treats translations, rotations and positive uniform dilations. The event asks whether **some** minimum-scale copy fits.

## New notes · 17 December 2026

[Enclosing ellipses and the disk limit](notes/ellipses.pdf) gives the same limiting probability for every fixed noncircular ellipse, $2/(\pi\sqrt3)\approx0.36755$. When the axis ratio instead tends to one as $e^{2b/n}$, the limiting probability starts at $1/2+2b/3+o(b)$ as $b$ increases from zero. The note also treats convex bodies with real analytic boundary in every dimension $d\ge2$.

[When parallel sides cease to be parallel](notes/parallel.pdf) gives the exact jump when parallel pairs are broken. For quadrilaterals with no parallel sides approaching a square, the large-sample limit tends to $1/6$. For the square itself it is $1/4$.

These are separate AI-generated supplements. [Proofs, checks and scope](notes/README.md) · [Updates to the joint-growth paper](https://github.com/macklpgr/polygon-disk-transition/tree/main/notes)

## Results in the original paper

- **Triangles.** The exact range is [13/48, 25/72). Only the equilateral triangle attains the minimum. Normalised squared side lengths lie on a disk. On each circle about its centre, the two isosceles shapes give the sharp lower and upper bounds in Proposition 3.
- **Regular polygons.** Equation (5) is a sum of ⌊(q−1)/2⌋ cotangent terms. With n tending to infinity first, the probabilities decrease separately through odd and even q, with every odd value from five onwards smaller than its two even neighbours. The common limit is L = 17/192 + (log 2)/12 ≈ 0.1463039317. Equation (8) bounds the error after the cubic term by 6/q⁴ for q ≥ 6.
- **Order of limits.** Sending q to infinity first gives the disk probability n/(2n−1), hence 1/2 as n grows. The limit is also 1/2 whenever n and q both grow with n = o(q²). Theorem 7 proves this using a uniform estimate for any planar convex body between two concentric disks of radii 1−ε and 1. For 0 < x = nε ≤ 1 the error relative to the disk probability is O(√ε + x(1 + log(1/x))).
- **All convex polygons.** If the vertices have coordinates in a real subfield, p(K) belongs to that same field. In particular rational vertices give a rational answer.
- **Rectangles.** At short-to-long ratio z, the limiting probability is 1/4 − (1−z²)²/12. It increases strictly from the limiting value 1/6 to the square’s 1/4. Jandhyala’s Table 2 already gives 13/64 for the 2 by 1 rectangle.

The triangle result proves Conjecture 4 of the source. The finite sum and its limit answer the regular polygon questions in Section 9. Jandhyala anticipated the difference between the iterated limits in Section 6. The disk calculation follows [abacaba’s answer on Mathematics Stack Exchange](https://math.stackexchange.com/a/4802849), with the angular integral evaluated in full here. The paper leaves open the joint behaviour when n is comparable to or grows faster than q². It does not establish a general limit for fixed smooth bodies or higher dimensions.

## Reproduce

Use Python 3.10+, SymPy, a POSIX shell and pdfLaTeX with TikZ and the packages in [the preamble](paper/main.tex). Tested with CPython 3.10.9, SymPy 1.11.1 and TeX Live 2026. From this directory run

    shasum -a 256 -c SHA256SUMS
    sh scripts/check.sh
    sh scripts/build.sh

The check script compares both programs with [the recorded output](checks/expected.txt).

- [verify.py](checks/verify.py) uses only the Python standard library. Rational intervals from Machin’s identity, alternating Taylor bounds and the series for log 2 certify the small cases and numerical inequalities on page 7. A separate floating-point evaluation sums the four-direction contributions in (4) using the antiderivative in Section 7 of Jandhyala’s paper. It checks (5) for q = 3 through 20 without using the triple or angle sums. The program also tests (8) numerically to q = 1000 and checks the [figure data](paper/data.tex). To regenerate that file run `python3 checks/verify.py --figure`.
- [algebra.py](checks/algebra.py) checks the absolute moment, the sharp triangle bounds, the angle sums, the endpoint derivative in Lemma 6, five small regular polygons, the disk contact Jacobians and integrals, and the rectangle calculation.

The proofs start from the cited results. The numerical and symbolic checks supplement the arguments for the infinite comparisons, the uniform error bound and the field theorem. The build script uses a temporary directory and replaces only the PDF. Other TeX versions may produce different bytes.

## Further checks

[The Lean supplement](lean/README.md) proves the range and unique minimum from the piecewise formula for the triangle probability. The probability calculation and the regular-polygon limit remain written proofs.

[A second calculation of the limit](checks/limit.md) integrates over continuous directions directly. To compare both answers, run `python3 -B checks/independent.py` with NumPy, SymPy and mpmath. It checks 30,385 triangle shapes using rational arithmetic, integrates the four heights numerically for 14 polygon orders and evaluates the limiting integral by quadrature. The two numerical checks are approximate.

For the case where the number of points grows like the square of the number of sides, see [When does a regular polygon behave like a disk?](https://github.com/macklpgr/polygon-disk-transition).

## Status

This is a primarily AI-generated preprint prepared for Mack Grenfell. AI systems contributed to mathematical derivation, writing, code, and checking. Mack Grenfell reports human checks of earlier work. The later arguments and these additional checks are AI-generated and have received AI checks only. This paper has not been peer reviewed. No priority claim is made.

## Citation

[Mack Grenfell](https://orcid.org/0009-0009-6690-5121) (contributor). *Smallest enclosing copies of triangles and regular polygons*. Preprint, 2026. [hexagon:2612.03104v1](https://hexagonmath.org/2612.03104v1).

The text is primarily AI-generated. The [citation file](CITATION.cff) lists names for contributor credit only.

[GitHub v1](https://github.com/macklpgr/enclosing-polygons/releases/tag/v1) · [Source and checks at `b086cf0e4fe4`](https://github.com/macklpgr/enclosing-polygons/tree/b086cf0e4fe45cef9904d4da28f7c3ab64599c20) · [Original release PDF](https://github.com/macklpgr/enclosing-polygons/releases/download/v1/enclosing-polygons.pdf)

SHA-256 of the release PDF

`d09e47f1cec220836435ec050909eadb69ee978af7ddc523f0d112f5faed9b6d`
