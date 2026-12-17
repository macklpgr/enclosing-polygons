# Research supplements

17 December 2026 · Mack Grenfell, contributor

* [Enclosing ellipses and the disk limit](ellipses.pdf) · [TeX](ellipses.tex). Theorem 2 gives the limit for real analytic convex bodies in any dimension at least two, and for $C^2$ bodies under its hyperplane condition. In particular the axis lengths of an ellipsoid matter only through their multiplicities. Theorem 3 treats ellipses approaching a disk, including the initial rise above $1/2$ and the consequence for polygons.
* [When parallel sides cease to be parallel](parallel.pdf) · [TeX](parallel.tex). The contribution lost when a parallel pair is broken has a projected-area formula. Breaking all parallel pairs reverses the comparison between odd and adjacent even regular polygons.

Both notes build on [Jandhyala’s paper](https://hexagonmath.org/2612.02586v1) and the [original polygon preprint](https://hexagonmath.org/2612.03104v1). They are separate, AI-generated research notes with independent AI checks. They have no external peer review. The probability arguments are written proofs. [The Lean file](../lean/README.md#ellipse-geometry) covers three geometric results.

## Reproduce

From the repository root use Python 3 with NumPy and SymPy, and pdfLaTeX with the packages listed in the source. The builds here used TeX Live 2026. Different tool versions can change the PDF bytes. These commands leave the archived PDFs untouched.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B checks/ellipses.py
python3 -B checks/parity.py
sh notes/build.sh
~~~

The ellipse check integrates the three angular minors directly at four quadrature orders and checks the slice volume symbolically by differentiating a standard integral. The quadrature is approximate. The parity check uses exact rational intervals for the finite orders and checks the two bounds used for all larger orders.
