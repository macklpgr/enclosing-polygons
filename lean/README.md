# Triangle range and equality in Lean

[Triangle.lean](Triangle.lean) starts at the piecewise formula for the absolute moment in Section 2 of the [paper](../paper/main.pdf). The coordinates are squared side lengths divided by their sum. A largest coordinate is placed last. The strict Heron inequality excludes degenerate triangles.

* `Enclosing.bounds` proves the lower and strict upper bounds and identifies equality at the lower endpoint.
* `Enclosing.full_range` proves that the image is exactly $[13/48,25/72)$. Every value occurs on the isosceles radius. The proof applies the intermediate value theorem to polynomial equations on the two pieces separately.

Both proofs concern the real function in the file. The link to the enclosing probability uses Jandhyala’s Corollary 2 and the integration in the paper. Those steps, the fixed-radius comparisons and the regular-polygon results are outside this formalisation.

## Replay

Use Lean 4.24.0 with [Mathlib at the tested revision](https://github.com/leanprover-community/mathlib4/tree/f897ebcf72cd16f89ab4577d0c826cd14afaafc7). From the repository root, with a compiled checkout of that revision in `MATHLIB_ROOT`, run

~~~sh
source_file="$PWD/lean/Triangle.lean"
(cd "$MATHLIB_ROOT" && lake env lean "$source_file")
~~~

The last two commands in the file report the axiom dependencies. Both results use only `propext`, `Classical.choice` and `Quot.sound`.

## Ellipse geometry

[Ellipse.lean](Ellipse.lean) checks three steps in [the ellipse calculation](../notes/ellipses.pdf).

* **harmonic** proves that the modulus of the weighted second harmonic equals the length of the sum of the three unit directions when the weights sum to one and balance the directions.
* **same_roots** shows that two triples of unit complex numbers with product one and the same sum have the same possible entries. The statement tests the first entry of the second triple. The others follow by permutation.
* **enclosure** proves that the sum has norm strictly below one exactly when the three signed planar minors are positive, for a positively oriented triple.

The change of variables, the count of six preimages, the volume calculation, the limiting probabilities and the nearly circular regime remain written arguments. The geometric lemmas use only the three standard axioms listed above. To check their statements and dependencies use the same replay command with *Ellipse.lean* in place of *Triangle.lean*.
