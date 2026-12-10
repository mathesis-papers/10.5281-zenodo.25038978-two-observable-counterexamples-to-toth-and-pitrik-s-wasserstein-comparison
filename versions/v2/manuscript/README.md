# Two-observable counterexamples to Tóth and Pitrik's Wasserstein comparison conjecture

Haobo Ma — ChronoAI Pte Ltd, Singapore.
Wenlin Zhang — National University of Singapore; ChronoAI Pte Ltd, Singapore.

For x in [0,1], the note gives commuting four-dimensional states and two real
symmetric observables with exact modified squared costs 2x (separable) and
x (unrestricted). The states have full rank when x<1, and the comparison in
Conjecture 1, Eq. (98), Section III.C.1, page 10 of
[Tóth–Pitrik, arXiv:2506.14523v6](https://arxiv.org/abs/2506.14523v6)
fails for every x>0. The note proves exactness of the PPT relaxation for this
family and gives an explicit range of third-observable coefficients preserving
the strict comparison. Its decomposition cost is zero.

Build with Tectonic 0.17.0:

```sh
tectonic note.tex
```

Alternatively, use a LaTeX installation with Latin Modern, AMS packages,
geometry, hyperref, xurl and microtype:

```sh
pdflatex -interaction=nonstopmode -halt-on-error note.tex
pdflatex -interaction=nonstopmode -halt-on-error note.tex
```

The bibliography is inline and no external figures are required.

Run the exact matrix calculations with Python 3 and its standard library:

```sh
python3 verify_note.py
```

The JSON output agrees with `verification.json`. All arithmetic uses
`fractions.Fraction`; there is no numerical tolerance or optimization solver.
The calculations cover the explicit 4-by-4 and 16-by-16 matrices, the fixed
positive decomposable certificate, the four operator block identities,
coupling marginals and costs, annihilation of the zero-cost self vectors,
and zero observable expectations in the block Y bases.

The parameter couplings are affine in x and the cost matrix is affine in
u=t². The checker verifies all four cost coefficients, ordered as
(1, x, t², x*t²), and both affine marginal coefficients. It does not infer
parameter identities from a sampled grid. The written proofs supply positivity,
parameter ranges, attainment and the optimization conclusions.

The declaration `result` in the
[pinned Lean source](https://github.com/the-omega-institute/trureturing/blob/a272489fd236833b75aed1ec650f8e44466e6ef0/D5/S3/Quantum/Information/SeparableWassersteinComparisonRefutation.lean)
proves the negation of the universal comparison using x=1/2 and t=1/4.
Its supporting declarations establish the decomposable certificate and the
bounds 15/16 and 9/16 for the modified squared costs. The exact parameter
formulas, PPT equality, scalar commutant and zero decomposition cost have
written proofs in the note. The original fixed example and the parameter
identities each have corresponding exact calculations in the checker.

Copyright © 2026 Haobo Ma and Wenlin Zhang.
Licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
(CC BY 4.0). The licence identifier is `cc-by-4.0`.
