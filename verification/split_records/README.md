# Checking the split-record bounds

The [scientific account](../../science/split-records.md) asks how weak a shared qubit pair can be while all outcomes restore the input and its reference. The scripts below contain the certificate data. They require no optimization solver, network connection or generated input files.

Run from this directory with Python 3, SymPy and mpmath. The checks use assertions, so leave Python optimization disabled. The tested versions are Python 3.12, SymPy 1.14 and mpmath 1.3.

```sh
python3 check_pilot.py
python3 locc.py
python3 reconstruct.py
python3 check_tetra_sep.py
python3 ppt.py
```

## What is verified

- [check_pilot.py](check_pilot.py) verifies the phase Gram identity, the Hadamard form and rank inequality for the B-first obstruction, and the [two-message construction](../../science/split-records/bell.md). It checks exact inequalities at $`11/16`$ and isolates the positive root giving the restricted optimum. Its variable $`D`$ is the coefficient of $`r`$ in the seed difference.
- [locc.py](locc.py) specifies both matrices for the [four-message protocol](../../science/split-records/interactive.md). It derives the Fourier convention from path coordinates, solves for 72 upper-triangle entries and ten diagonal-compression parameters, checks every equality and proves positivity by leading principal minors. The resulting larger Schmidt probability is $`1/2+34819\sqrt2/200000`$.
- [reconstruct.py](reconstruct.py) imports those two matrices and independently implements the physical maps at 70 decimal digits. It checks local completeness, all 384 corrected operators and the four row probabilities. The tolerance $`10^{-54}`$ is a numerical diagnostic. The algebraic proof uses the exact identities in the preceding script.
- [check_tetra_sep.py](check_tetra_sep.py) constructs the [separable measurement](../../science/split-records/separable.md) at $`4/5`$ using the standard library alone. It checks every seed, solves all 82 orbit equations, verifies all 25 positive weights and checks the phase probabilities in exact arithmetic. These effects do not specify an LOCC protocol.
- [ppt.py](ppt.py) verifies the [upper bound](../../science/split-records/upper.md). Exact block minors, a symmetry check and rational enclosures give $`\lambda_*\le666648/800010`$.

## Independent check of the rank obstruction

The first script also computes the principal minors $`D_i`$ obtained by deleting row and column $`i`$ of $`G(q)`$. Their differences satisfy

```math
\begin{aligned}
D_i-D_j&=12(q_i-q_j)A_{ij},\\
A_{ij}&=1+s\sum_l q_l^2-(1+s)(q_i+q_j).
\end{aligned}
```

If all four minors vanished, every unequal pair of probabilities would have a fixed sum. Thus at most two distinct values occur. Equal probabilities give the full-rank $`B`$. Two pairs of equal probabilities give $`A_{ij}\ge(2-s)/4\gt0`$ for an unequal pair. In the remaining case take $`q=(1-3b,b,b,b)`$. Then $`A_{01}=2b(1-2s+6sb)`$. At $`b=0`$ some off-diagonal magnitude is $`s\gt1`$, violating positivity. The other root gives $`D_0=(24s-41)/27\ne0`$.

[Return to the verification guide](../README.md)
