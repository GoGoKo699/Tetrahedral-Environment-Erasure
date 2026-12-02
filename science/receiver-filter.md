# Exact recovery with a receiver flag

Keep the single-use [tetrahedral product-marker isometry](model.md) on four system levels and two bath qubits. The receiver sees the full bath transcript and applies a two-outcome filter. Its success map is a scalar times the identity on the input, including when the input is entangled with an external reference. The denominator is all channel uses. Both bath branches with zero recovery probability and receiver flags that indicate failure contribute zero.

| Bath measurement | Exact receiver-flag yield per use |
| --- | --- |
| Same Pauli basis on each bath qubit | $`1-1/\sqrt3=0.42264973\ldots`$ |
| Optimal one-way LOCC | $`(25-\sqrt{33})/36=0.53487326\ldots`$ |
| Complete separable benchmark | $`5/9=0.55555556\ldots`$ |
| Optimal two-message LOCC | At least $`0.572574609712405\ldots`$, at most `0.574` |
| Optimal separable POVM | $`1/3+4\sqrt3/27=0.58993345\ldots`$ |
| Joint Bell readout | $`1`$ |

Two inter-bath messages suffice to beat both one-way LOCC and the separable benchmark. The continuous separable optimum is strictly higher than the two-message optimum. The two-message interval distinguishes a physically attained yield from a proved upper bound. Neither bath-to-receiver transcript delivery nor the receiver's local flag counts toward the inter-bath message budget.

## From an environment outcome to an exact filter

For a bath outcome with a single system Kraus operator `D`, write $`\lambda=\sigma_{\min}(D)^2`$. If $`\lambda>0`$, the receiver uses $`R=\sqrt\lambda D^{-1}`$ for success and $`\sqrt{I-R^\dagger R}`$ for failure. Then $`R^\dagger R\le I`$ and $`RD=\sqrt\lambda I`$. For $`\lambda=0`$, the entire outcome is assigned to failure. On this dilation both filters are diagonal in the system label basis, with a conditional phase correction included in the successful filter.

For optimality, the Choi operator of the full accepted map has rank one. Every Kraus operator `L` in a successful receiver branch therefore satisfies $`LD=cI`$ for some scalar `c`. The inequality $`\sum L^\dagger L\le I`$ implies $`\sum |c|^2\le\lambda`$. A singular `D` forces every `c` to vanish. This is the same branch optimization used for the antisymmetric channel in [Qutrit-Environment-Memory](https://github.com/GoGoKo699/Qutrit-Environment-Memory), and follows the environment-assisted reversal framework of [Wang, Zhao and Yu](https://arxiv.org/abs/1404.4110).

A rank-one product bath effect $`4\alpha P_a\otimes\overline P_b`$ induces a diagonal `D` with $`|D_{jj}|^2=\alpha(1+a\cdot r_j)(1+b\cdot r_j)`$. Its score is $`\alpha m(a,b)`$, where

```math
m(a,b)=\min_j(1+a\cdot r_j)(1+b\cdot r_j).
```

A separable POVM can be refined into these effects. A receiver with the refined record can reproduce a coarse recovery by using the same instrument for every refinement of the original outcome. Positive refined branches and the rank-one successful Choi operator preserve the upper-bound argument. In LOCC, the final local POVMs can be refined in the same way, with early messages retaining their original content where the extra index is unnecessary. The trace-normalized weights $`\alpha`$ sum to one and completeness yields zero first and mixed Bloch moments.

## The two benchmark measurements

For the same Pauli axis `e` on both baths, the product directions are $`(\pm e,\pm e)`$ with trace weight $`1/4`$. Equal signs give score $`(1-1/\sqrt3)^2`$ and opposite signs give $`2/3`$. The average is $`1-1/\sqrt3`$.

For the $`5/9`$ separable measurement, use the six pairs $`(a,-a)`$ with every signed Pauli axis `a`, each of trace weight $`1/12`$, and the four pairs $`(r_j,r_j)`$, each of trace weight $`1/8`$. The first Bloch moments vanish in each family. Their normalized mixed moments are $`-I_3/3`$ and $`I_3/3`$, respectively, so the equally weighted families yield a complete POVM. Their branch scores are $`2/3`$ and $`4/9`$, giving total $`5/9`$.

## Optimization and verification

- [One-way optimum](receiver-filter/one-way.md) gives an optimal finite POVM and a continuous global upper bound.
- [Two-message protocol and upper certificate](receiver-filter/two-message.md) reduces the problem to a Bloch-ball optimization, gives the explicit adaptive measurement, and explains the certified bound.
- [Separable optimum](receiver-filter/separable.md) gives an analytic inequality valid for every pair of unit Bloch vectors and a complete saturating measurement.

The original [bath-herald problem](heralded.md) has its own acceptance rule. There the bath itself certifies success and the receiver's conditional operation is trace preserving. Both tasks use the same marker channel.

[Run the checks](../verification/README.md).
