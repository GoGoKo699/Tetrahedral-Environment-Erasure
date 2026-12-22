# A bound on every distributed readout

The [phase reduction](../split-records.md) forces perfect discrimination of $`w_k\otimes\chi_\lambda`$. Use the [marker conventions](../split-records.md) with $`s=\sqrt3`$. Write the grouped measurement effects on the augmented laboratories as $`N_k`$. Each effect is between zero and identity and accepts its own normalized signal with certainty. It therefore dominates the projector on that signal. Compress on both ancillary zeros to get

```math
\begin{aligned}
E_k&=\langle 00|N_k|00\rangle\succeq\lambda |w_k\rangle\langle w_k|,\\
\sum_k E_k&=I_8,\qquad E_k^\Gamma\succeq0.
\end{aligned}
```

Here $`\Gamma`$ transposes the first marker qubit only. The last condition holds for every LOCC protocol because each effect is separable across the two laboratories, and more generally for any measurement with positive partial transpose (PPT) on them.

Represent the second markers by columns of $`B^{1/2}`$. Use the Fourier basis $`V`$ defined in [the protocol](interactive.md) on the second space. With the first qubit outermost and indices starting at zero, the north-pole signal $`w_0`$ has its only nonzero entries at $`(0,1,6)`$, in order

```math
v=(\sqrt{\sqrt3-5/4},-1/2,\sqrt{2-\sqrt3})^T.
```

This follows by substituting $`w_0=-t_0 b_0+\sum_{j=1}^3 t_j b_j`$, where juxtaposition denotes a tensor product. The paired tetrahedral rotations carry $`w_0`$ to each $`w_k`$ up to a phase.

The [exact witness](../../verification/split_records/ppt.py) specifies $`8\times8`$ matrices $`H,R,J=H-R^\Gamma`$ by blocks of size at most three. It verifies by leading principal minors that $`R,J`$ are positive definite. The common matrix $`H`$ commutes with the paired tetrahedral rotations. The blocks indexed by $`K`$ in the script are eigenspaces for the cyclic rotation paired with $`\mathrm{diag}(1,\omega)`$ on the first qubit. The other generator is $`Q`$ from [the qubit rotations](interactive.md) paired with the permutation $`(01)(23)`$, represented on the Fourier basis by $`1\oplus (2\mathbf1\mathbf1^T/3-I_3)`$. The script checks this commutator exactly. Rotate $`J`$ by the corresponding local unitaries and $`R`$ by the same unitaries with the first conjugated. Then $`H=J_k+R_k^\Gamma`$ for every $`k`$.

The discarded term is nonnegative because $`\mathrm{Tr}(R_k^\Gamma E_k)=\mathrm{Tr}(R_k E_k^\Gamma)\ge0`$. Consequently

```math
\begin{aligned}
666648=\mathrm{Tr}H
&=\sum_k\mathrm{Tr}(H E_k)\\
&\ge\sum_k\mathrm{Tr}(J_k E_k)\\
&\ge4\lambda\langle w_0|J|w_0\rangle.
\end{aligned}
```

The script checks $`\langle w_0|J|w_0\rangle\gt 200002.5`$ by rational enclosures. The same fixed constant bounds the supremum, giving $`\lambda_*\le666648/800010\lt 0.8333`$. The certificate uses a relaxation. It cannot rule out $`3/4`$, as [separable feasibility](separable.md) already holds there.

[Return to the bounds](../split-records.md)
