# Exact reversal, dimension and measurement resources

## Bell readout

Use vectorization $`\operatorname{vec}(|u\rangle\langle v|)=|u\rangle|\bar v\rangle`$. The bath markers are $`\operatorname{vec}(P_j)`$. The Bell basis consists, up to phase, of $`\operatorname{vec}(I)/\sqrt2`$ and $`\operatorname{vec}(\sigma_k)/\sqrt2`$. The marker amplitudes in this basis are

```math
\tfrac1{\sqrt 2},
\quad \tfrac{r_{jx}}{\sqrt 2},
\quad \tfrac{r_{jy}}{\sqrt 2},
\quad \tfrac{r_{jz}}{\sqrt 2}.
```

They have squared moduli $`1/2,1/6,1/6,1/6`$ for every $`j`$. The outcome Kraus operator on the system is diagonal in $`j`$, with these amplitudes on the diagonal. Each is therefore a scalar times a known diagonal unitary. Its inverse restores the unknown input on that outcome. This branch identity also preserves every correlation with an untouched reference.

Label the system basis by two binary digits, with the tetrahedral signs ordered $`+++, +--, -+-, --+`$. The phases to undo are the characters implemented by $`I,Z\otimes I,I\otimes Z,Z\otimes Z`$. The measurement circuit is an inter-bath CNOT, a Hadamard on its control, and local computational readout of the two qubits. The outcome label takes two bits.

## Why three levels always suffice locally

Take any finite sequence of finite-dimensional bath fragments and at most three normalized pure conditional markers. Their first-fragment reduced density matrices are $`\rho_1,\rho_2,\rho_3`$, with an unused difference set to zero for fewer labels. Form

```math
X=(\rho_2-\rho_1)+i(\rho_3-\rho_1).
```

Since $`X`$ is traceless, zero is the average of its diagonal entries in any basis. Those entries are in its numerical range, which is convex by the Toeplitz–Hausdorff theorem. Pick a unit vector whose diagonal entry is zero and compress to its orthogonal complement. The compression is still traceless. Iterating constructs an orthonormal basis in which both Hermitian differences have zero diagonal.

Measuring the first fragment in that basis yields probabilities independent of the system label. After each nonzero outcome, the remaining markers are again normalized and pure. Repeat with outcome-dependent bases on the remaining fragments. At the final readout, the amplitude of each nonzero transcript has the same modulus for all labels, so a known diagonal phase correction reverses it. For product markers, every fragment has its own locally flat basis and the bases can be chosen before any measurements.

At four levels, the tetrahedral example has exact Bell recovery and a [strict separable fidelity bound](measurements.md). Thus four is the first system dimension for a joint-versus-local separation for finite pure-marker dephasing. The argument uses the simultaneous zero-diagonal fact also stated in Proposition 13(b) of [Damm and Faßbender](../references/RELATED_WORK.md).

## Necessary resources in the four-level example

In a circuit model with free local gates, local measurements and classical communication on the bath, an initially unentangled apparatus with no quantum communication needs at least one inter-bath entangling gate. Zero such gates give an LOCC measurement and obey the strict fidelity bound. The Bell circuit attains one.

At least four different bath messages are needed for exact recovery. For each message, the bath induces a trace-nonincreasing system map with diagonal Kraus operators $`D_\ell`$. If the combined recovered channel is the identity, positivity of its rank-one Choi matrix forces each composed Kraus operator $`R_kD_\ell`$ to be a scalar identity. In any nonzero branch at least one such scalar is nonzero. The corresponding $`R_k`$ is invertible, forcing all the $`D_\ell`$ for that message to be proportional. The original channel has Choi rank four, equal to the rank of its marker Gram matrix. A sum of single-Kraus message branches therefore needs at least four terms. The Bell readout meets that alphabet bound.

## Stability of the fidelity separation

Let $`W`$ be an isometry on the same input and output spaces with $`\|W-V\|_\infty\le\delta`$. On any pure reference-extended input, the two output vectors differ by at most $`\delta`$ in Euclidean norm, so their half trace distance is at most $`\delta`$. Purification gives the same bound for mixed inputs. A fixed measurement and conditional correction preserve this upper bound on output distance. Consequently the Bell protocol on $`W`$ still has entanglement fidelity at least $`1-\delta`$, and every separable protocol on $`W`$ has fidelity at most $`1-[6(1+1/\sqrt6)]^{-1}+\delta`$. The gap is positive for $`\delta<[12(1+1/\sqrt6)]^{-1}`$.
