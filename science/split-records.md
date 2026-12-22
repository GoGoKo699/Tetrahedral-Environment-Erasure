# Recovering a classical phase from two separated records

**One shared qubit pair suffices even when it carries less than one ebit.** The bath holders can trade messages to use the weaker pair. In either one-way order the same pair fails.

Here the joint readout is fixed by the phase geometry. This gives a different test from the [two-qubit bath](model.md) and its [receiver filter](receiver-filter.md). The second marker spans four dimensions, and the receiver must restore the input and every reference on every outcome. There is no success flag.

## The cost and the open interval

For each of four paths send $`|j\rangle`$ to $`|j\rangle|t_j\rangle_A|b_j\rangle_B`$. The first markers are tetrahedral qubit states. The unit second markers have real pairwise overlap $`\sqrt3/2`$. The bath holders may perform finite-round local operations and classical communication (LOCC) and send a classical result to the system receiver. Their only shared resource, with $`1/2\le\lambda\le1`$, is

```math
|\chi_\lambda\rangle=\sqrt{\lambda}|00\rangle+
\sqrt{1-\lambda}|11\rangle.
```

Let $`\lambda_*`$ be the supremum of feasible larger Schmidt probabilities. A larger value means a weaker resource. We count messages between the holders separately from their final message to the receiver. The bounds are

```math
\frac12+\frac{34819\sqrt2}{200000}
\le\lambda_*\le\frac{666648}{800010}\lt0.8333.
```

| Readout | Guarantee |
|---|---|
| A finishes first | Exactly $`\lambda=1/2`$ |
| B finishes first | Impossible even at $`\lambda=1/2`$ |
| [Two inter-bath messages](split-records/bell.md) | Feasible at $`11/16`$ and up to about $`0.688943`$ in a specified Bell family |
| [Four inter-bath messages](split-records/interactive.md) | Feasible at the lower endpoint, about $`0.74620751`$ |
| [Separable measurement](split-records/separable.md) | Feasible at $`4/5`$ |
| [Positive partial transpose](split-records/upper.md) | Gives the upper bound for every LOCC protocol |

**Can finite-round LOCC work at $`3/4`$?** This remains open. Separable effects already suffice there, so an impossibility proof must use a stricter constraint. The restricted Bell family fails there, and the four-message protocol exceeds that family's optimum.

## From phase recovery to four orthogonal signals

Set $`s=\sqrt3`$, $`\omega=e^{2\pi i/3}`$ and choose the gauge

```math
t_0=(1,0)^T,\qquad
t_{1+j}=(1,\sqrt2\omega^j)^T/s,\quad j=0,1,2.
```

Any tetrahedron admits this convention after relabeling, a qubit unitary and column phases. Define $`T=[t_j]`$, $`C=T^\dagger T`$, $`Z_{ij}=C_{ij}/|C_{ij}|`$, $`B=[\langle b_i|b_j\rangle]`$ and $`M=[t_j\otimes b_j]`$. We use the marker Gram convention throughout. The system Schur matrix is the transpose of the marker Gram. Since $`C^2=2C`$ and $`Z=I+s(C-I)`$,

```math
M^\dagger M=C\circ B=Z^\dagger Z/4,\qquad
(Z/2)^{-1}=Z-2I.
```

A bath measurement refined into bras gives diagonal system Kraus operators $`D`$. If the receiver restores every input, the corrected channel has Choi rank one. Each corrected Kraus operator $`L_iD`$ is scalar. Summing the squared products over the trace-preserving recovery gives $`D^\dagger D=pI`$. This holds even if the receiver ignores the refinement. Every nonzero $`D`$ therefore contributes a phase row to a probability decomposition of $`C\circ B`$.

The [phase-boundary theorem](https://github.com/GoGoKo699/Tetrahedral-Dephasing-Threshold/blob/874534127a4f30369e60f6187f4ef5bf633cd860/science/boundary.md) forces **exactly the four rows of $`Z`$**, up to global phase, each with total probability $`1/4`$. The key equality is $`\mathrm{Tr}(C M^\dagger M)=(1+s)^2`$. For every unimodular column $`z`$, $`\|Tz\|\le1+s`$, with equality only on a column of $`Z`$ up to phase. Thus every contributing column saturates the bound. Conjugating the columns gives the rows because $`Z`$ is Hermitian. Invertibility fixes their weights. The same argument applies almost everywhere to outcome measures.

Set $`W=M(Z-2I)`$ and denote its columns by $`w_k`$. Then $`W^\dagger W=I`$ and $`M=WZ/2`$. A refined correcting bra must vanish on all but one of the four signals $`w_k\otimes\chi_\lambda`$. Conversely a measurement distinguishing these signals has, on refinement, precisely the allowed action on the paths. A joint holder can simply measure the orthonormal columns of $`W`$. Nothing is required of the measurement on the orthogonal complement beyond completeness.

The receiver applies $`\mathrm{diag}(\overline{Z_{kj}})`$ when told $`k`$. This leaves a scalar identity tensored with the identity on the reference. Four receiver messages are necessary as well. For any nonzero $`D`$, some $`L_iD`$ is a nonzero scalar identity. This fixes an invertible $`L_i`$ and forces every $`D`$ using that same recovery to be proportional. Distinct rows cannot share a message.

Every intermediate branch now has a useful constraint. The Gram of its four unnormalized path vectors must be $`Z^\dagger\mathrm{diag}(q)Z`$ for some $`q\ge0`$, by summing the refined descendants. Conversely when one holder has all remaining vectors, such a Gram suffices. An isometry on their span maps them to the columns of $`\mathrm{diag}(\sqrt q)Z`$, and reading a coordinate gives the phase label.

## Why neither one-way order can use a weaker pair

**A finishes first.** Refine A's measurement into vectors with Schmidt slices forming the columns of $`V_a`$. Each outcome has constant probability $`p_a`$ over the four paths. The tetrahedral projectors span the Hermitian qubit matrices. With $`\Lambda=\mathrm{diag}(\lambda,1-\lambda)`$ this forces

```math
V_a\Lambda V_a^\dagger=p_a I.
```

At $`\lambda=1`$ the rank condition fails. Otherwise $`V_a^\dagger V_a=p_a\Lambda^{-1}`$ on every nonzero outcome. Completeness gives $`\sum_a V_a^\dagger V_a=2I`$ and $`\sum_a p_a=1`$, so $`\lambda=1/2`$. A Bell pair suffices by teleporting A's marker to B.

**B finishes first.** A refined B outcome leaves $`t_j\otimes u_j`$ with $`u_j`$ in dimension at most two. Normalize their common nonzero squared norm to one. Entrywise division of the branch Gram by $`C`$ gives

```math
\mathrm{Gram}(u)=G(q)=(Z^\dagger\mathrm{diag}(q)Z)\oslash C
```

for a probability vector $`q`$. Every positive semidefinite $`G(q)`$ has rank at least three, giving the obstruction.

To see this, let $`H`$ be the symmetric Hadamard matrix with rows $`(++++),(++--),(+-+-),(+--+)`$, divided by two. Write $`(1,x,y,z)^T=2Hq`$, $`v=(x,y,z)^T`$, $`\rho=\|v\|`$, $`h=s/2`$, $`\alpha=1+3h`$, $`\beta=1-h`$. Direct multiplication gives

```math
HG(q)H=
\begin{pmatrix}
\alpha&hv^T\\
hv&\beta I-hN(v)+is[v]_\times
\end{pmatrix}.
```

Here $`N`$ is symmetric with zero diagonal and $`N_{12}=z`$, $`N_{23}=x`$, $`N_{13}=y`$. The matrix $`[v]_\times`$ takes the cross product by $`v`$. Test the lower block on conjugate unit eigenvectors of $`i[v]_\times`$ with eigenvalues $`\pm\rho`$. Their expectations on its real part agree and must be at least $`s\rho`$ by positivity. Thus $`3\beta\ge2s\rho`$ by the trace.

If the full matrix has rank at most two, its Schur complement at $`\alpha`$ has rank at most one. At $`v=0`$ the complement is $`\beta I`$, impossible. Otherwise write it as $`ww^\dagger`$. Its imaginary part has image $`v^\perp`$, spanned by the real and imaginary parts of $`w`$. Thus the complement kills $`v`$, giving

```math
(\beta-h^2\rho^2/\alpha)v=s(yz,zx,xy)^T.
```

The right side has norm at most $`\rho^2`$ by the sum of squares inequality. But $`\rho\le s\beta/2`$ gives $`\beta-h^2\rho^2/\alpha\gt\rho`$, a contradiction. Both one-way arguments permit refinement because each refined outcome retains the same exact correction.

## Comparing resources

Feasibility at $`L\gt1/2`$ extends to every $`x\in[1/2,L]`$. Set $`p=(x+L-1)/(2L-1)`$. Measure one half of $`\chi_x`$ with diagonal Kraus operators whose squared diagonals are

```math
\begin{aligned}
d_0&=\left(\frac{pL}{x},\frac{p(1-L)}{1-x}\right),\\
d_1&=\left(\frac{(1-p)(1-L)}{x},\frac{(1-p)L}{1-x}\right).
\end{aligned}
```

They sum coordinatewise to one. Swap both qubits on the second outcome to obtain $`\chi_L`$. For a protocol starting with B, B can include this flag in its first message. In particular two inter-bath messages are necessary and sufficient at $`11/16`$.

[Reproduce the protocols and bounds](../verification/split_records/README.md) · [Return to the project](../README.md)
