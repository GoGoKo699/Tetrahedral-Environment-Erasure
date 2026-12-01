# Deterministic recovery with separate bath measurements

A one-way local measurement and phase correction achieve entanglement fidelity $`7/8`$ for the tetrahedral dilation. Every separable bath measurement with an arbitrary trace-preserving correction conditioned on its outcome satisfies

```math
F_{\mathrm e}\le \frac{24+\sqrt 6}{30}=0.881649658\ldots .
```

The fidelity uses a normalized maximally entangled state between the four-level system and a reference. The bath measurement takes place before the system correction. The separable bound applies to measurements with any number of classical outcomes, including adaptive local operations and classical communication (LOCC) without shared entanglement.

## Reduction to a classical fidelity

Write the four tetrahedral Bloch vectors as $`r_j=(\pm1,\pm1,\pm1)/\sqrt3`$ with positive sign product. The marker at label $`j`$ is $`|\psi_j\rangle_A|\overline{\psi_j}\rangle_B`$, where $`|\psi_j\rangle`$ has Bloch vector $`r_j`$. All conjugations use the computational basis. Define $`P_a=(I+a\cdot\sigma)/2`$ for a unit Bloch vector $`a`$.

Refine a separable bath effect into rank-one product effects $`w_k P_{a_k}\otimes\overline{P_{b_k}}`$. The receiver can use the refined record and can reproduce the original recovery by forgetting that record. For a refined branch with weight $`w`$, the induced system operator $`D`$ is diagonal with

```math
|D_{jj}|^2=\frac{w}{4}(1+a\cdot r_j)(1+b\cdot r_j).
```

The branch contributes at most $`(\sum_j |D_{jj}|)^2/16`$ to $`F_{\mathrm e}`$. Indeed, if the trace-preserving recovery has Kraus operators $`L_{\ell}`$, its branch contribution is $`\sum_{\ell} |\mathrm{Tr}(L_{\ell} D)|^2/16`$. For each $`j`$, the vector $`((L_{\ell})_{jj})_{\ell}`$ has norm at most one by trace preservation. The triangle inequality gives the bound, and a diagonal phase correction attains it.

Set $`\alpha_k=w_k/4`$ and $`p^a_j=(1+a\cdot r_j)/4`$. The $`\alpha_k`$ sum to one because the POVM sums to the identity on a four-dimensional bath. The best correction of the refined measurement gives

```math
F_{\mathrm e}=\mathbb E_{\alpha} f(a,b),
\qquad
f(a,b)=\left(\sum_j\sqrt{p_j^a p_j^b}\right)^2 .
```

Completeness also gives $`\mathbb E_{\alpha} a_i b_j=0`$ for every $`i,j`$ by taking Pauli correlations. In particular, $`\mathbb E_{\alpha}(a\cdot b)=0`$. The same identities hold for a continuous product refinement by integration against the trace-normalized outcome measure.

## An upper bound for all separable readout

An elementary bound is $`F_{\mathrm e}\le 11/12`$. The classical fidelity satisfies $`1-f(a,b)\ge \tfrac14\|p^a-p^b\|_1^2`$. For a zero-sum real vector $`z`$, $`\|z\|_1^2\ge 2\|z\|_2^2`$, since its positive and negative parts have equal sums. The tetrahedron has $`\sum_j r_jr_j^{\mathsf T}=4I/3`$. Applying these facts to $`p^a-p^b`$ gives $`1-f(a,b)\ge (1-a\cdot b)/12`$, and averaging gives the bound.

For the tighter bound, set $`s=(a+b)/2`$, $`v=(a-b)/2`$, $`t=a\cdot b`$, $`x=\|s\|=\sqrt{(1+t)/2}`$, and $`y=\|v\|=\sqrt{(1-t)/2}`$. The vectors $`s`$ and $`v`$ are orthogonal. With $`m_j=(1+s\cdot r_j)/4`$ and $`d_j=v\cdot r_j`$, concavity of the square root gives

```math
f(a,b)
=\left[\sum_j m_j\sqrt{1-\left(\frac{d_j}{4m_j}\right)^2}\right]^2
\le 1-\frac14\sum_j\frac{d_j^2}{1+s\cdot r_j}.
```

At a vanishing $`m_j`$ the corresponding term is interpreted by continuity. Weighted Cauchy–Schwarz gives

```math
\sum_j\frac{d_j^2}{1+s\cdot r_j}
\ge \frac{(\sum_j d_j^2)^2}{\sum_j d_j^2(1+s\cdot r_j)}.
```

The tetrahedral second and third moments yield

```math
\sum_j d_j^2=\frac43 y^2,
\qquad
\sum_j d_j^2(s\cdot r_j)
=\frac8{3\sqrt3}\,s\cdot(v_2v_3,v_1v_3,v_1v_2)
\le \frac4{3\sqrt3}\,xy^2 .
```

For the last inequality, take $`n=v/y`$ when $`y\gt 0`$. The squared norm of the orthogonal projection of $`(n_2n_3,n_1n_3,n_1n_2)`$ onto $`n^\perp`$ is $`U V+U W+V W-9U V W`$, where $`U,V,W`$ are the squared coordinates of $`n`$. Relabel them so $`W\le U,V`$. If $`W\ge 1/9`$, the expression is at most $`W(1-W)\le 2/9`$. If $`W\le 1/9`$, use $`UV\le(1-W)^2/4`$ to bound it by $`1/4-W(7-15W+9W^2)/4\le1/4`$. Therefore the projected norm is at most $`1/2`$. The case $`y=0`$ has zero third-moment term.

Combining the bounds gives

```math
1-f(a,b)\ge h(t)=\frac{1-t}{6\bigl(1+\sqrt{(1+t)/6}\bigr)}.
```

The function $`h`$ is convex. To check this, write $`t=2x^2-1`$, $`c=1/\sqrt3`$, and $`H(x)=(1-x^2)/(3(1+cx))`$. For $`x\gt 0`$, the sign of $`h''(t)`$ is the sign of

```math
xH''(x)-H'(x)=\frac c3\left[3-\frac{2(1+3cx)}{(1+cx)^3}\right]\gt 0 .
```

The bracket is positive because $`(1+cx)^3\ge 1+3cx`$. Jensen's inequality now gives $`1-F_{\mathrm e}\ge h(0)`$, which proves the stated upper bound.

## A one-way local protocol with fidelity $`7/8`$

The first helper measures the tetrahedral POVM with effects $`P_{r_j}/2`$ and sends the index $`j`$ to the second helper. For $`j=1`$, the second helper uses a four-outcome POVM whose effects are $`2\beta\,\overline{P_b}`$. Specify each $`b`$ by the vector $`p^b`$ and choose these probabilities and trace-normalized weights $`\beta`$.

| $`p^b`$ | $`\beta`$ |
| --- | ---: |
| $`(1/2,1/6,1/6,1/6)`$ | $`7/64`$ |
| $`(75,169,49,49)/342`$ | $`19/64`$ |
| $`(75,49,169,49)/342`$ | $`19/64`$ |
| $`(75,49,49,169)/342`$ | $`19/64`$ |

Each listed probability vector $`q`$ has $`\sum_i q_i=1`$ and $`\sum_i q_i^2=1/3`$. The inverse $`b=3\sum_i q_i r_i`$ has unit norm and yields $`p^b=q`$. Their weighted mean is $`(1/4,1/4,1/4,1/4)`$, so the effects sum to $`I`$. For $`j\ne1`$, use the corresponding rotation of the tetrahedron.

The receiver applies the diagonal phase correction derived above. For $`a=r_1`$, the first row of the table gives $`f=1`$. Each remaining row gives $`f=49/57`$, yielding

```math
F_{\mathrm e}=\frac7{64}+\frac{57}{64}\frac{49}{57}=\frac78 .
```

Thus the sharp deterministic LOCC optimum lies in $`[7/8,(24+\sqrt6)/30]`$. The upper endpoint applies even to separable measurements. The optimal values within those measurement classes remain open here.

## A separable protocol close to the bound

Set $`a=(1/\sqrt2,1/2,1/2)`$ and $`b=(1/\sqrt2,-1/2,-1/2)`$. Take the 12 joint tetrahedral rotations of the product effect $`P_a\otimes\overline{P_b}`$ and scale each by $`1/3`$. The first moments vanish under the rotation average, and the mixed moment is $`(a\cdot b)I/3=0`$. The effects therefore sum to the identity as in the [heralded construction](heralded.md). Every rotated pair gives the same fidelity because the rotations permute the labels. Direct evaluation yields

```math
F_{\mathrm e}
=\frac14\left[1-\frac1{\sqrt6}
+\sqrt{\left(1+\frac1{\sqrt6}\right)^2-\frac13}\right]^2
=0.880039827\ldots .
```
