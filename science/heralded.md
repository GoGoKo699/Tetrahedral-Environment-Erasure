# Exact recovery heralded by the bath readout

The bath record declares which runs succeeded, and the system applies a trace-preserving correction conditioned on the record. The combined channel on successful runs must equal $`P_{\mathrm{succ}}\mathrm{id}`$ as a trace-decreasing map. Thus the success probability is the same for every input, including inputs entangled with a reference. A receiver with its own heralded inverse filter defines a different optimization problem.

For the tetrahedral product markers, the success probabilities are as follows.

| Bath measurement | Success probability |
| --- | ---: |
| Joint Bell readout | $`1`$ |
| Separable POVM, optimum | $`2\sqrt3/9\approx0.38490018`$ |
| Interactive LOCC, explicit protocol | $`\approx0.36137278`$ |
| One-way LOCC, optimum | $`(8-4\sqrt3)/3\approx0.35726559`$ |

Here LOCC means local operations and classical communication without shared entanglement. For one-way LOCC, classical messages between the bath fragments travel in one direction, and the receiver obtains the full record. The separable optimum is an upper bound for all LOCC protocols.

## Flat product outcomes

Use the Bloch vectors $`r_j=(\pm1,\pm1,\pm1)/\sqrt3`$ with positive sign product and markers $`|\psi_j\rangle_A|\overline{\psi_j}\rangle_B`$. Refine each separable effect into rank-one product effects $`w P_a\otimes\overline{P_b}`$, where $`P_a=(I+a\cdot\sigma)/2`$. The branch operator $`D`$ is diagonal and has squared moduli $`w(1+a\cdot r_j)(1+b\cdot r_j)/4`$. A positive sum of corrected branch Choi matrices proportional to the rank-one identity-channel Choi matrix forces every accepted refined branch to be proportional to it. Trace preservation of the correction then forces $`D^\dagger D`$ to be a scalar multiple of $`I`$. Conversely, a branch with constant positive squared moduli is reversible by a diagonal phase.

Set $`x_j=1+a\cdot r_j`$, $`y_j=1+b\cdot r_j`$, and $`t=a\cdot b`$. A successful product outcome has $`x_jy_j=c\gt 0`$ for all $`j`$, where $`c=1+t/3`$ by the tetrahedral second moment. The same moment gives $`\sum_j x_j=4`$ and $`\sum_j x_j^2=16/3`$, with identical formulas for $`y`$. Thus the elementary symmetric polynomials $`e_1`$ and $`e_2`$ of both vectors are $`4`$ and $`16/3`$. Apply these identities to $`y_j=c/x_j`$ to obtain $`e_4(x)=c^2`$ and $`e_3(x)=4c`$.

The four positive numbers $`x_j`$ are therefore the roots of

```math
X^4-4X^3+\frac{16}{3}X^2-4cX+c^2
=(X^2-z_{-}X+c)(X^2-z_{+}X+c),
\qquad z_{\pm}=2\pm\sqrt{2c-\frac43}.
```

Reality and positivity require $`z_{-}\ge2\sqrt c`$. It follows that $`\sqrt c\le1`$ and, after squaring the inequality $`2-2\sqrt c\ge\sqrt{2c-4/3}`$, that $`c-4\sqrt c+8/3\ge0`$. Hence

```math
c\le c_{*}=\left(2-\frac2{\sqrt3}\right)^2,
\qquad
t\le t_{*}=13-8\sqrt3.
```

Equality holds for the pair

```math
a=(q,u,u),\qquad b=(q,-u,-u),\qquad
q=2-\sqrt3,\quad u=\sqrt{2\sqrt3-3}.
```

Indeed $`q^2+2u^2=1`$ and $`u^2=\sqrt3\,q`$. The latter identity cancels the $`r_{j,1}`$ dependence in $`(1+q r_{j,1})^2-u^2(r_{j,2}+r_{j,3})^2`$.

## The exact separable optimum

The trace-normalized weights of a product refinement are $`\alpha=w/4`$. They sum to one and the POVM completeness condition gives $`\mathbb E_{\alpha} t=0`$. If $`p`$ is the total trace-normalized weight of successful effects, then

```math
0=\mathbb E_{\alpha} t\le p t_{*}+(1-p),
\qquad
P_{\mathrm{succ}}\le c_{*}p\le\frac{c_{*}}{1-t_{*}}=\frac{2\sqrt3}{9}.
```

For achievability, rotate the equality pair jointly by the 12 proper rotations of the tetrahedron. These rotations act by a cyclic coordinate permutation and an even number of coordinate sign changes. A uniform average over this orbit has $`\mathbb E a=\mathbb E b=0`$ and $`\mathbb E a_i b_j=(t_{*}/3)\delta_{ij}`$. For an orbit of a pair with $`a=b`$, the same identities hold with $`t=1`$. Give the equality orbit total trace-normalized weight $`1/(1-t_{*})`$ and give the orbit with $`a=b`$ the complementary weight. For each orbit point use the effect $`4\alpha P_a\otimes\overline{P_b}`$. Its Pauli expansion, averaged over the two orbits, has vanishing first and mixed moments. The effects therefore sum to $`I_{AB}`$. Exactly the equality-orbit outcomes are declared successful, and phase correction gives the claimed success probability.

## The exact one-way optimum

Refine the first helper's measurement into rank-one effects. The second helper may use the original outcome and ignore the extra refinement. For a fixed first direction $`a`$, an accepted product branch requires $`x_j\gt 0`$ for every $`j`$. The four values $`y_j`$ are proportional to $`1/x_j`$ and sum to four. This fixes all $`y_j`$, which in turn fixes $`b`$. Consequently the total second-helper effect for successful outcomes is proportional to one rank-one projector and has trace at most one. Its trace-normalized weight in a qubit POVM is at most $`1/2`$. This proves $`P_{\mathrm{succ}}\le c_{*}/2`$. The argument also holds when the helper order is reversed.

To attain it, the first helper uses the uniform tetrahedral orbit of the equality direction $`a`$ as a local POVM, with each projector receiving effect weight $`2/12`$. The second helper measures the projective basis $`\{\overline{P_b},I-\overline{P_b}\}`$ using the corresponding rotated direction $`b`$. Declare success only for the first projector. The resulting probability is $`c_{*}/2=(8-4\sqrt3)/3`$.

## A three-step interactive protocol

The first helper measures the two weak effects $`M_{\pm}=(I\pm\delta X)/2`$, using Kraus operators $`M_{\pm}^{1/2}`$, and sends the sign to the second helper. Here $`X`$ is the Pauli matrix in the first Bloch coordinate and $`0\le\delta\lt 1`$. Let $`\Omega`$ be the uniform orbit of the equality pair. The second helper measures effects $`2\pi_{\pm}(a,b)\,\overline{P_b}`$ with

```math
\pi_{\pm}(a,b)=\frac1{12}\bigl[1\pm\epsilon(a_1-t_{*}b_1)\bigr],
\qquad (a,b)\in\Omega.
```

Use $`\epsilon=2`$. All weights are nonnegative because $`(1-t_{*})q\lt 1/2`$ and $`(1+t_{*})u\lt 1/2`$. The orbit has zero first moments, $`\mathbb E_{\Omega} bb^{\mathsf T}=I/3`$, and $`\mathbb E_{\Omega} ab^{\mathsf T}=t_{*}I/3`$. These imply $`\sum\pi_{\pm}=1`$ and $`\mathbb E_{\pi_{\pm}}b=0`$, so the effects form a POVM. The result identifies the pair to the first helper.

After receiving the second result, the first helper performs a final binary measurement. The success effect on the original first-helper input is $`w_{\pm} P_a`$, with

```math
w_{\pm}=\frac1{\langle a|M_{\pm}^{-1}|a\rangle}
=\frac{1-\delta^2}{2(1\mp\delta a_1)}.
```

Here $`|a\rangle`$ is a unit vector spanning $`P_a`$. The choice follows from $`w_{\pm} P_a\le M_{\pm}`$, and is implemented after the weak measurement using success effect $`w_{\pm} M_{\pm}^{-1/2}P_aM_{\pm}^{-1/2}`$. Every successful product outcome satisfies the flatness condition. The two weak-outcome protocols are related by a tetrahedral sign flip, giving

```math
P_{\mathrm{succ}}=\frac{c_{*}}{2}
\mathbb E_{\pi_{+}}\frac{1-\delta^2}{1-\delta a_1}.
```

At $`\delta=0`$ this equals the one-way optimum. Its derivative at zero is positive because $`\mathbb E_{\pi_{+}}a_1=\epsilon(1-t_{*}^2)/3\gt 0`$. For an explicit evaluation, $`|a_1|=q`$ with uniform-orbit mass $`1/3`$ and $`b_1=a_1`$. On the complementary mass, $`|a_1|=u`$ and $`b_1=-a_1`$. Each case splits equally between the two signs before applying the weights. Thus

```math
P_{\mathrm{succ}}
=\frac{c_{*}}{2}(1-\delta^2)
\left[
\frac{1+\epsilon\delta(1-t_{*})q^2}{3(1-\delta^2q^2)}
+\frac{2[1+\epsilon\delta(1+t_{*})u^2]}{3(1-\delta^2u^2)}
\right].
```

Taking $`\delta=1/8`$ gives $`P_{\mathrm{succ}}=0.36137277\ldots`$. This establishes a strict gain from exchanging messages in both directions. The sharp success probability for unrestricted adaptive LOCC remains open here.
