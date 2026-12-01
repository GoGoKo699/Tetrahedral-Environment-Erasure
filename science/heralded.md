# Exact recovery heralded by the bath readout

The bath record declares which runs succeeded, and the system applies a trace-preserving correction conditioned on the record. The combined channel on successful runs must equal $`P_{\mathrm{succ}}\mathrm{id}`$ as a trace-decreasing map. Thus the success probability is the same for every input, including inputs entangled with a reference. A receiver with its own heralded inverse filter defines a different optimization problem.

For the tetrahedral product markers, the success probabilities are as follows.

| Bath measurement | Success probability |
| --- | ---: |
| Joint Bell readout | $`1`$ |
| Separable POVM, optimum | $`2\sqrt3/9\approx0.38490018`$ |
| Interactive LOCC, optimum with two inter-bath messages | # Exact recovery heralded by the bath readout

The bath record declares which runs succeeded, and the system applies a trace-preserving correction conditioned on the record. The combined channel on successful runs must equal $`P_{\mathrm{succ}}\mathrm{id}`$ as a trace-decreasing map. Thus the success probability is the same for every input, including inputs entangled with a reference. A receiver with its own heralded inverse filter defines a different optimization problem.

For the tetrahedral product markers, the success probabilities are as follows.

| Bath measurement | Success probability |
| --- | ---: |
| Joint Bell readout | $`1`$ |
| Separable POVM, optimum | $`2\sqrt3/9\approx0.38490018`$ |
2\sqrt3/9\approx0.38490018`$ |
| One-way LOCC, optimum | $`(8-4\sqrt3)/3\approx0.35726559`$ |

Here LOCC means local operations and classical communication without shared entanglement. For one-way LOCC, classical messages between the bath fragments travel in one direction, and the receiver obtains the full record. Two messages between the bath holders attain the separable optimum. The receiver also obtains the record for the conditional phase correction.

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

## An optimal interactive protocol

Two messages between the bath holders suffice to realize an optimal separable measurement. Start with Bob, who keeps his qubit after a weak measurement. Its four Bloch vectors are the intersections of the chords joining the flat pairs above.

Set $`q=2-\sqrt3`$ and $`u=\sqrt{2\sqrt3-3}`$, as in the flat pair. Let $`s=(s_1,s_2,s_3)`$ range over sign triples with positive product. Bob applies the Lüders instrument with effects

```math
F_s=\frac12\overline{P_{qs}}=\frac{I+\overline{(qs)\cdot\sigma}}4 .
```

Here the Bloch projector notation extends to $`P_x=(I+x\cdot\sigma)/2`$ for vectors of norm at most one. Since the sign triples sum to zero, the four effects sum to identity. Their eigenvalues are positive because $`\sqrt3q\lt1`$. Bob sends $`s`$ to Alice.

For a coordinate $`i`$ and sign $`e\in\{+1,-1\}`$, let $`a_{i,e}`$ have component $`qs_i`$ on coordinate $`i`$ and components $`eu s_j`$ on the other coordinates. Define $`b_{i,e}=a_{i,-e}`$. In each branch the pair is a tetrahedral rotation of the flat pair. Alice measures the six effects

```math
G_{i,e}=\frac{2w_e}{3}P_{a_{i,e}},\qquad
w_e=\frac{2u-eq}{4u}.
```

The weights are positive and sum to one over the two signs. For each coordinate $`j`$, the normalized Bloch mean is $`s_j[q+2u(w_+-w_-)]/3=0`$. The effects therefore sum to identity. Alice sends $`(i,e)`$ to Bob.

Bob splits his original effect into two rank-one effects. Put $`\lambda_e=(1-eq/u)/2`$. The chord identity reads

```math
(1-\lambda_e)a_{i,e}+\lambda_e b_{i,e}=qs .
```

It follows that the success effect $`E=(\lambda_e/2)\overline{P_{b_{i,e}}}`$ and the failure effect $`F_s-E=((1-\lambda_e)/2)\overline{P_{a_{i,e}}}`$ are positive and sum to $`F_s`$. On his retained qubit Bob measures $`F_s^{-1/2}EF_s^{-1/2}`$ and its complement. This implements the two effects relative to the original bath input.

A successful leaf has the product directions $`a_{i,e},b_{i,e}`$, with constant branch modulus across all four system labels. The system receiver uses the full accepted record for the same diagonal phase correction as before. In each accepted branch the corrected system Kraus operator is a scalar times the identity, including when the input carries a reference.

The total trace-normalized weight of the successful effects is

```math
p=\sum_{e=\pm1}w_e\lambda_e
=\frac12+\frac{q^2}{4u^2}
=\frac1{1-t_*}.
```

Multiplying by the common flat-branch factor $`c_*`$ gives $`P_{\mathrm{succ}}=2/(3\sqrt3)`$. This saturates the upper bound for all separable bath measurements. The one-way optimum is strictly smaller, so reaching this success probability requires at least two inter-bath messages. The transmission of the accepted record to the system receiver is separate from the bath holders' two messages.
