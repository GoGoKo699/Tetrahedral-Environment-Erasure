# A separable measurement at four fifths

At the [tetrahedral phase threshold](../split-records.md), a separable measurement on the two laboratories suffices at $`\lambda=4/5`$. Consequently a separable impossibility argument cannot exclude $`3/4`$. A finite-round implementation by local operations and classical communication remains a separate question.

The [standard-library certificate](../../verification/split_records/check_tetra_sep.py) specifies 25 integer seeds and verifies exactly that the resulting 900 product effects sum to the identity. The seeds were found numerically. The certificate uses arithmetic in $`\mathbb Q(\sqrt3)`$, with no optimization or tolerance in the verification.

## Product effects

Index the north ray by 0, and take $`t_{1+j}=(1,\sqrt2\omega^j)^T/\sqrt3`$ for $`j=0,1,2`$ and $`\omega=e^{2\pi i/3}`$. Write $`s=\sqrt3`$ and $`p=(4/5,1/5)`$. Restrict the second lab to the span of the four markers, which are independent.

The first laboratory's vector has Schmidt sectors $`x_0=(a,b/\sqrt2)^T`$ and $`x_1=(d,e/\sqrt2)^T`$. The second laboratory's vector has sectors $`y_l`$. Encode them by $`f_{lj}=\sqrt{p_l}\langle b_j|y_l\rangle`$. Use coordinates $`(z_l,v_l)`$ defined by

```math
 f_{l0}=z_l,\qquad f_{l,1+j}=\sum_{r=0}^2 v_{lr}\omega^{jr}.
```

This is an invertible linear coordinate change on each laboratory. The seed $`(a,b,d,e,h,z_1,v_{10},v_{11},v_{12})`$ fixes $`z_0=(h-dz_1)/a`$ and

```math
 v_0=(aI+bF)^{-1}\bigl(sh e_0-(dI+eF)v_1\bigr),
```

where $`(Fv)_r=v_{(r+1)\bmod 3}`$.

Every seed satisfies $`a\ne0`$ and $`a^3+b^3\ne0`$, so the inverses exist. Since $`\langle t_{1+j}|x_0\rangle=(a+b\omega^{-j})/s`$ and similarly for $`x_1`$, the four overlaps $`\sum_l\langle t_j|x_l\rangle f_{lj}`$ all equal $`h`$. This is exactly the all-ones phase row.

## Orbit and correction

On the first marker take $`R=\mathrm{diag}(1,\omega)`$ and $`Q`$ from [the qubit rotations](interactive.md). On the second markers pair them with the permutations $`(123)`$ and $`(01)(23)`$, respectively. These act unitarily because the Gram matrix is invariant. Construct each orbit in three steps.

1. Take the three powers of the paired $`R`$.
2. Apply opposite phases $`\omega^l,\omega^{-l}`$ on the two Schmidt-one sectors for $`l=0,1,2`$.
3. Use the identity or one of $`R^m Q R^{-m}`$ for $`m=0,1,2`$, always paired with the corresponding second-lab permutation.

The first two actions preserve the all-ones overlaps. If a paired rotation takes $`t_j`$ to $`e^{i\theta_j}t_{\pi j}`$, its action on the overlaps at $`\pi j`$ multiplies the overlap at $`j`$ by $`e^{i\theta_j}`$. This maps the first phase column to column $`\pi(0)`$ up to a common phase, by covariance of $`Z_{ij}=\langle t_i|t_j\rangle/|\langle t_i|t_j\rangle|`$. The product bra thus delivers the corresponding phase row. The receiver inverts that diagonal unitary on the system. The inverse acts as the identity on the reference.

## Exact completeness

Write a seed vector $`u=(a,b,d,e)\otimes(z_0,v_0,z_1,v_1)`$ in the above coordinates. The identity operator transforms by congruence to

```math
 D=I_2\otimes\mathrm{diag}(1,2)\otimes\mathrm{diag}(p)\otimes B_F,
```

where the final factor is the transformed second marker Gram

```math
 B_F=\begin{pmatrix}
 1&s/2&0&0\\
 s/2&(1+s)/3&0&0\\
 0&0&(1-s/2)/3&0\\
 0&0&0&(1-s/2)/3
 \end{pmatrix}.
```

For a coordinate $`i=(\alpha,m,\beta,n)`$, use charges $`c_i=m+(0,0,-1,1)_n\pmod 3`$ and $`d_i=\alpha-\beta`$. They record the two independent threefold phase actions. Write $`u^{(r)}`$ for the vector with coordinates outside $`c_i=r`$ zeroed. In this basis the paired $`Q`$ is $`K/s`$, with

```math
 K=I_2\otimes\begin{pmatrix}1&1\\2&-1\end{pmatrix}\otimes I_2\otimes P_F,
```

where

```math
 P_F=\frac13\begin{pmatrix}
 0&3&3&3\\1&2&-1&-1\\1&-1&-1&2\\1&-1&2&-1
 \end{pmatrix}.
```

Average the first nine phase choices and sum the four final choices. The resulting orbit operator $`H`$ vanishes across distinct charge pairs. For matching charges,

```math
 H_{ij}=u_i u_j+\sum_{r=0}^2(Ku^{(r)})_i(Ku^{(r)})_j .
```

Indeed the input phase average first separates the charges. The three conjugate swaps then average out unequal output rotation charges, preserve the Schmidt charge, and cancel the factor $`1/s^2=1/3`$. All seed coordinates in this basis are real.

The 25 weights $`w_l`$ are defined by $`\sum_l w_l H_l=D`$. The script solves these equations by exact elimination, checking all 82 lower-triangular entries with matching charges and every strict inequality $`w_l\gt 0`$. All entries outside the charge blocks vanish on both sides. Give each physical product projector in orbit $`l`$ coefficient $`w_l/9`$, with the original unnormalized seed vectors. The congruence is invertible, so the resulting measurement is complete in the physical basis. Each phase row has probability $`\sum_l w_l h_l^2=1/4`$.

For $`\lambda=3/4`$, the pair can first be converted deterministically to the $`4/5`$ pair. Each resulting local branch followed by a separable measurement still has separable effects. Measuring one half with diagonal Kraus operators whose squared diagonals are $`(44/45,11/15)`$ and $`(1/45,4/15)`$ produces the desired pair up to a simultaneous swap on the two qubits for the second outcome. More generally one can mix the target Schmidt vector and its reversal to obtain any initial vector in the intervening segment.

[Compare the PPT obstruction](upper.md) · [Return to the bounds](../split-records.md)
