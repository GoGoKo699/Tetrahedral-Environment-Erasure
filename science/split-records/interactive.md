# Four messages between the bath holders

Set $`r=34819\sqrt2/100000`$. One shared pair with Schmidt probabilities $`(1\pm r)/2`$ suffices. The key change from [the two-message construction](bell.md) is that A first reads only its half of the pair. The marker survives until B chooses a measurement basis for it. The local order is B, A, B, A, B. The last operation gives the receiver a two-bit phase label.

## The six filter outcomes

Use the [north-pole gauge](../split-records.md). Let $`V`$ have orthonormal columns

```math
\begin{aligned}
c&=(1,1,1,1)^T/2,\\
z&=(3,-1,-1,-1)^T/\sqrt{12},\\
x&=(0,1,\omega,\omega^2)^T/\sqrt3,\qquad y=\bar x.
\end{aligned}
```

The [exact certificate](../../verification/split_records/locc.py) specifies two real symmetric positive definite matrices $`X_1,X_2`$ of order eight by linear equations and rational entries. Let $`P`$ cycle labels 1, 2, 3 in that order, $`L=\mathrm{diag}(1,1/\sqrt2)\otimes V`$, and for $`h=1,2`$ and $`m=0,1,2`$ set

```math
F_{hm}=\tfrac13(I\otimes P^m)L X_h L^\dagger(I\otimes P^{-m}).
```

These are Grams on pairs $`(a,j)`$ consisting of a marker bit and a path. Their sum has the form

```math
S=\sum_{h,m}F_{hm}=\begin{pmatrix}G&D\\D&G\end{pmatrix}.
```

The average of $`G`$ over the four permutations $`P_k`$ sending $`j`$ to $`j\oplus k`$ is $`B`$. The average of $`D`$ is $`rB`$. Here $`\oplus`$ is bitwise addition modulo two on two-bit labels. Since $`S`$ is positive definite, so are $`G\pm D`$.

## Local operations

**1. B chooses a vertex.** For Schmidt bit $`l`$ and $`e=(-1)^l`$, outcome $`k`$ implements the output Gram

```math
\frac{P_k(G+eD)P_k^T}{4(1+er)}
```

on the $`b_j`$. Their sum over $`k`$ is $`B`$. The input markers are independent, so the maps to any chosen Gram factors give a complete instrument on their span. Use a coherent direct sum of the two sector maps, retaining the bit. B sends $`k`$ to A.

It suffices to describe the north branch after relabeling by $`P_k`$. In the other branches A applies $`U_k^\dagger`$, where $`U_0=I`$. For $`k=1,2,3`$, use

```math
\begin{aligned}
U_k&=R^{k-1}Q R^{1-k},\\
R&=\mathrm{diag}(1,\omega),\quad
Q=\frac1s\begin{pmatrix}1&\sqrt2\\\sqrt2&-1\end{pmatrix}.
\end{aligned}
```

The columns of $`U_k^\dagger T P_k`$ differ from those of $`T`$ only by phases. A paired rotation taking $`t_j`$ to $`e^{i\theta_j}t_{\pi j}`$ obeys $`Z_{\pi i,\pi j}=e^{i(\theta_i-\theta_j)}Z_{ij}`$. This tracks the column phases when converting the final label back.

**2. A couples the marker to the pair.** A applies controlled Z between its marker and half-pair, measures the latter in the X basis and sends the sign. B removes a minus sign by applying Z to its own half. Let $`g_{lj}`$ be the filtered B marker vectors before multiplication by the original Schmidt amplitudes. Conditional on marker bit $`a`$, B now has the unnormalized columns

```math
v_{aj}=\tfrac12\sum_{l=0}^1(-1)^{al}
\sqrt{1+(-1)^l r}\,|l\rangle g_{lj}.
```

Their Gram is $`S/8`$, including both outcomes already observed. The bit $`a`$ remains coherent.

**3. B chooses a basis for A.** B splits the eight columns into six outcomes with Grams $`F_{hm}/8`$. If the input column matrix is $`Y`$, take the map $`\sqrt{F_{hm}/8}\,Y^{-1}`$ on its span, using the inverse onto coefficient space. Completeness follows from $`Y^\dagger Y=S/8`$. B sends $`(h,m)`$ to A.

**4. A measures the marker.** Take $`t=i`$ for $`h=1`$ and $`t=-9/20`$ for $`h=2`$. Use the two rows of the following unitary as bras and send the outcome to B.

```math
\frac{1}{\sqrt{1+|t|^2}}
\begin{pmatrix}1&t\\-\bar t&1\end{pmatrix}
\begin{pmatrix}1&0\\0&\omega^{-m}\end{pmatrix}.
```

**5. B identifies the phase row.** For either bra the four remaining signal columns are orthogonal, as proved below. B reads them in a normalized orthogonal basis on their span. Transform the label back to the original frame and send it to the receiver. Since $`M=WZ/2`$, the final path amplitudes equal one row of $`Z`$ times a scalar. The inverse phase restores the full input with its reference.

## Why the certificate suffices

The cycle average in each Fourier block keeps the upper two-by-two block and the last two diagonal entries. The equations for $`X_1+X_2`$ equate the diagonal blocks of $`S`$ and enforce Hermiticity of its off-diagonal block. In physical coordinates $`G`$ has trace 4 and $`c^\dagger Gc=1+3s/2`$. The corresponding values of $`D`$ are multiplied by $`r`$. The off-diagonal block in the script has the extra scale $`\sqrt2`$, so the coefficient called $`k`$ there equals $`\sqrt2 r`$. The cycle and the four permutations generate the doubly transitive tetrahedral action. Hence trace and the expectation on $`c`$ determine both orbit averages.

For the readout, set $`A_a=\mathrm{diag}(T_{aj})(Z-2I)`$ for $`a=0,1`$. These are the two marker-bit blocks of $`W`$ with the physical second marker matrix factored out. For a bra $`(u_0,u_1)`$, stack $`u_0 A_0`$ over $`u_1 A_1`$ to form $`N`$. The four signal columns are orthogonal exactly when $`N^\dagger F_{hm} N`$ is diagonal. Covariance under the cycle reduces this test to $`m=0`$, since the bra phase $`\omega^{-m}`$ cancels the spin phase.

In the linear system the two blocks are $`V^\dagger A_0 V`$ and $`V^\dagger A_1 V/\sqrt2`$. For the real slope the compression for each row is constrained to have the form $`V^\dagger\mathrm{diag}(p,q,z,z)V`$ in Fourier coordinates. For the imaginary slope the real part has that form, and the imaginary term is proportional to $`V^\dagger\mathrm{diag}(0,0,1,-1)V`$. Complex conjugation gives the other row up to phase. These conditions enforce diagonality in the signal basis.

The equations with the specified entries have a unique solution. Exact leading principal minors prove positivity of both matrices. Both entries of each bra are nonzero, so $`N`$ has full column rank and all four surviving signal norms are positive. An [independent numerical reconstruction](../../verification/split_records/reconstruct.py) checks the local operations and corrected scalar identities for all $`4\cdot2\cdot6\cdot2\cdot4=384`$ leaves.

## What further rounds could change

Once the active support at A has dimension two, every A effect in a successful continuation preserves mutual orthogonality of the surviving signals. For a nonscalar effect, both spectral projections lie in its real span with identity and thus preserve orthogonality as well. A can measure them projectively, leaving B to finish locally. If all effects are scalar on the support, the refined step supplies only randomness and local isometries. It can be removed by fixing a nonzero branch. Consecutive B operations can be combined. A one-dimensional support is simpler still.

Consequently the rest of any successful finite protocol after step 2 can be reduced to B filtering, A measuring a basis and B finishing. This leaves open other choices of the filters, the bases and the operations **before** A reaches qubit support.

[Return to the bounds](../split-records.md) · [Compare the separable measurement](separable.md)
