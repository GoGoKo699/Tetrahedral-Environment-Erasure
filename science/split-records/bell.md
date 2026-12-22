# Two messages with a rotated Bell basis

At $`\lambda=11/16`$ the holders can correct every outcome by exchanging just two messages. B first sends a vertex. A measures its marker and half-pair together and sends a Bell result. B finishes by reading the phase label for the receiver. The [one-way bounds](../split-records.md) make the message count optimal.

We optimize a particular class. B's initial filter preserves orthogonal output sectors for the two Schmidt bits. For each filter outcome, the Bell basis at A pulls the Schmidt Pauli $`Z`$ back to $`\pm Q_k`$ for a single vertex $`k`$, where $`Q_k=2t_{k}t_{k}^\dagger-I`$. The optimum below permits arbitrary mixtures, unequal effects and multiple filter outcomes per vertex. It imposes no upper bound on general two-message LOCC.

## What the filter must do

Use the [marker conventions](../split-records.md) and write $`r=2\lambda-1`$. For each B outcome let $`H_\pm`$ be the two output Grams on the $`b_j`$, **including** the initial Schmidt probabilities $`(1\pm r)/2`$. Completeness means $`\sum H_\pm=(1\pm r)B/2`$. Put $`G=H_++H_-`$, $`D=H_+-H_-`$ and $`R_k=T^\dagger Q_k T`$.

Choose $`U_k^\dagger\sigma_z U_k=Q_k`$. A uses the four bras

```math
2^{-1/2}\sum_{m=0}^1\langle m|P U_k\otimes\langle m|,
\qquad P\in\{I,\sigma_x,\sigma_y,\sigma_z\}.
```

The Pauli matrices are Hilbert–Schmidt orthogonal, giving a complete basis. For sign $`\epsilon`$ defined by $`P^\dagger\sigma_z P=\epsilon\sigma_z`$, the two sectors contract against the projections $`(I\pm\epsilon Q_k)/2`$. Each sign occurs twice. The residual Gram at B is

```math
\tfrac14(C\circ G+\epsilon R_k\circ D).
```

It must lie in the cone $`Z^\dagger\mathrm{diag}(w)Z`$ with $`w\ge0`$. The converse uses the local isometry and phase correction from [the signal reduction](../split-records.md).

## One seed suffices

These constraints are convex and homogeneous for a fixed vertex. Sum all outcomes with the same vertex and average over the 12 proper tetrahedral rotations. The rotations act doubly transitively on the labels. The column phases from the associated qubit unitary cancel in the entrywise quotients below. Consequently one may take four rotated copies of one seed. The seed at $`k=0`$ is invariant under the cycle $`(123)`$. Rescale its $`G,D`$ by four so the orbit **averages** are $`B,rB`$.

Adding and subtracting the two phase conditions now gives

```math
\begin{aligned}
G&=(Z^\dagger\mathrm{diag}(q)Z)\oslash C,\\
D&=(Z^\dagger\mathrm{diag}(d)Z)\oslash R_0,\\
G\pm D&\succeq0,\qquad q\pm d\ge0 .
\end{aligned}
```

All denominators are nonzero. The diagonal average gives $`q=(a,b,b,b)`$ with $`b=(1-a)/3`$, which also fixes the off-diagonal average of $`G`$. For $`d=(u,v,v,v)`$ the two averages for $`D`$ read

```math
\begin{aligned}
-2(u+3v)&=r,\\
s(u+v)+\mathrm{Re}\frac{u-v+2iv}{2/3-i/s}&=sr.
\end{aligned}
```

Thus $`u=rP_0`$ and $`v=rp`$ with

```math
P_0=(227-96s)/104,\qquad p=(32s-93)/104.
```

To implement the protocol, undo the rescaling and remove the Schmidt probabilities. Use the four rotations of $`(G\pm D)/[4(1\pm r)]`$ as the two sectors' filter Grams for $`r\lt1`$. They sum separately to $`B`$. The input markers are independent, so the linear maps to any Gram factors form a complete instrument on their span. Retain the bit coherently. The unnormalized Gram for a vertex and Bell result in that frame is $`Z^\dagger\mathrm{diag}(q+\epsilon d)Z/16`$. B reads a phase row and the receiver inverts it.

## Positivity and the optimum

For $`G+\epsilon D`$ write $`A`$ for its 00 entry, $`L`$ for the three other diagonal entries, $`H`$ for its 0j entries and $`W`$ for its cyclic 12, 23, 31 entries. In these local symbols

```math
\begin{aligned}
A&=1-\epsilon r/2,\qquad L=1+3\epsilon r/2,\\
H&=s(a+b+\epsilon r(P_0+p)),\\
W&=s(2b-i(a-b))+\epsilon r\frac{P_0-p+2ip}{2/3-i/s}.
\end{aligned}
```

Fourier decomposition on the last three coordinates leaves scalar eigenvalues $`F_{\epsilon,\pm}`$ and a real two-dimensional block with diagonal $`A,L+2\mathrm{Re}\,W`$ and off-diagonal $`sH`$. Since $`A\gt0`$, the required inequalities are

```math
\begin{aligned}
F_{\epsilon,\pm}&=L-\mathrm{Re}\,W\pm s\,\mathrm{Im}\,W\ge0,\\
\Delta_\epsilon&=A(L+2\mathrm{Re}\,W)-3H^2\ge0 .
\end{aligned}
```

Take $`a=9/40`$, $`r=3/8`$. The [exact checks](../../verification/split_records/check_pilot.py) give all entries of $`q\pm d`$ above $`0.006`$ and both normalized filter Grams above $`0.00038 I`$. For the two-dimensional block, determinant divided by trace bounds its smaller eigenvalue from below. At $`r=1/2`$ this same choice gives $`\Delta_-\lt-0.379`$ and $`a-rP_0\lt-0.066`$.

Allowing $`a`$ to vary gives a sharp result. From $`F_{-,-}\ge0`$,

```math
a\ge a_0(r)=\frac{2s-1}{11}
+\left(\frac{171s}{143}-\frac{2367}{1144}\right)r .
```

On $`a\ge0`$, $`0\le r\le1`$, the derivative

```math
\partial_a\Delta_-=-8a-4-\frac{4s}{3}
+\left(\frac{201}{13}-\frac{314s}{39}\right)r
```

is strictly negative. Therefore $`f(r)=\Delta_-(a_0(r),r)`$ must be nonnegative, where

```math
\begin{aligned}
f(r)&=\frac{2842479s-5027166}{40898}r^2\\
&\quad+\frac{4639s-9420}{1573}r+\frac{104s-96}{121}.
\end{aligned}
```

Its unique positive root $`r_0`$ lies between $`0.37788558`$ and $`0.37788559`$. At $`a=a_0(r_0)`$ the two active inequalities are equalities. Along this line every remaining inequality is linear or concave quadratic and strictly positive at both rational endpoints, as checked exactly in the script. Thus the family attains $`(1+r_0)/2\approx0.68894279376`$. Interpolating the seed with $`a=1/4,r=0`$ gives every smaller bias.

[Keeping the marker for a later decision](interactive.md) improves this value. [Return to the bounds](../split-records.md).
