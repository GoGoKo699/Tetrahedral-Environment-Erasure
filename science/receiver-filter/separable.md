# Sharp continuous separable bound

Work in Bloch coordinates before the computational-basis conjugation on the second bath qubit. For unit directions $`a,b`$, set
```math
h(a,b)=\min_j(1+a\cdot r_j)(1+b\cdot r_j),\qquad t=a\cdot b.
```
The trace-normalized weights of a complete rank-one product POVM form a probability measure with $`\mathbb E t=0`$. The exact receiver-flag yield is $`\mathbb E h`$. Both statements apply to arbitrary finite or continuous refinements. The tetrahedral average of any pair has zero local Bloch means and second moment $`\mathbb E a_i b_j=(t/3)\delta_{ij}`$. A mixture of such orbits is a complete POVM whenever its mean $`t`$ vanishes.

Define
```math
q_* =2-\sqrt3,\quad t_*=2q_*^2-1=13-8\sqrt3,\quad
c_*=(1-q_*/\sqrt3)^2,\quad
\lambda=\frac{c_*-4/9}{1-t_*}=\frac{4\sqrt3}{27}-\frac19.
```
The pointwise certificate is
```math
h(a,b)+\lambda t\le \frac49+\lambda.
```

To prove it, set $`s=(a+b)/2`$, $`v=(a-b)/2`$, and $`q=\|s\|`$. Then $`s\perp v`$, $`t=2q^2-1`$, and $`\|v\|^2=1-q^2`$. Write $`w_j=r_j\cdot s`$ and $`d_j=r_j\cdot v`$. The four branch factors are $`(1+w_j)^2-d_j^2`$, with mean $`2(1+q^2)/3`$ by the tetrahedral second moment. This bounds $`h`$ by $`c_*+\lambda(t_*-t)`$ for $`0\le q\le q_*`$, with strict inequality for $`q\lt q_*`$.

For $`q\ge q_*`$, write $`K=4/9+2\lambda`$, $`L=K-2\lambda q^2`$, and $`z=1-\sqrt L`$. Here $`z\in[2\sqrt3/3-1,1/3]`$. Suppose $`h\ge L`$. This implies $`w_j\ge-z`$ for all $`j`$. Put $`M=\max_j w_j`$. Averaging $`(w_j+z)(M-w_j)\ge0`$ using $`\mathbb E_j w_j=0`$ and $`\mathbb E_j w_j^2=q^2/3`$ gives $`M\ge q^2/(3z)`$. For a maximizing index $`j_*`$, orthogonality implies $`d_{j_*}^2\le(1-q^2)(1-M^2/q^2)`$. Averaging the other three branch factors gives
```math
h\le 1+\frac{5q^2-1}{9}-\frac{2M}{3}-\frac{M^2}{3q^2}
\le 1+\frac{5q^2-1}{9}-\frac{2q^2}{9z}-\frac{q^2}{27z^2}.
```
The last expression is at most $`L`$. Indeed, after substituting $`q^2=(K-(1-z)^2)/(2\lambda)`$ and multiplying by $`54\lambda z^2`$, the difference $`L`$ minus the expression factors as
```math
\begin{aligned}
&(K-(1-z)^2)(1+6z-15z^2)-6\lambda z^2(8-9(1-z)^2)\\
&=(9+8\sqrt3)(z-1/3)(z-2\sqrt3/3+1)
\left(z^2+\frac{-242+26\sqrt3}{111}z-\frac{11}{37}+\frac{14\sqrt3}{333}\right).
\end{aligned}
```
The quadratic is strictly negative throughout the interval, since $`z^2\le z/3`$, $`-242+26\sqrt3\lt -37`$, and $`14\sqrt3\lt 99`$. The product is nonnegative and is strictly positive in the interior. This proves the pointwise inequality for all directions, with equality possible only at $`q=q_*`$ or $`q=1`$.

At $`q=q_*`$, let $`u=\sqrt{2\sqrt3-3}`$, $`a=(q_*,u,u)`$, and $`b=(q_*,-u,-u)`$. All four factors equal $`c_*`$. Every equality pair here has equal factors and is a tetrahedral rotation of this pair. To see this, set $`x_j=1+a\cdot r_j`$, $`y_j=1+b\cdot r_j=c_*/x_j`$. Both lists have elementary symmetric polynomials $`e_1=4,e_2=16/3`$. The reciprocal relation then fixes $`e_3(x)=4c_*,e_4(x)=c_*^2`$, so the multiset of $`x_j`$ is fixed. The displayed example has two equal $`x_j`$, so even permutations realize every assignment of the multiset to the four labels. The first direction is then fixed by the tetrahedral frame, and the reciprocals fix the second. At $`q=1`$ the proof requires $`M\ge1`$, hence $`a=b=r_j`$ for some marker vertex.

Mix the flat orbit with trace weight $`1/(1-t_*)`$ and the parallel tetrahedral-marker orbit with the complementary weight. The mean $`t`$ is zero, so the measurement is complete. Every effect saturates the pointwise bound, yielding
```math
P_{\rm SEP}=\frac49+\lambda=\frac13+\frac{4\sqrt3}{27}=0.58993345297\ldots.
```

In every equality pair the first direction determines the second uniquely, and the
same holds in reverse. This also gives a qualitative two-message obstruction.
For a fixed first Bob outcome, every conditional terminal Bob measurement has
the same Bloch mean. If every product leaf saturated the separable bound, each
Alice outcome would allow only one Bob direction. The common mean would fix that
direction, which would in turn force all Alice outcomes to use the same first
direction. This is incompatible with Alice's zero Bloch mean. The two-message
maximum exists by the [compact finite-outcome reduction](two-message.md).
