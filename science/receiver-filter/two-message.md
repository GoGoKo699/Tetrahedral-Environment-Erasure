# Two-message bath readout with a receiver flag

Let $`P_a=(I+a\cdot\sigma)/2`$ for a vector $`a`$ in the unit Bloch ball. Bars denote conjugation in the computational basis. For the released marker vectors $`r_j`$, define
```math
m(a,b)=\min_j(1+a\cdot r_j)(1+b\cdot r_j).
```
A product leaf of trace $`4\alpha`$, with both effects rank one, contributes $`\alpha m(a,b)`$ to the receiver-flag success probability.

## Exact reduction to a Bloch-ball optimization

Consider the order Bob, Alice, Bob. The reversed order has the same value by exchange and conjugation. Bob's first effect, of trace $`2\gamma`$, is $`2\gamma\overline P_x`$. Alice, after receiving this result, has a rank-one POVM with effects $`2u_iP_{a_i}`$, where $`\sum_i u_i=1`$ and $`\sum_i u_i a_i=0`$. Bob's final measurement refines his first effect into $`2\gamma v_{ik}\overline P_{b_{ik}}`$ conditional on Alice's message. Its completeness requires $`\sum_k v_{ik}=1`$ and $`\sum_kv_{ik}b_{ik}=x`$. These relations suffice physically. Use the Lüders first instrument, then, for each of Alice's outcomes, measure on Bob's retained qubit with the positive effects
```math
F^{-1/2}(2\gamma v_{ik}\overline P_{b_{ik}})F^{-1/2},
\qquad F=2\gamma\overline P_x.
```
The inverse acts on the support of $`F`$, and the effects sum to the identity on that support.

Alice's effects can be refined because she has no later quantum operation. Bob can continue using the original outcome label and the receiver can use the extra information. Bob's last effects can also be refined. For an arbitrary first instrument, each final effect pulled back through the first instrument is positive and the effects sum to the first effect. The Lüders realization therefore covers every relevant family of first effects and final refinements.

Define the conditional value and the two-message optimum by
```math
g_a(x)=\max_{\mathbb E b=x,\ |b|=1}\mathbb E m(a,b),
\qquad
P_2=\max_{|x|\le1}\ \max_{\mathbb E a=0,\ |a|=1}\mathbb E g_a(x).
```
For any two-message protocol, its first outcomes average the inner optimization with trace-normalized weights $`\gamma`$, so the displayed maximum is an upper bound. Conversely, twirl any one first direction $`x`$ under the proper rotations of the tetrahedron. Their mean is zero, giving a complete first POVM with trace-normalized weights $`1/12`$. Rotate the continuation with the first outcome. Each branch thus contributes the same optimized conditional score.

Four effects per conditional qubit POVM suffice for these maxima. For fixed $`a,x`$, an optimizing distribution on the sphere exists by compactness of the probability measures and continuity of $`m`$. Its normalization and three Bloch means are four linear constraints. An extreme maximizing distribution has at most four atoms. For fixed $`x`$, the set of all Alice choices together with their four-leaf Bob completions is compact, and maximization over ensembles of these choices again has four linear constraints on the Alice direction. At most four Alice outcomes suffice. Equivalently, an ensemble with more than four positive atoms can be perturbed in its weights along a nonzero dependence among the four-component vectors $`(1,a_i)`$. This yields the same value with one fewer atom unless either perturbation improves the score. Maximization over the resulting finite collections is compact, including at the boundary of the Bloch ball.

## Closed-form conditional value

Fix $`a`$ and set
```math
X_j=1+a\cdot r_j,\qquad Y_j=\frac{1+x\cdot r_j}{4}.
```
If any $`X_j=0`$, then $`g_a(x)=0`$. Otherwise put
```math
S=\sum_jX_j^{-1},\quad p_j=\frac{1}{SX_j},\quad
\Delta=\max\left(\frac13-\sum_jp_j^2,0\right),\quad
s_j=\sqrt{\left(p_j-\frac13\right)^2+\frac23\Delta}.
```
Then the exact conditional value is
```math
g_a(x)=\min\left\{
4\min_j X_jY_j,\frac{4\left[\sum_jY_j(p_j+s_j)-\frac13\right]}
      {S\sum_j p_js_j}
\right\}.
```

The Bloch ball in $`Y`$-coordinates is the ball $`B=\{\sum_jY_j=1,\ \|Y\|^2\le1/3\}`$, whose sphere comprises the rank-one second effects. The likelihood $`4X_jY_j`$ is affine on the cell where label $`j`$ minimizes it. These cells are simplicial cones. Their common apex is $`p`$, since $`X_jp_j=1/S`$. More explicitly, with $`\theta=S\min_j X_jY_j`$ and $`q=Y-\theta p`$, one has $`q\ge0`$, $`q_j=0`$ in cell $`j`$, and $`Y-p=\sum_i q_i(e_i-p)`$.

If $`p`$ lies on or outside $`B`$, every extreme point of the intersection of a cell with $`B`$ is on the sphere. Any point in the interior of $`B`$ that differs from the cone apex can be displaced in both directions along its ray from $`p`$, so it is never extreme. Thus $`g_a(x)=4\min_j X_jY_j`$ in this case. The second expression in the minimum is at least this large. Indeed $`p_i+s_i\ge1/3`$ when $`\Delta=0`$, and
```math
\sum_iY_i(p_i+s_i)-\frac13-\theta\sum_i p_is_i
=\theta\left(\sum_i p_i^2-\frac13\right)
 +\sum_iq_i\left(p_i+s_i-\frac13\right)\ge0.
```

If $`p`$ lies inside $`B`$, let $`Q_i=p+\lambda_i(e_i-p)`$ be the first sphere point on the corresponding ray. Every sphere point satisfies $`\sum_i q_i/\lambda_i\ge1`$. Otherwise its ray representation would be a convex combination with positive mass at the interior point $`p`$. This gives the affine upper bound
```math
g_a(x)\le \frac{4(\sum_iY_i/\lambda_i-1)}{S\sum_i p_i/\lambda_i}.
```
The bound and the pointwise minimum are jointly sharp. In the region $`\sum_i q_i/\lambda_i\le1`$, the point $`Y`$ is in the convex hull of the $`Q_i`$. The point $`p`$ itself is in this hull with weights proportional to $`p_i/\lambda_i`$. For every $`Q_i`$ the affine bound equals its score, so the hull achieves the bound. In the region $`\sum_i q_i/\lambda_i\ge1`$, truncate each active cell by the plane through its three sphere points $`Q_i`$. The truncated cell intersected with $`B`$ has all its extreme points on the sphere. The only possible interior vertices of the truncated cone before intersecting $`B`$ are those three sphere points. A convex decomposition within the cell therefore achieves the pointwise affine likelihood. Finally the quadratic defining $`\lambda_i`$ gives
```math
\lambda_i^{-1}=\frac{p_i-\sum_jp_j^2+s_i}{\Delta}.
```
Substitution yields the displayed closed form.

## An explicit protocol with success 0.572574609712405

Use the notation
```math
r=\frac{(1,1,1)}{\sqrt3},\qquad
q=2-\sqrt3,\qquad u=\sqrt{2\sqrt3-3},\qquad
a=(q,-u,-u),\qquad b_+=(q,u,u).
```
Set $`X_1=1+(q-2u)/\sqrt3`$, $`X_3=1-q/\sqrt3`$, $`K=(X_1+X_3,\sqrt2X_1)`$, and $`d=\sqrt3(X_3-X_1)`$. Define
```math
z_-=\frac{2dK}{\|K\|^2}-(q,\sqrt2u),\qquad
b_-=(z_{-,1},z_{-,2}/\sqrt2,z_{-,2}/\sqrt2).
```
For $`b=(v,w,w)`$, equality of likelihoods at label 1 and the pair of labels 3 and 4 is the line $`K\cdot(v,\sqrt2w)=d`$. Its two intersections with the unit circle are precisely the coordinates of $`b_+`$ and $`b_-`$, related by reflection across the line through $`K`$. In particular, $`b_-`$ is unit. Choose the mixture weight and first Bloch radius by
```math
\lambda=\frac{b_{-,1}-b_{-,2}}{b_{-,1}-b_{-,2}+u-q},\qquad
\rho r=\lambda b_++(1-\lambda)b_-.
```
The constants satisfy $`0\lt \lambda,\rho\lt 1`$.

Bob uses the first four effects $`\overline P_{\rho r_j}/2`$ and sends the outcome to Alice. For outcome $`r`$, she uses four effects $`2w_iP_{a_i}`$. Here $`a_0=r`$, $`a_1=a`$, and $`a_2,a_3`$ are the two other cyclic permutations of $`a`$. The weights are
```math
w_0=\frac{2u-q}{\sqrt3+2u-q},\qquad w_1=w_2=w_3=\frac{1-w_0}{3}.
```
The weights are positive, sum to one, and give mean zero. Alice sends her outcome to Bob. For $`a_1=a`$, Bob splits his weak effect using the directions $`b_+,b_-`$ with weights $`\lambda,1-\lambda`$. The other cyclic Alice outcomes use the corresponding cyclic rotations.

For $`a_0=r`$, let $`k=(-30-\sqrt{33})/51`$, and let $`t_i`$ be the three unit transverse projections of the other tetrahedral markers onto the plane perpendicular to $`r`$. Bob uses $`r`$ with weight $`(\rho-k)/(1-k)`$, and $`kr+\sqrt{1-k^2}\,t_i`$ with equal weights $`(1-\rho)/[3(1-k)]`$. This has mean $`\rho r`$. Rotate the entire continuation for the other three first Bob outcomes.

The relevant scores are
```math
\begin{aligned}
m(r,r)&=4/9,\quad m(r,kr+\sqrt{1-k^2}\,t_i)=2(1+k),\\
m(a,b_+)&=(2-2/\sqrt3)^2,\quad
m(a,b_-)=X_3(1-b_{-,1}/\sqrt3).
\end{aligned}
```
For the last equality, $`b_-`$ ties likelihoods 1, 3 and 4. The likelihood at label 2 is larger since $`X_2\gt X_1`$ and $`b_{-,2}\lt 0`$. At every leaf the receiver applies the contraction that inverts its diagonal system Kraus operator up to its smallest singular value, with the complementary effect carrying the failure flag. The exact success probability per channel use is
```math
\begin{aligned}
P_{\mathrm{ach}}&=w_0\left[\frac49+(1-\rho)\frac{2(1+k)-4/9}{1-k}\right]\\
&\quad +(1-w_0)\left[\lambda (2-2/\sqrt3)^2+(1-\lambda) X_3(1-b_{-,1}/\sqrt3)\right]\\
&=0.572574609712405\ldots .
\end{aligned}
```

## Continuous upper certificate

For an arbitrary real vector $`v`$, Alice's zero Bloch mean gives

```math
\mathbb E_a g_a(x)\le \max_{|a|=1}\bigl[g_a(x)-v\cdot a\bigr].
```

The verifier covers $`x`$ inside the unit ball with boxes. Permutations and even coordinate sign flips preserve the tetrahedron, so $`x_1\ge x_2\ge |x_3|`$ suffices. For each box, a small linear program proposes a vector $`v`$. Its LP objective plays no role in accepting the box. The upper bound is checked over the entire box and every Alice direction as follows.

1. Cover the unit sphere by normalized cube faces. On each face cell of half-width $`d`$, every normalized vector lies within $`\sqrt2d`$ of the normalized center. The derivative of normalization on the fixed cube face has operator norm at most one.
2. Upper-bound each Alice likelihood $`X_j`$ by its center value plus $`\sqrt2d`$, capped at two. The conditional score is coordinatewise increasing in these likelihoods. The conditional roof proof uses only their positivity, so it applies to all four upper values as a single dominating likelihood profile.
3. With this frozen profile, the roof is bounded by up to five affine functions of $`x`$. The verifier encloses the maximum of each function over the entire Bob box, then allows the full range of $`-v\cdot a`$ over the Alice cell. It accepts a cell only when at least one resulting upper bound is at most the target.
4. Bisect unresolved cells. Every arithmetic enclosure for scoring uses outward rounding. The Bob-domain exclusion checks use exactly representable dyadic quantities at the allowed depths.

Running `python3 verification/verify_two_message_upper.py 0.573 --max-depth 13` certified all feasible boxes up to Bob depth twelve. Together with the explicit protocol this gives $`0.572574609712405\ldots\le P_2\le0.573`$.

## Numerical search

A numerical optimization of the exact conditional value over 4,500 Alice directions augmented by the tetrahedral and flat directions used above, with linear optimization over their weights and differential evolution over the first Bloch vector, returned the construction to six decimal places. Searches over all four-effect measurements in the finite parameterization also reached this value. These searches give evidence about the sharp two-message value. The continuous upper certificate is a separate bound.
