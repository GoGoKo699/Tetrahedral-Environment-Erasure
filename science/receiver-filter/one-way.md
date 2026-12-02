# Optimal one-way bath readout with a receiver flag

The released dilation uses the markers `|ψ_j⟩|ψ̄_j⟩` on two bath qubits, with tetrahedral Bloch vectors `r_j`. Write
```math
x_j=1+a\cdot r_j,qquad y_j=1+b\cdot r_j,qquad m(a,b)=\min_j x_jy_j.
```
For a first-qubit POVM element `2α P_a` and conditional second-qubit element `2β P̄_b`, the squared diagonal coefficients of the induced system Kraus operator are `αβ x_jy_j`. The maximal contribution to the exact recovery probability is `αβ m(a,b)`. If `D` is the induced diagonal Kraus operator, the receiver's accepted filter is `√λ D⁻¹`, with `λ=αβm(a,b)` and zero accepted filter when `λ=0`. It obeys the contraction condition and gives `√λ I` on the system, with the same action on an arbitrary input reference. Conversely, the rank-one Choi matrix of the successful identity channel forces all accepted receiver Kraus operators composed with `D` to be scalar multiples of identity. The receiver instrument's contraction condition bounds their total squared scalar by `λ`.

A one-way protocol is a first POVM followed by a POVM on the other bath qubit conditional on the first classical message. Both can be refined into rank-one POVMs. The receiver retains the refined records and can recover the original protocol by discarding the added information. For each first direction `a`, the conditional weights obey `Σβ=1` and `Σβ b=0`. Thus the one-way optimum is bounded above by the supremum over `a` of the conditional score
```math
G(a)=\sup_{\mathbb E b=0}\mathbb E_b m(a,b).
```
The order of the qubits can be reversed since complex conjugation preserves the set of allowed qubit POVMs.

## Continuous conditional upper bound

Averaging the score inequality `m(a,b)≤x_j y_j` gives `G(a)≤min_j x_j`. For positive `x_j`, set
```math
u_j=x_j^{-1},quad S=\sum_j u_j,quad p_j=u_j/S,quad
\Delta=\tfrac13-\sum_jp_j^2.
```
When `Δ>0`, the point `p` lies strictly inside the sphere `‖Y‖²=1/3` in the hyperplane `ΣY_j=1`. Every pure second effect has `Y_j=y_j/4` on this sphere by the tetrahedral second moment. Let `λ_j>0` be the distance parameter at the sphere along the segment `p+λ_j(e_j−p)`, where `e_j` is the coordinate vector.

For a pure second effect, put `θ=Sm(a,b)/4` and `q_j=Y_j−θp_j≥0`. Then `Y−p=Σ_j q_j(e_j−p)`. If `Σ_j q_j/λ_j<1`, the point `Y` would be a convex combination of an interior point and sphere points, with positive weight on the interior point. Thus `Σ_j q_j/λ_j≥1`. The mean `E Y_j=1/4` yields
```math
G(a)\le U(a)
=\frac{\sum_j\lambda_j^{-1}-4}{S\sum_j p_j\lambda_j^{-1}}.
```
Solving the quadratic for `λ_j` gives
```math
\lambda_j^{-1}=\frac{p_j-\sum_kp_k^2+s_j}{\Delta},\qquad
s_j=\sqrt{(p_j-\tfrac13)^2+\tfrac23\Delta}.
```
Since `Σp_j=1`, the conditional upper bound simplifies to
```math
U(a)=\frac{\sum_j s_j-1/3}{S\sum_j p_js_j}.
```
It bounds arbitrary conditional POVMs, including continuous ones.

## Global upper bound

Choose the closest marker `r_0` to `a`. Then `t=a·r_0=max_j a·r_j≥1/3` since the tetrahedron has inradius `1/3`. The three other vectors have longitudinal projection `−1/3` and their transverse projections have length `2√2/3` with azimuths spaced by `2π/3`. For any transverse direction, one of the three azimuthal cosines is at most `−1/2`. Therefore
```math
\min_j x_j\le 1-\frac{t}{3}-\frac{\sqrt2}{3}\sqrt{1-t^2}.
```
The right-hand side is convex in `t`. On `[1/3,3/√10]` its maximum is at an endpoint, and both values are less than `(25−√33)/36`.

In the remaining cap, take `ρ=√(t⁻²−1)≤1/3`, and let `φ` be the azimuth of the transverse part of `a` measured from the projection of one of the other markers. The formula for `U` is invariant under cyclic permutation and reflection of those three markers, so `0≤φ≤π/3` suffices. In these coordinates let `g=(1+ρ²)⁻¹/²`. The four entries are
```math
x_0=1+g,qquad x_{j+1}=1+g\Big[-\tfrac13+\tfrac{2\sqrt2}3\rho\cos(\phi-2\pi j/3)\Big],\quad j=0,1,2.
```
The accompanying verifier encloses `U` and its first two radial derivatives with outward-rounded intervals, using the rational coordinate `z=tan(φ/2)`. A subdivision covers `0≤ρ≤43/128` and `0≤z≤75/128`, including the cap. It certifies `Δ>0` on the whole rectangle, `∂²ρ U<0` for `0≤ρ≤1/32`, and `∂ρ U<0` for `1/32≤ρ≤43/128`. This verification bounds the continuous domain through interval enclosures on boxes. At `ρ=0` the first derivative vanishes since `x_0'=0`, the three other `x_j` are equal, and their derivatives sum to zero. Consequently `U(a)≤U(r_0)` on the cap. Evaluating at the marker gives `S=5`, `p=(1,3,3,3)/10`, and `s=(9,√33,√33,√33)/30`. Thus
```math
G(a)\le \frac{25-\sqrt{33}}{36}.
```

Run `python3 verification/verify_one_way.py` from the repository root to check the global upper bound.

## Attainment

The first holder measures the four effects `P_{r_j}/2` and sends `j`. For `a=r_0`, let `t_i` be the unit transverse projections of the other three markers and set `z_*=(-30−√33)/51`. Use four conditional directions and trace-normalized weights:
```math
b=r_0 \text{ with weight } \frac{-z_*}{1-z_*},\qquad
b=z_*r_0+\sqrt{1-z_*^2}\,t_i \text{ with weight } \frac1{3(1-z_*)} \text{ for each } i.
```
The weighted directions average to zero and the weights sum to one, giving a complete local POVM with each effect equal to twice its trace-normalized weight times the conjugated projector. At `b=r_0` the score is `4/9`. At the other directions it is
```math
2(1+z_*)=\frac23\Big[1-\frac{z_*}3-\frac{\sqrt2}3\sqrt{1-z_*^2}\Big].
```
The equality comes from the defining root `z_*`; the remaining marker product is larger. Rotate this measurement to the other first outcomes. The overall exact yield is
```math
P_{\rm one\mbox{-}way}
=\frac{2(1+z_*)-(4/9)z_*}{1-z_*}
=\frac{25-\sqrt{33}}{36}
=0.534873259818388\ldots.
```
Every failed receiver flag contributes zero to this probability.
