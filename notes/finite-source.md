# C126 — General short-time criterion for derivative-dependent CQ configuration kernels, with an independent oscillator application

Agent C, 3 December 2026.

## 1. Scope relative to OWD

Reopened the supplied published paper, Phys. Rev. X 16, 031007 (2026), specifically Eq. (17), Appendix C and Appendix E, E8–E14. OWD's general CQ action is not limited to Einstein gravity. At saturation of its decoherence–diffusion inequality, the real weight factorizes into one squared protoaction residual per branch. OWD already identifies failure of the ordinary endpoint delta argument for velocity-dependent decoherence (E8), and proposes higher-derivative kinetic terms and an extended endpoint state (E9–E14). The following is a quantitative criterion for the *unchanged, ordinary-coordinate, direct prepoint prescription*, with positive record-only measures and a common scalar. It is not a contradiction to positivity, the master-equation anticommutator construction, a derived non-scalar transition weight, or the extended endpoints.

## 2. General finite-regulator expansion, including velocity-linear couplings

Let the quantum coordinate q be in R^n, y its outgoing coordinate, v=(y−q)/ε, and u a classical record vector in R^d (e.g. an acceleration/Euler–Lagrange record). Fix c>0, a real symmetric matrix Q, and
\[
F(q,v)=F_2(v)+F_1(q,v)+F_0(q)
\]
where F_2 is a homogeneous quadratic polynomial independent of q, F_1(q,v)=L(q)v, and F_0,L are smooth with derivatives bounded on compact sets. Assume the genuinely quartic leading coercivity
\[
F_2(z)^T Q F_2(z)\ge a |z|^4,\quad a>0.
\]
Q need not be positive as a matrix for this mathematical statement, although a positive noise metric is the natural non-gravitational Eq.17 example. We make no inference of physical admissibility for an indefinite Q.

Take the ket kernel with real exponent −cε(u−F)^TQ(u−F) and phase iε L_Q(q,v), where L_Q is real, smooth in q and at most quadratic in v. The endpoint pairing is ordinary Lebesgue L². Let S be a fixed compact nonempty set of ξ=√εu, and allow *any* nonzero finite positive measure on S, including ε-dependent ones. On compact input supports this defines square-integrable Kraus amplitudes; no global boundedness on arbitrary states is required. Write t=ε^(1/4), r=t²=√ε, δ=t³=ε^(3/4), y=q+δz. Then the leading residual is
\[
R=\xi-F_2(z),\quad \sqrt{\epsilon}(u-F)=R-tF_1(q,z)-t^2 F_0(q).
\]
Let f_ξ(z)=exp(−c R^T Q R), M_ξ=∫ f_ξ dz, and E_ξ denote expectation under f_ξ/M_ξ. M_ξ is strictly positive, continuous and bounded above and away from zero on S. Divide each operator by its leading mass (including δ^n and any common prefactor); equivalently incorporate M_ξ² into the tilted probability law ν.

The first real exponent terms are
\[
X_1=2c R^TQF_1,\quad X_2=2cR^TQF_0-cF_1^TQF_1.
\]
X_1 is odd in z; X_2 even. The phase contributes i t² K(q,z) at leading order with K real quadratic in z. For each fixed compact smooth ψ, uniformly over S,
\[
A_{\xi,\epsilon}\psi
=\psi+r(B_\xi+i k_\xi)\psi+O_{L^2}(\epsilon^{3/4}),\qquad
B_\xi(q)=E_\xi[X_2+\tfrac12 X_1^2],\quad k_\xi(q)=E_\xi K(q,z).
\tag{1}
\]
In particular the quadratic term in the odd exponent *must* be kept; dropping it gives a false generic formula.

Proof: after the scaling, the real exponent is the leading coercive quartic plus t times a polynomial of degree at most 3 in z, t² times degree at most 2, etc., with coefficients uniformly bounded on the input compact set and ξ∈S. Uniform Young inequalities absorb these corrections into −b|z|⁴+C. Taylor's integral remainder through order t² is bounded by t³ times an integrable polynomial-weighted quartic envelope, by differentiating the exponential (also including the phase). The weight at q=y−δz multiplies ψ(q). In L²(y), translation of a compact smooth product h(q) by δz costs at most δ|z| ||∇h||₂. The leading weight f_ξ is independent of q; applying this estimate to the first three Taylor terms and integrating z gives O(δ)=O(t³), uniformly on the fixed input. Odd parity kills ∫f_ξ X_1. These estimates prove (1); the constants depend on the fixed finite set of vectors, not the measure. B and k are finite combinations of the functions F_0(q), products of entries of L(q), and the quadratic phase coefficients. Thus their spans are finite-dimensional even without polynomial q dependence.

For every fixed finite-rank state ρ with compact smooth columns the divided trace is
\[
w_{\nu,\epsilon}(\rho)=1+2r\,{\rm Tr}(B_\nu\rho)+O(r^{3/2}),\quad B_\nu=\int B_\xi\,d\nu.
\tag{2}
\]
The imaginary phase cancels at this order. This is not a uniform expansion on arbitrary energy-bounded states. Nor does it cover a q-dependent highest-velocity coefficient (then the leading mass itself may depend on q), noncoercive principal residual, field-dependent measure, or general midpoint/continuum action.

## 3. Finite-source separation criterion (also a converse at leading order)

Let W be the real linear span of identity and finitely many prescribed Hermitian source forms on D=C_c^∞(R^n). B_ξ are multiplication forms on D. Regard W and the finite-dimensional span of B_ξ as a finite-dimensional real space of forms, taking actual equalities on D, not just formal symbols. Then
\[
\operatorname{conv}\{B_\xi:\xi\in S\}\cap W=\varnothing
\tag{3}
\]
is equivalent to existence of **one fixed pair of finite-rank density matrices** with columns in D, exactly equal expectation of every form in W, and a strictly positive order-r scalar minimax lower bound uniform over all the positive laws on S.

Sufficiency: compress all the forms in W+span B into a finite-dimensional subspace of D on which compression is injective. Such a subspace exists: start with the full form space, choose a vector detecting a nonzero form by polarization and reduce the kernel dimension, repeating finitely. Orthogonal projection of the compact convex hull of compressed B_ξ into the Hilbert–Schmidt orthogonal complement of compressed W is compact and avoids zero. Its nearest point D_0 has ||D_0||>0 and inner product with every projected B_ξ at least ||D_0||². D_0 is Hermitian and traceless, as I∈W. Its positive and negative parts have equal strictly positive traces; normalize these to get ρ±. Every prescribed source matches and Tr B_ξ(ρ+−ρ−)≥γ>0 for all ξ. By (2),
\[
\inf_{\lambda\ge0}\max_\pm|\lambda w_\pm-1|
=\frac{|w_+-w_-|}{w_++w_-}\ge C\sqrt{\epsilon}.
\]
The pair has also the O(√ε) upper rate; the lower constant is independent of the law. The equality follows by balancing the two positive weights, valid for sufficiently small ε.

Necessity: if (3) fails, finite-dimensional compact convexity gives a positive probability measure ν* on S with B_ν*∈W (indeed a finite atomic measure suffices). The allowed raw law is proportional to M_ξ^(−2)ν*. For *every* fixed W-matched pair, the coefficients in (2) coincide for this law, so a common scalar cancels the leading error and the minimax defect is o(√ε). Thus no law-uniform fixed-pair order-√ε obstruction of this kind exists. This does not establish exact completeness or control larger classes of state preparations.

This uses elementary finite-dimensional separation, not a claim of novelty in convex analysis. It identifies the actual model-dependent burden: compute B, exhibit (or disprove) the separation after specifying source data and measure class. The Einstein manuscript's explicit separator is valuable because it establishes (3) for its nontrivial prescribed compact laws. The stronger whole pure spectral code, sharp all-energy-fiber bound, and terminal theorem require additional arguments. No universal extension of those results is asserted by (3).

## 4. Non-gravitational application derived from a simple protoaction

Let a classical coordinate x of mass M>0 couple to an oscillator q of frequency ω>0 (ℏ=1). Use
\[
W=\int [M\dot x^2/2+x(\dot q^2/2+V(q))]dt,\qquad
V(q)=\omega^2q^2/2,
\quad L_Q=\dot q^2/2-V+x(\dot q^2/2+V).
\]
The interaction appears in both W and L_Q as in OWD Sec.V. The classical variation is −M xddot+v²/2+V. At saturation, with constant positive scalar coefficient c per branch, its squared residual is precisely of the above form with Q=1, F_2=z²/2, F_1=0, F_0=V, u=M xddot. At the initial x=xdot=0, the ordinary prepoint quantum kinetic term gives H=p²/2+V. The source observable at this initial slice is also H, by the usual canonical momentum identification there. No dynamical classical source law, physical detector, or full normalized model is claimed.

Fix a nonempty compact interval or subset S⊂(−∞,0]. Equation (1) gives
\[
B_\xi=-b_\xi V,\qquad b_\xi=2c E_\xi(z^2/2-\xi)>0,
\qquad k_\xi=E_\xi(z^2/2).
\]
The positive coefficient is continuous and has b_min>0 uniformly on S. Thus B_ν never lies in span{I,H}. The non-gravity example is not a change of symbol on the Einstein residual: here there is a genuine scalar-positive Q, one unconstrained classical coordinate, and a direct finite oscillator code.

At fixed ordinary mean source energy E_*=5ω/2 choose the orthogonal pure states
\[
\psi_+=(|0\rangle+|4\rangle)/\sqrt2,\qquad
\psi_-=(|1\rangle+|3\rangle)/\sqrt2.
\]
Parity gives the off-diagonal H matrix element zero, and both diagonal energies equal E_*. Thus on the whole two-dimensional code H compresses to E_*I. In contrast,
\[
\langle V\rangle_+=5\omega/4,\quad
\langle V\rangle_-=5\omega/4+\omega\sqrt6/4.
\]
Here V=ω(a+a†)²/4, so the |1>↔|3> matrix element is ω√6/4. Hence the leading defect is uniform Θ(√ε) on a fixed finite spectral pure code, already with a single positive classical noise component.

The expansion extends to these Schwartz columns. In this example the divided rescaled modulus is
\[
M_\xi^{-1} f_\xi(z)\exp[-2cr(z^2/2-\xi)V(q)-cr^2V(q)^2]
\]
and the extra real exponent is nonpositive. Taylor bounds for a nonpositive exponential, polynomial Gaussian-weighted derivatives of the Hermite columns, and the same translation estimate give O(r^{3/2}) L² remainders. The phase is exp[i r z²/2−i r² V(q)] at x=0.

### Uniform upper rate on the entire fixed-mean energy fiber

The divided kernel is pointwise modulus dominated by the unit-mass convolution L_ξ(y,q)=δ^(−1)f_ξ((y−q)/δ)/M_ξ, hence ||A||≤1. Furthermore
\[
|A-L_\xi|\le C r\,L_\xi(1+|z|^2)(1+V(q))
\]
by the bound |1−e^(−a+ib)|≤min(1,a)+|b| for a≥0 (or triangle splitting) and min(1,r²V²)≤rV. One may allow an immaterial constant factor in min(1,a). For the quadratic V, V(q+δz)≤2V(q)+Cδ²z². Integrating |ψ(y)ψ(q)|≤(|ψ(y)|²+|ψ(q)|²)/2 proves |<ψ,(A−L)ψ>|≤Cr(1+<V>) with uniform moments. The even probability kernel gives 1−<ψ,Lψ>≤Cδ²||pψ||², by the translation quadratic-form identity. Finally ||Aψ||²≥2Re<ψ,Aψ>−1. By convexity this yields 0≤1−w≤Cr(1+E_*) on the entire fixed-mean H fiber, not only the code. Thus the same minimax rate holds on this fiber. It is a fixed finite-degree-of-freedom mathematical model.

### Shrinking-duration product with actual consistent classical accelerations

For a compact real smooth normalized even packet f supported on [−a,a], choose d>2a, ψ_0=e^(iωdq)f(q), ψ_d=f(q−d). Their kinetic and potential mean energy shifts exactly compensate; both have H expectation ||f'||²/2+ω²(∫q²|f|²+d²)/2. Moreover V on the shifted support is strictly larger than every V on the unshifted support.

Take m=floor(θ/r), with θ>0 fixed, and arbitrary record histories ξ_j∈S. The classical accelerations xddot=ξ_j/(Mr) are piecewise constant, beginning at x=xdot=0. Thus x_j=O(r) uniformly and total duration mε=O(r). Use the same ordinary prepoint action on each cell (L_Q evaluated at x_j); the squared residual does not depend on x_j. The phase correction to the leading i r z²/2 is O(r²) with polynomial z,q factors, uniformly in histories. Every divided A_j is a contraction, as its modulus is dominated by the same leading probability convolution. On compact smooth inputs,
\[
A_j = I+r(-b_{\xi_j}V+i k_{\xi_j})+O_{L^2}(r^{3/2}).
\]
The exponential multipliers M_j=exp[r(-b_{\xi_j}V+i k_{\xi_j})] preserve supports. For their products applied to either packet, the fixed compact-support Sobolev norms required by the expansion are uniformly bounded, since r∑b_ξ is bounded and the accumulated phase is constant in q. The estimate therefore applies uniformly to these varying inputs. Telescoping with the contraction bound yields
\[
\|A_m\cdots A_1\psi-M_m\cdots M_1\psi\|_2\le C m r^{3/2}=O(\sqrt r).
\]
No intermediate coordinate projection is used. Set s=r∑b_ξ. For small r, s∈[θ b_min/2,θ b_max]. The limiting comparison weights are ∫|ψ|² exp(−2sV). The packet support ordering implies their difference has a strictly positive minimum over this compact interval of s. Their weights are also bounded below by a positive constant on the fixed supports. Consequently for sufficiently small r, the *actual* divided terminal traces have a positive uniform gap for every such history. Any positive finite nonzero history law (after common leading mass division, including correlated histories) preserves the gap; the minimax scalar error is bounded below by a positive constant. This is a genuine unprojected product result for the declared non-gravitational prepoint kernels and consistent acceleration histories, not a proof at fixed positive elapsed duration.

## 5. Countercontrol: the support matters

Even this simple model does NOT have the leading gap for every possible compact support. In one dimension, let M_ξ=∫exp[−c(ξ−z²/2)²]dz for any real ξ. Then M'_ξ=−2cM_ξ E_ξ(ξ−z²/2). At zero this derivative is positive. Also M_ξ→0 as ξ→+∞: substitute s=z²/2, obtaining √2∫_0^∞s^(−1/2)e^(−c(ξ−s)²)ds; splitting s<ξ/2 and s≥ξ/2 bounds the two parts by O(√ξ exp(−cξ²/4)) and O(ξ^(−1/2)), respectively. Hence some positive ξ has negative derivative. The multiplier coefficient −M'_ξ/M_ξ takes opposite signs on a compact two-point support. A positive tilted law mixing these two records makes B_ν=0. By the general criterion the square-root gap then vanishes for every fixed matched pair (indeed for every fixed compact input after leading scalar division). Nothing here asserts exact normalization at that law or a terminal comparison for it.
