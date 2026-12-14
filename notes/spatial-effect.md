# B96 — Flat acceleration full-spatial ordinary-coordinate short-step effect for β<1/4: nonconstant √ε potential/gradient defect

18 November 2026. Agent B. B95 exact compactness excludes exact finite-step TP even for subquarter parameters with mild scalar measures, but such a result alone cannot exclude a properly normalized continuum limit. Here extend B73's homogeneous flat all-six result to the **actual full finite spatial Galerkin with all spatial gradients and four interacting scalar species**, in the ordinary-coordinate frozen-lower-jet flat-acceleration prescription. We derive the leading trace effect on two fixed smooth inputs; no high-input-energy or exact finite-step-only argument. A84/D84 bounded-rescaled alternative prescriptions are distinct and not assumed excluded. This is not a full original-action measure or time-continuum no-go for other quantum measures.

## 1. Exact scaling and real source completion

Use B95's full bare prepoint Q_beta=||u−F(x,v)||²+W(x,v), beta<1/4, ell=1−3β,d=(1−4β)/ell>0, initial flat spatial q with fixed G0=3H², G_ni=0, all six sampled spatial Einstein acceleration coordinates, normal velocity v=(y−x)/ε, true interacting U and spatial gradients. Use ordinary coordinate branch K_u with usual scalar prefactor, **flat Lebesgue acceleration measure** (arbitrary nonzero scalar factor allowed). No scalar support cutoff or source-dependent kinetic determinant. The full canonical mode Hilbert L²(R^n) and finite spatial quadrature exact kinetic Gram.

Set ξ=√ε u and z=(y−x)/ε^(3/4), v=ε^(-1/4) z. F(x,v)=ε^(-1/2)F0(z)+Fg(x), where F0 is pure scalar spatial-source slots, homogeneous quadratic in actual nodal z velocities, and Fg(x)=F(x,0) contains spatial gradients and actual potential. For each node define X_a(z)=Σ_s z_s(node a)², Y_a(x)=Σ_s|∇φ_s(x,a)|², J_a(z,x)=Σ_s z_s(node a)∇φ_s(x,a), L_a(x)=Y_a/2+U_a−G0/κ. Then exact
ε Q_beta = ||ξ−F0−√ε Fg||²
          +κ² d Σ h_a [X_a/2+√ε L_a]^2
          −2κ²√ε Σ h_a |J_a|².
This includes all ten original components. Matter phase i√ε||z||²/2 − i ε V_discrete(x). Define positive leading weight
f_ξ(z)=exp[−c(||ξ−F0(z)||²+κ² d Σ h X_a(z)²/4)], c=1/(16D2κ²).
Since d>0 and exact kinetic quadrature, joint leading precision coercive: ≥a(||ξ||²+||z||⁴) after using ||F0(z)||²≤C||z||⁴. Thus f_ξ and all polynomial moments jointly integrable. No similar leading bound at d=0 inferred.

Write rescaled joint amplitude after removing all common scalar Jacobians and kinetic prefactor as
A_ε(ξ)ψ(y)=∫ dz f_ξ(z) exp[√ε L_1(ξ,z;x)+ε L_2(x)] ψ(x), x=y−ε^(3/4) z,
where
L_1=2c(ξ−F0)·Fg(x)
    −cκ² d Σh X_a(z)L_a(x)
    +2cκ² Σh |J_a(z,x)|²
    + i||z||²/2,
L_2=−c||Fg(x)||²−cκ²d Σ h L_a(x)²−i V_discrete(x).
These equations are exact, not a Taylor approximation to the bare finite difference action.

## 2. Joint strong first-order expansion on actual fixed quantum inputs

For any ψ∈C_c∞(R^n), on its compact support all source/phase coefficients and derivatives bounded. Extend those finitely many polynomial coefficient functions smoothly to bounded functions (with bounded derivatives) on full coordinate space, preserving their values on supp ψ; this does not alter original integral because ψ(x)=0 elsewhere. For ε small, √ε L_1+ε L_2 real magnitude bounded above by a small fraction of leading coercivity plus constant (L_1 at most linear ξ and quadratic z with bounded coefficients). Taylor remainders controlled by integrable Gaussian ξ/quartic z envelope times polynomials, uniformly x. More precisely |e^{√ε L1+ε L2}−1−√ε L1|≤C ε P(ξ,z)e^{b√ε(|ξ|+||z||²)+Cε} for bounded extensions, with polynomial P fixed. Multiply by f_ξ; uniform joint L²_ξ L¹_z polynomial bounds follow from leading coercivity. Minkowski and L² translation invariance show integrated operator remainder O_ψ(ε) in joint L²(ξ,y).

Replace ψ(y−ε^.75 z) by ψ(y) in leading term: L²_y difference ≤ε^.75 |z| ||∇ψ||_2, weighted joint integrable, hence O(ε^.75)=o(√ε). In L1 first order term simultaneously translate bounded coefficient times ψ, whose H¹ norms controlled by polynomial (ξ,z), same argument yields o(√ε). Therefore
A_ε ψ = M(ξ) ψ(y)+√ε B(ξ,y) ψ(y)+o_ψ(√ε) in joint L²,
M(ξ)=∫ f_ξ(z) dz,
B(ξ,x)=∫ f_ξ(z) L_1(ξ,z;x) dz.
N=∫ M² dξ∈(0,∞). This is actual quantum amplitude convergence; not frozen labels. The common removed scalar depends ε, dimension, acceleration normalization, not ψ. Therefore after dividing integrated trace by its common leading scalar N (including those removed factors), the rescaled terminal expectation on normalized ψ equals
1+√ε ⟨A_beta⟩_ψ+o(√ε),
A_beta(x)=2 Re [∫ M B dξ]/N.

## 3. Exact flat shift cancellation and current angular identity

The first source-shift term of L1 vanishes in the integrated leading correction:
∫dξ M(ξ)∫dz f_ξ(z)(ξ−F0(z)) = −(1/(2c))∫ M ∇ξ M =0
by integrable tails and differentiation. Thus all Fg terms from translating the acceleration center cancel at this order, with no assumption potential/gradient trace terms vanish below quarter. The imaginary kinetic term also has zero real contribution. Define positive weights
m_a=(1/N)∫dξ M(ξ)∫dz f_ξ(z) X_a(z).
They are finite and strictly positive for each cell where evaluation nonzero (constant mode ensures this). The leading joint weight is invariant under a *simultaneous global* O(4) species rotation of the entire z mode configuration: F0,X_a depend only on squared species lengths, measure dz rotation invariant. Hence at each node under this weighted average
E[z_s(a)z_t(a)]=δ_st m_a/4,
E|J_a(z,x)|²=m_a Y_a(x)/4.
No independent cell or mode angular rotations assumed; a global rotation suffices to make the 4x4 local covariance scalar. This retains actual spatial gradients/current contribution not present in B73 homogeneous limit.

Substitution gives exact leading profile
boxed:
A_beta(x)=−2c κ² Σ_a h_a m_a [ d(U_a(x)−G0/κ)+(d−1)Y_a(x)/2 ].
The d-1 gradient coefficient is negative for positive beta<1/4, zero at beta=0, positive for negative beta. The genuine quartic/potential coefficient d always positive. At constant spatial mode configurations all Y=0 and U is a nonconstant stable interacting polynomial; at least one positive m_a, hence A_beta is nonconstant on full mode space. The geometric G0 term is scalar and cancels in state ratios. Choose two fixed normalized smooth compact ψ1,ψ2 supported near different constant configurations with distinct A_beta expectations (continuity implies such small neighborhoods), without changing them with ε.

Then scalar-independent actual trace ratio
E_ε[ψ1]/E_ε[ψ2] = 1+√ε (⟨A_beta⟩_1−⟨A_beta⟩_2)+o(√ε).
No common scalar calibration can give terminal effect I+o(ε) on both fixed states. In particular if this prescribed short-cell family is repeated as a putative finite-generator discretization with common scalar normalization and unchanged time scale, it fails the necessary infinitesimal TP trace condition on the fixed core. This is stronger than B95 exact finite-step compactness for this flat measure; an exact-TP limit with ordinary finite generator on the core cannot be claimed by simply tending ε to zero while leaving this scalar choice unchanged. A non-Markovian composition, domain/time rescaling or additional effects are not excluded.

## 4. Scientific scope

This is B73's homogeneous normal Schur potential defect extended to the full spatial gradient and momentum-current tensor with actual all-cell noncommuting *coordinate* propagation (no canonical source operator substituted). For true positive beta the gradient term can give gain opposing loss from U; complete cancellation impossible for all fixed input states because constant configurations vary U with zero gradient. B95 covers arbitrary mild-growth scalar measure for exact finite-step all-input TP; this leading defect specifically assumes flat acceleration Lebesgue. A nonflat ε-dependent measure may change shift contribution and leading coefficients (A84/D84 tuning at quarter is different), physical metric domain and quantum-dependent nonpolynomial path corrections unresolved. Does not prove actual original OWD dynamical generator is this branch, or exclude alternative β-quarter singular scaling or physical constraint state spaces. No physical GIE/no-go.
