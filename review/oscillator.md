# Stationary oscillator record

Internal mathematical review by D, 3 December 2026. Extract from D147, section 1. The calculation concerns the fixed record in the manuscript.


Use B197's exact prepoint prescription, c>0, omega>0, r=sqrt(epsilon), delta=r^(3/2), s=z^2/2, V(q)=omega^2 q^2/2. At x=xdot=0, the quantum phase is irs-ir^2 V(q); the rescaled classical record is xi=r M xddot. The normalized ket at a fixed record is

 A_r psi(y) = M_1(xi)^(-1) integral dz H_r(y-delta z,z),

 H_r(q,z) = exp[-c(s-xi+r V(q))^2 + irs-ir^2 V(q)] psi(q).

No extra endpoint or acceleration convention is implied. The mass M_1(xi)=integral exp[-c(s-xi)^2] dz has M_1'(0)>0 and tends to zero as xi -> +infinity (split the s-integral with density s^(-1/2) at xi/2; the near-peak term is O(xi^(-1/2))). Hence there is a positive stationary point xi_*. No uniqueness assumption is necessary.

**Integration by parts.** Integrating d[z exp(-c(s-xi)^2)]/dz gives 4c E[s(s-xi)]=1. Since M_1'/M_1=2c E[s-xi], one obtains M_1''+2c xi M_1'+c M_1=0. At xi_*: E[s]=xi_*, Var(s)=1/(4c), M_1''/M_1=-c.

**Control the translation before doing the local expansion.** The weight f(z)=exp[-c(s-xi_*)^2] is even, with quartic decay. The extra real exponent is 2cr(xi_*-s)V-cr^2 V^2 <= c xi_*^2 for V>=0 and r>=0. For each fixed Schwartz column and r in [0,1], the q derivatives of H_r up to order two and r derivatives up to order three (of its unshifted version) have L2(q) norms bounded by f(z) times a polynomial in |z| and finite Schwartz seminorms; the extra real exponent bound holds for every q. Translation preserves L2 norms. Taylor with integral remainder and Minkowski therefore give

 || A_r psi - M_1^(-1) integral H_r(y,z) dz ||_2
 <= delta^2/(2M_1) integral z^2 sup_{0<=r<=1} ||partial_q^2 H_r(.,z)||_2 dz = O(r^3).

The linear term -delta z partial_q H_r is odd in z and integrates to zero exactly, not just at leading order. This is the crucial improvement over the generic O(r^(3/2)) translation bound. The third r-derivative bound justifies an L2 O(r^3) local Taylor remainder. The omitted factor exp(-ir^2 V(y)) in B197's local-integral shorthand is unit modulus and does not affect the local squared norm; retain it or explicitly state this reason.

**Local coefficient.** At xi_*, the first real derivative vanishes. The local amplitude expansion is

 A_r psi = [1+ir E[s] + r^2(-c V^2/2 - E[s^2]/2 + i V ( -2c E[s(s-xi_*)]-1))] psi + O_L2(r^3).

Consequently t_psi = 1 - r^2(c <V^2>_psi + Var(s)) + O(r^3) for a unit input. The imaginary cross term does not alter the real coefficient. This is an ordinary fixed-record statement.

**Exact witness.** Let psi_+=(|0>+|4>)/sqrt(2), psi_-=(|1>+|3>)/sqrt(2). In units hbar=mass=1, H=omega(N+1/2), V=omega(a+a^dagger)^2/4. By parity and disjoint number supports W^* H W=5 omega I_2/2. With X=a+a^dagger, <n|X^4|n>=6n^2+6n+3, <0|X^4|4>=sqrt(24), <1|X^4|3>=10sqrt(6). Thus

 <V^2>_+ = omega^2(63+2sqrt(6))/16,
 <V^2>_- = omega^2(45+10sqrt(6))/16,
 Delta<V^2> = omega^2(18-8sqrt(6))/16 <0.

For the point law at xi_*, the optimized two-state scalar defect is

 eta = |t_+-t_-|/(t_++t_-)
     = c omega^2(8sqrt(6)-18) epsilon/32 + O(epsilon^(3/2)).

In particular eta=Theta(epsilon). This is a strictly positive sharp asymptotic coefficient. It is neither a law-uniform second-order lower bound nor a claim about epsilon-dependent blind mixtures; the point law is fixed in *rescaled* record coordinates, and its support must include xi_*. It concerns this pair, not automatically a minimax over all preparations. Retain this short paragraph: it explains why vanishing leading coefficient is not exact normalization and gives a useful internal countercontrol. Do not expand into another principal theorem.

Independent numerical cross-check executed locally (not a rerun of B's code): scipy quad on the full real line for moments, brentq on [0,2]; c=omega=1, xi_*=0.5409019456050599, Var(s)=0.24999999999982203. Exact finite ladder calculation with 12 levels gives H compression diag(2.5,2.5), V^2 compression diag(4.24368622,4.34343109). Quadrature of the full prepoint kernel including the translated potential, wavefunctions and phase: 160 Gauss-Legendre nodes on [-7,7], Simpson y integration on 1801 points [-10,10], normalized Hermite wavefunctions. Results for (t_+-t_-)/r^2:

| r | contrast/r^2 |
|---:|---:|
| .02 | .0472390211 |
| .01 | .0716033099 |
| .005 | .0852241574 |
| .0025 | .0923750109 |
| .00125 | .0960329495 |
| .000625 | .0978822115 |

Predicted limit .09974487139159. These are numerical cross-checks, not a proof or a full Einstein test; proof above supplies the rate.
