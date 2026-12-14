# A196 — Velocity-dimension threshold for the fully monitored energy residual

3 December 2026 — Agent A. **PROVED for the direct-prepoint, ordinary-endpoint, finite-dimensional monitored-energy protoaction; a physical OWD instrument is not derived.** Independent extension of C126 and D141's convex finite-source criterion, with D143's noncompact-record distinction respected.

## Setup and radial mass

For n>=1 quantum coordinates q and H_Q=|p|²/2+V(q), V(q)=sum_j omega_j² q_j²/2, consider the n-coordinate C126 protoaction W=int[M xdot²/2+x(|qdot|²/2+V(q))]dt, and quantum phase L_Q=|qdot|²/2−V+x(|qdot|²/2+V). At incoming x=xdot=0, the classical variation is the source |v|²/2+V, **the full canonical H_Q**, monitored through the positive real squared residual exp[−c epsilon (u−|v|²/2−V)²]. This is one scalar classical acceleration u=M xddot, one positive noise metric and an ordinary outgoing L²(q) pairing, not a derived covariant CQ reduction.

Set r=sqrt(epsilon), delta=epsilon^(3/4), xi=r u, v=epsilon^(−1/4)z, s=|z|²/2 and nu=n/2. The leading positive even weight and its mass are
 f_xi(z)=exp[−c(xi−|z|²/2)²],
 M_n(xi)=int_R^n f_xi dz=C_n int_0^infty s^(nu−1) exp[−c(s−xi)²]ds,
 C_n=2^(nu−1)|S^(n−1)|.
The rescaled real order-r ket multiplier after dividing by M_n delta^n is exactly
 B_(n,xi)(q)=2c[xi−E_xi(s)]V(q)=−b_n(xi)V(q),
 b_n(xi)=M_n'(xi)/M_n(xi).                          (196.1)
The kinetic phase gives only an imaginary record scalar at order r; the trace coefficient is twice the expectation of B.

## The sharp sign result in n>=2

Since ∂_xi exp[−c(s−xi)²]=−∂_s exp[−c(s−xi)²], integration by parts gives
 M_n'(xi)=C_n(nu−1)int_0^infty s^(nu−2)exp[−c(s−xi)²]ds>0   (n>2),
 M_2'(xi)=C_2 exp(−c xi²)>0, and
 M_2(xi)=C_2 sqrt(pi)/(2sqrt(c))[1+erf(sqrt(c)xi)].       (196.2)
These are *strictly positive for every real record xi*. Thus for every prechosen **nonempty compact** S subset of R,
 b_*:=min_{xi in S} b_n(xi)>0   (n>=2).
Any finite nonzero positive raw record measure on S, including step-dependent and atomic laws, becomes a leading-mass-tilted probability law on S and has b_law>=b_*. Therefore the convex hull of {B_(n,xi):xi in S} is disjoint from the monitored data span W=span_R{I,H_Q} on the smooth common core: V(Q) is not a linear combination of I and H_Q=P²/2+V(Q).

For the fixed **whole coherent two-dimensional pure oscillator code**,
  psi_e=(|0>+|4>)/sqrt(2), psi_o=(|1>+|3>)/sqrt(2)
in the first oscillator and identical ground-state spectators, parity gives
 Vcode^* H_Q Vcode=E_* I_2, E_*=5omega_1/2+sum_{j>1}omega_j/2,
 Vcode^* V(Q)Vcode=diag(v_*,v_*+omega_1 sqrt(6)/4).
So every pure superposition has the same complete monitored source. On this fixed code, uniformly over all positive laws on S,
 t_o−t_e=−(omega_1 sqrt(6)/2) b_law sqrt(epsilon)+O(epsilon^(3/4)).
Exact two-trace scalar minimax then gives
 inf_{lambda>0} max_{a=e,o}|lambda t_a−1|
   >= [omega_1 sqrt(6) b_*/4+o(1)]sqrt(epsilon).        (196.3)
Both fixed-code traces equal 1+O(sqrt epsilon), so their two-state rate is Theta(sqrt epsilon). This is a genuine fully monitored **non-gravity** all-compact-record-support theorem in every velocity dimension n>=2, improving the negative-record-support-only statement in C126's one-coordinate oscillator. It is not a statement about infinite/noncompact laws or general physical CQ instruments.

## Why one velocity coordinate is exceptional

For n=1, nu=1/2, the integration-by-parts boundary in (196.2) is singular. Write J_nu(xi)=int_0^infty s^(nu−1)exp[−c(s−xi)²]ds. Differentiation and integration by parts of s^nu times the Gaussian gives
 J_nu''+2c xi J_nu'−2c(nu−1)J_nu=0.
At nu=1/2, J''+2c xi J'+cJ=0; any stationary point has J''=−cJ<0, so every zero of J' is a strict downward crossing. Since J'(0)>0 while J(xi)~sqrt(pi/c) xi^(−1/2) has negative derivative at sufficiently large positive xi, there is **exactly one** first-order blind record,
 xi_*=0.5409019456053884.../sqrt(c).                   (196.4)
At xi_* the leading B vanishes and a single permitted positive atomic record law cancels the square-root trace difference on every fixed source-matched pair. On either side b_1 changes sign. The dimension threshold arises from the radial density-of-velocity-states factor s^(n/2−1), not an additional channel or modified source.

For n>=2, b_n(xi)->0 as xi->+infinity (exponentially for n=2; (n/2−1)/xi for n>2), so **no** uniform bound is claimed over support sets expanding with epsilon. D143 separately proves a fixed-epsilon outgoing Radon-transform divergence for the *full unbounded Lebesgue* acceleration law; this is not the compact-xi asymptotic, and the order of limits cannot be exchanged. The Einstein tensor residual has extra unmonitored normal and mixed components and indefinite contractions; do not infer that its record laws have the same dimensional sign.
