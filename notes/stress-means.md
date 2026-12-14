# A183 — Smooth absolutely continuous blind-record laws and an exact stress-span representation

**2 December 2026 — Agent A. PROVED in the declared positive finite-regulator first-order effect, under uniform translation-covariant quadrature; the actual gauge-reduced OWD history measure remains OPEN.** Strengthens A182: the blindness of the order-\(\sqrt\epsilon\) trace effect to differences between states with the **same full ten mean stress components** is neither an accident of a singular delta-record law nor of a particular Gaussian input pair. One can choose **a smooth, compactly supported, full-dimensional positive reference density** that has the same property. This is a caution against over-strengthening the Lead manuscript's existing four-normal-source theorem.

## 1. The leading effect becomes an explicit linear functional of full \(T_{\mu\nu}\)

Use the exact A182 source identity
\[
B_\nu
 = 2c\kappa\sum_x\sqrt{h_x}\,\mathbb E_\nu\xi_{TF,x}:S_{TF,x}
  +c\sum_x\left[\frac{6\beta-1}{3}P_x+
                 \frac{1-4\beta}{2}Z_x\right]Y_x
  +2c(1-4\beta)\sum_x(Z_x-P_x)U_x .
\]
If the first-order record law has the *cellwise ratio*
\[
 \boxed{\quad P_x/Z_x=\frac{1-4\beta}{2(1-2\beta)}=:R_*,\quad
 \forall x,\qquad \beta<1/4, \quad}                    \tag{183.1}
\]
then a direct calculation gives the exact algebraic coefficient identity
\[
 c\left[\frac{6\beta-1}{3}P_x+\frac{1-4\beta}{2}Z_x\right]
   = \frac{c(1-4\beta)}{3(1-2\beta)}Z_x,
\]
\[
 2c(1-4\beta)(Z_x-P_x)
   =\frac{c(1-4\beta)}{1-2\beta}Z_x,
\]
and hence, **as a polynomial/operator on the finite Fourier Weyl form core**,
\[
 \boxed{
 B_\nu=
  2c\kappa\sum_x\sqrt{h_x}\,\mathbb E_\nu\xi_{TF,x}:T_{TF,x}
  +\frac{c(1-4\beta)}{6(1-2\beta)}
     \sum_x Z_x[3T_{nn}(x)-\operatorname{tr}_{sp}T(x)].
 }                                                       \tag{183.2}
\]
The identity uses \(T_{TF}=S_{TF}\) and \(Y+3U=[3e-\operatorname{tr}_{sp}T]/2\), with the manuscript's stress operator ordering. In particular, the leading positive record law's real trace-effect multiplier is **itself in the real span of ordinary full Hilbert-stress components**, plus the separate record-dependent scalar \(b_{H,\nu}I\). Thus **every** pair with equal all-ten stress expectations has an identical first-order trace effect, even if the preparations are neither Gaussian nor translation invariant. Any first-order operator Ward contact already incorporated in the manuscript's \(B_\nu\) is handled at this declared regulator; this statement does not assert anything about the physical constrained quotient or higher-order effects.

## 2. A smooth positive compact record density exists, not just a delta law

A182 proved a single-point trace-record \(\xi_{tr,x}=t_*\sqrt{h_x}\), \(\xi_{TF,x}=0\) satisfying (183.1) for every \(\beta<1/4\), on any allowed **translation-covariant uniform Fourier quadrature with constant mode**. Its key scalar function is
\[
 F(t):=\frac{P_x(t)}{Z_x(t)}-R_*,
 \quad F(0)=-R_*<0,\quad
 \lim_{t\to\infty}F(t)
 =\frac{3}{2(1-2\beta)}>0.
\]
All \(P_x,Z_x\) are continuous in the finitely many real record coordinates; for uniform translation-invariant laws their ratio is independent of x.

Choose two finite \(t_1<t_*\) and \(t_2>t_*\) with **strictly opposite signs** of the linear form
\[
 H_x(t):=P_x(t)-R_*Z_x(t);
\]
such choices exist, e.g. \(t_1=0\) and sufficiently large \(t_2\). Let \(d\nu_{t_j,\sigma}(\xi)\) be an ordinary nonnegative \(C^\infty_c\) probability density in the **entire spatial record coordinate space** formed by translating the same radially symmetric compact mollifier of width \(\sigma>0\) to the center
\(\xi_{tr,x}=t_j\sqrt{h_x},\ \xi_{TF,x}=0\). For small enough \(\sigma\), continuity preserves the signs of the mean values
\[
 H_x(\nu_j)=\mathbb E_{\nu_j}P_x(\xi)
            -R_*\mathbb E_{\nu_j}Z_x(\xi).
\]
The uniform spatial translation action permutes/orthogonally rotates cells and leaves each center plus radial mollifier invariant. Therefore \(H_x(\nu_j)/h_x\) is constant across all x. Note \(P_x(\nu)\) and \(Z_x(\nu)\) are **affine linear in the reference probability law \(\nu\)** (the normalized leading velocity moment \(E_\xi X_z(x)\) is fixed for each record before law averaging). A convex mixture \(\nu=\theta\nu_1+(1-\theta)\nu_2\), with \(\theta\in(0,1)\) chosen to make this one scalar H vanish, thus obeys (183.1) *at every cell*. This \(\nu\) has a genuine nonnegative **smooth compact full-dimensional density**, absolutely continuous with respect to Euclidean spatial-record Lebesgue measure; there are no atoms, singular constraints or delta functions. If desired, choose \(t_1,t_2\) arbitrarily close to \(t_*\) and then \(\sigma\) sufficiently small, making the entire smooth law supported in an arbitrarily small full-dimensional neighborhood of the A182 blind record. No proof that this artificially selected positive density is an Einstein action-derived FP/BRST physical law is offered.

For one spatial cell with 4 real scalar velocity species, the distribution of the positive scalar \(X=|z|^2\) is explicit,
\[
 d\mu_t(X)\propto X\,e^{-\kappa^2(1-\beta)(X-\alpha_\beta t/[\kappa^2(1-\beta)])^2}\,dX,\quad X>0,
\]
with \(\alpha_\beta=\kappa(1-2\beta)/(2\sqrt{1/3-\beta})\). At \(\kappa=1\) and \(\beta=0\), a single point blind center is \(t_*=0.28919757564\). An **actual smooth \(C^\infty_c\) nonnegative bump law** on \(t\), centered at \(t_c\) with width \(\sigma=.006\), has the exact blind mean condition at \(t_c=0.28919776514\). Adding an independent centered smooth compact density in the five spatial TF record coordinates leaves \(E_\xi X\) unchanged at leading quartic order because \(F_{0,TF}(z)=0\) and the TF contribution \(e^{-c\|\xi_{TF}\|^2}\) factors out of normalized \(\mu_\xi\). At \(\beta=-.5,.12,.24\) the corresponding smooth scalar centers are \(t_c=.66401847,.15983328,.01201300\). These one-cell numerical roots are checks, not exact values on the complete 3D Fourier grid.

## 3. Consequences and limits

- For **some** permitted smooth compact positive record laws, the real \(O(\sqrt\epsilon)\) bare trace correction is exactly **an expectation of full \(T_{\mu\nu}\)**. Consequently two preparations with the same *full* pointwise mean tensor cannot be distinguished by that first-order trace coefficient. This shows that the manuscript's **record-law-uniform** \(\Omega(\sqrt\epsilon)\) statement cannot simply be strengthened to fixed all-ten-stress-matched preparations without changing the problem or going to higher asymptotic order.
- For a different selected law, e.g. zero whitened record, A182's explicit genuinely full-stress-mean-matched Gaussian pair does produce a nonzero \(O(\sqrt\epsilon)\) gap. Thus **the mean-stress fiber and the allowed record law both matter**.
- An engineered smooth density is not automatically the physical metric measure. Nor does vanishing the first-order difference prove the full kernel has a scalar TP normalizer at finite ε, or that all-state physical constraint pairing is possible. The original arbitrary-law theorem uses only four *normal* source means, and remains intact.
