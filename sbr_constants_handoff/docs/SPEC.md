# Spec: polydisperse MCT → SBR coupling constants (λ, Γ, Δσ², σ)

This file is the implementation contract. It is a transcription of the derivation
document "Polydisperse MCT–SBR constants: λ, Γ, Δσ² (derivation and discretisation)".
The physics is fixed: do not re-derive the formulas, and do not "correct" them towards
Appendix B of Laudicina, Janssen & Szamel (that appendix contains errors, see §9).

Dimension d = 3 throughout. Nothing here solves the SBR equation itself.

---

## 0. What to compute

Given the critical-point statics of an M-species mixture (a polydisperse system
discretised into M size classes), compute

| Symbol | Meaning |
| --- | --- |
| λ | MCT exponent parameter |
| Γ = Γ_dir + Γ_mix | coefficient of the gradient term of SBR (report both parts) |
| Δσ² | variance of the quenched SBR random field |
| σ | separation parameter (optional, needs statics at a second density) |

The bare diffusion constants D_α do not enter any of these.

---

## 1. Conventions and inputs

* Species α = 1…M, number fractions $x_\alpha$ ($\sum_\alpha x_\alpha = 1$), total number density $n_c$ at the critical point.
* Kob–Nauroth normalisation: $S_{\alpha\beta}(k)=N^{-1}\sum_{i\in\alpha}\sum_{j\in\beta}\langle e^{-i\mathbf k\cdot(\mathbf r_i-\mathbf r_j)}\rangle$, so $S\to\mathrm{diag}(x)$ at large $k$.
* Ornstein–Zernike: $S^{-1}(k)=\mathrm{diag}(1/x)-n\,c(k)$, with $c_{\alpha\beta}=c_{\beta\alpha}$.
* $F_i \equiv F^c(k_i)$: critical non-ergodicity matrix from the MCT solver **on the same grid** at $n_c$.
* $A_i \equiv S_i - F_i$ (symmetric positive definite).
* $N_{\alpha\beta} \equiv n_c/(x_\alpha x_\beta)$; $\circ$ = Hadamard (element-wise) product; juxtaposition = matrix product; Tr = species trace.
* Inner product: $\langle X, Y\rangle = \Delta k \sum_i \mathrm{Tr}[X_i^{\mathsf T} Y_i]$.

Inputs per grid point: $S_i, c_i, c'_i, \nabla^2 c_i, F_i$; also $S(0)$ and $c(0)$.
Also $(\partial c/\partial n_\gamma)_i$ for every species $\gamma$ (derivative of the direct correlation
matrix with respect to the partial density $n_\gamma=n x_\gamma$ at fixed other partial densities):
central differences of the closure, $[c(n_\gamma(1+\delta))-c(n_\gamma(1-\delta))]/(2n_\gamma\delta)$,
i.e. $2M$ closure evaluations; and $(\partial c/\partial n)_x=\sum_\gamma x_\gamma\,\partial c/\partial n_\gamma$.

---

## 2. Grid, quadrature, derivatives

Grid $k_i=(i-\tfrac12)\Delta k$, $i=1\dots N$, used for $k$, $p$ and $\ell$ alike.

Bipolar quadrature (midpoint rule in $\ell$):

$$
\int\!\frac{d^3p}{(2\pi)^3}\,f(p,\ell)\approx\sum_{j=1}^{N}\ \sum_{l=|i-j|+1}^{\min(i+j-1,\,N)} w_{ijl}\,f(p_j,\ell_l),
\qquad w_{ijl}=\frac{\Delta k^2\,p_j\,\ell_l}{4\pi^2\,k_i}.
$$

Invariants per triple $(i,j,l)$ with $k=k_i$, $p=p_j$, $\ell=\ell_l$:

$$
K_a=\tfrac12(k^2-p^2+\ell^2),\quad K_p=\tfrac12(k^2+p^2-\ell^2),\quad P_a=\tfrac12(k^2-p^2-\ell^2),
\quad \cos\theta=\frac{K_p}{kp},\quad G=-\frac{\ell^2K_p+p^2K_a}{p}.
$$

Precompute per $l$: $P_l=c_lF_l$, $P_l^{\mathsf T}=F_lc_l$, $Q_l=c_lF_lc_l$.
Per $j$ and argument $X$: $X_jc_j$, $c_jX_j$, $c_jX_jc_j$, and the same with $c'_j$, $\nabla^2c_j$.

Derivatives of $A$ (and of $c$ if no analytic form): fourth-order central differences,

$$
f'_i\approx\frac{f_{i-2}-8f_{i-1}+8f_{i+1}-f_{i+2}}{12\Delta k},\qquad
f''_i\approx\frac{-f_{i-2}+16f_{i-1}-30f_i+16f_{i+1}-f_{i+2}}{12\Delta k^2},
$$

with even extension at the origin ($f_0=f_1$, $f_{-1}=f_2$, valid on the midpoint grid) and
one-sided stencils at the cutoff. Radial Laplacian: $\nabla^2f=f''+2f'/k$.
For $c$, prefer the analytic closure (e.g. Percus–Yevick mixture), or
$c'(k)=-4\pi\int dr\,r^3c(r)j_1(kr)$ and $\nabla^2c(k)=-4\pi\int dr\,r^4c(r)j_0(kr)$.

---

## 3. Core kernel and stability operator

For a matrix-valued function $X$ on the grid:

$$
\mathcal K_0[X]_{ijl}=K_a^2\,Q_l\circ X_j+K_aK_p\big[P_l\circ(X_jc_j)+P_l^{\mathsf T}\circ(c_jX_j)\big]+K_p^2\,F_l\circ(c_jX_jc_j),
$$

$$
Y_0[X]_i=N\circ\sum_{j,l}\frac{w_{ijl}}{k_i^4}\,\mathcal K_0[X]_{ijl},\qquad
C_0[X]_i=A_i\,Y_0[X]_i\,A_i .
$$

$Y_0^{(1)}$ is $Y_0$ with $w_{ijl}$ replaced by $w_{ijl}\cos\theta_{ijl}$ (l = 1 channel).

The mode-coupling functional is $\mathcal F[F,F]=\tfrac12 Y_0[F]$ (with $X\to F$), and the
long-time MCT equation reads $F=S-\big(S^{-1}+\mathcal F[F,F]\big)^{-1}$.

Exact discrete adjoint (same weights $\Delta k$ on both sides of $\langle\cdot,\cdot\rangle$):

$$
C_0^\dagger[B]_j=\sum_{i,l}\frac{w_{ijl}}{k_i^4}\Big\{K_a^2\,\tilde B_i\circ Q_l+K_aK_p\big[(\tilde B_i\circ P_l)\,c_j+c_j\,(\tilde B_i\circ P_l^{\mathsf T})\big]+K_p^2\,c_j(\tilde B_i\circ F_l)c_j\Big\},
\qquad \tilde B_i=N\circ(A_iB_iA_i).
$$

---

## 4. Critical eigenvectors (Kob–Nauroth normalisation)

1. $H$: dominant right eigenvector of $C_0$ on symmetric matrices ($N\cdot M(M+1)/2$ unknowns), power iteration or Arnoldi. Eigenvalue $E_0\approx1$.
2. $\hat H$: dominant eigenvector of $C_0^\dagger$.
3. Normalise: $s_1=\langle\hat H,H\rangle$, $s_2=\Delta k\sum_i\mathrm{Tr}[\hat H_iH_iA_i^{-1}H_i]$; then
   $H\leftarrow(s_1/s_2)\,H$, $\hat H\leftarrow(s_2/s_1^2)\,\hat H$.
   Afterwards $\langle\hat H,H\rangle=1$ and $\langle\hat H,HA^{-1}H\rangle=1$ (this also fixes the sign).

---

## 5. λ

$$
\mathcal F[H,H]_i=\tfrac12\,N\circ\sum_{j,l}\frac{w_{ijl}}{k_i^4}\Big\{K_a^2(c_lH_lc_l)\circ H_j+K_aK_p\big[(c_lH_l)\circ(H_jc_j)+(H_lc_l)\circ(c_jH_j)\big]+K_p^2H_l\circ(c_jH_jc_j)\Big\},
$$

$$
\lambda=\Delta k\sum_i\mathrm{Tr}\big[\hat H_i\,A_i\,\mathcal F[H,H]_i\,A_i\big].
$$

---

## 6. Γ = Γ_dir + Γ_mix

Building blocks for an argument $X$ ($X_j$ at $p_j$; $c_l,F_l,P_l,Q_l$ at $\ell_l$):

$$
B_1=P_l\circ(X_jc_j)-P_l^{\mathsf T}\circ(c_jX_j),\quad
B_2=P_l^{\mathsf T}\circ(c'_jX_j)-P_l\circ(X_jc'_j),\quad
B_3=F_l\circ(c'_jX_jc_j-c_jX_jc'_j).
$$

$$
y_1[X]_i=N\circ\sum_{j,l}\frac{w_{ijl}}{k_i^4}\Big\{-\tfrac12k_iK_a\,B_1+\frac{K_aK_p^2}{2k_ip_j}B_2+\frac{K_p^3}{2k_ip_j}B_3\Big\},
\qquad
y_1^{(1)}[X]_i=N\circ\sum_{j,l}\frac{w_{ijl}}{k_i^4}\Big\{\tfrac12G\,B_1+\tfrac12K_aK_p\,B_2+\tfrac12K_p^2\,B_3\Big\}.
$$

$$
\begin{aligned}
\mathcal Y_2[X]_i=N\circ\sum_{j,l}\frac{w_{ijl}}{k_i^4}\Big\{&-\frac{1}{2k_i^2}\mathcal K_0[X]_{ijl}-\tfrac14\ell_l^2\,Q_l\circ X_j
+\tfrac14(2K_a-P_a)\big[P_l\circ(X_jc_j)+P_l^{\mathsf T}\circ(c_jX_j)\big]\\
&-\tfrac14G\big[P_l\circ(X_jc'_j)+P_l^{\mathsf T}\circ(c'_jX_j)\big]
+\tfrac18K_aK_p\big[P_l\circ(X_j\nabla^2c_j)+P_l^{\mathsf T}\circ(\nabla^2c_j\,X_j)\big]\\
&+\big[\tfrac32K_p-\tfrac14(k_i^2+2K_p+p_j^2)\big]F_l\circ(c_jX_jc_j)
+\tfrac18K_p^2\,F_l\circ(\nabla^2c_j\,X_jc_j+c_jX_j\nabla^2c_j)-\tfrac14K_p^2\,F_l\circ(c'_jX_jc'_j)\Big\}.
\end{aligned}
$$

(General $d$: $-1/(2k^2)\to(1-d/2)/k^2$, $2K_a-P_a\to(d-1)K_a-P_a$, $\tfrac32K_p\to\tfrac d2K_p$, prefactors $1/3\to1/d$ below.)

Algorithm:

1. $Y0H_i=A_i^{-1}H_iA_i^{-1}$.
2. $y1_i=y_1[H]_i$ (antisymmetric).
3. $\mathcal C_{2,i}=A_i\,\mathcal Y_2[H]_i\,A_i+\tfrac18\big[\nabla^2A_i\,Y0H_i\,A_i+A_i\,Y0H_i\,\nabla^2A_i\big]-\tfrac14A'_iY0H_iA'_i+\tfrac12\big[A'_i\,y1_i\,A_i-A_i\,y1_i\,A'_i\big]$.
4. $\Gamma_{\rm dir}=-\tfrac13\,\Delta k\sum_i\mathrm{Tr}[\hat H_i\,\mathcal C_{2,i}]$.
5. $\Phi_i=\tfrac12\big(A'_iA_i^{-1}H_i-H_iA_i^{-1}A'_i\big)+A_i\,y1_i\,A_i$ (antisymmetric; vanishes for M = 1).
6. Solve $\Psi_i-A_i\,Y_0^{(1)}[\Psi]_i\,A_i=\Phi_i$ for antisymmetric $\Psi$ ($N\cdot M(M-1)/2$ unknowns): matrix-free GMRES; fixed point $\Psi\leftarrow\Phi+AY_0^{(1)}[\Psi]A$ as fallback if its spectral radius is < 1.
7. $\Gamma_{\rm mix}=-\tfrac13\,\Delta k\sum_i\mathrm{Tr}\Big[\hat H_i\Big\{\tfrac12\big(A'_iY_0^{(1)}[\Psi]_iA_i-A_iY_0^{(1)}[\Psi]_iA'_i\big)+A_i\,y_1^{(1)}[\Psi]_i\,A_i\Big\}\Big]$.
8. $\Gamma=\Gamma_{\rm dir}+\Gamma_{\rm mix}$, units of length² (e.g. mean diameter²). Report both parts.

Background: Γ is minus the $q^2$ coefficient of the critical eigenvalue of the generalised
stability operator $C_q[X]=A(k_+)Y_q[X]A(k_-)$. For M ≥ 2, $C_q$ has an O(q) part
(antisymmetric in species), so $-\Gamma q^2=\langle\hat H,C_2H\rangle+\langle\hat H,C_1(1-C_0)^{-1}C_1H\rangle$;
the second term is Γ_mix.

---

## 7. Δσ² and σ

The noise couples to the critical mode through the vertex with one zero-momentum leg. There
the triplet direct correlation function is fixed by an exact sum rule,
$c_3(k,-k;0)=\partial c/\partial n_\gamma$, so the exact vertex is
$\delta_{\alpha\gamma}c_{\alpha\nu}(k)+n\,x_\alpha\,\partial c_{\alpha\nu}(k)/\partial n_\gamma$.
The paper's Eq. (84) keeps only the first (convolution) term; do **not** use that form.

$$
\mu_\gamma=\Delta k\sum_i\Big\{\frac{1}{x_\gamma}\big[c_iF_i\hat H_iA_i\big]_{\gamma\gamma}
+n_c\,\mathrm{Tr}\Big[\hat H_iA_i\Big(\frac{\partial c}{\partial n_\gamma}\Big)_iF_i\Big]\Big\}.
$$

Report $\mu_\gamma$ also without the second term (paper's convolution form) for comparison.

The $q\to0$ memory vertex has the same zero-momentum leg, so use $\tilde c=c+n_c(\partial c/\partial n)_x$ there:

$$
m_x=\frac{n_c\,\Delta k}{4\pi^2}\sum_ik_i^2\Big\{\mathrm{Tr}[\tilde c_iF_i\tilde c_iF_i]+\tfrac23k_i\,\mathrm{Tr}[c'_iF_i\tilde c_iF_i]+\tfrac15k_i^2\,\mathrm{Tr}[c'_iF_ic'_iF_i]\Big\},
\qquad \tilde c_i=c_i+n_c\sum_\gamma x_\gamma\Big(\frac{\partial c}{\partial n_\gamma}\Big)_i .
$$

Report Δσ² both with this $m_x$ and with $\tilde c\to c$ (standard MCT limit); they differ by about 11 % at M = 1.

$$
F^c(0)=S(0)-\frac{x\,x^{\mathsf T}}{x^{\mathsf T}S(0)^{-1}x+m_x},\qquad
x^{\mathsf T}S(0)^{-1}x=1-n_c\sum_{\alpha\beta}x_\alpha x_\beta c_{\alpha\beta}(0),
$$

$$
\Delta\sigma^2=n_c\,\mu^{\mathsf T}F^c(0)\,\mu .
$$

Do not evaluate $F^c$ naively at $q=0$: in a Brownian mixture the memory kernel diverges like
$W/q^2$ (interdiffusion), so use the formula above.

Diagnostic split (exact), with $\bar\mu=\sum_\gamma x_\gamma\mu_\gamma$ and $\delta\mu=\mu-\bar\mu\mathbb 1$:

$$
\Delta\sigma^2=n_c\Big[\bar\mu^2F_{NN}(0)+2\bar\mu\,\mathbb 1^{\mathsf T}S(0)\,\delta\mu+\delta\mu^{\mathsf T}S(0)\,\delta\mu\Big],\qquad
F_{NN}(0)=\mathbb 1^{\mathsf T}S(0)\mathbb 1-\frac{1}{x^{\mathsf T}S(0)^{-1}x+m_x}.
$$

Report the three parts (total density, cross, composition).

σ (optional): with statics $S_n, c_n$ at $n=n_c(1+\varepsilon)$ (hard spheres: $\varphi=\varphi_c(1+\varepsilon)$),

$$
\sigma\approx\Delta k\sum_i\mathrm{Tr}\Big[\hat H_i\Big(S_{n,i}-\big(S_{n,i}^{-1}+\mathcal F_n[F^c,F^c]_i\big)^{-1}-F^c_i\Big)\Big],
$$

where $\mathcal F_n$ uses $c_n$ and $N_n=n/(x_\alpha x_\beta)$, with $F^c$ held fixed.

The polydisperse SBR equation is then
$s(\mathbf x)+\sigma=-\Gamma\nabla^2g-\lambda g^2+\partial_t\!\int_0^t g(t-\tau)g(\tau)d\tau$,
$[\![s(\mathbf x)s(\mathbf x')]\!]=\Delta\sigma^2\delta(\mathbf x-\mathbf x')$,
$F_{\alpha\beta}(k,t)\approx F^c_{\alpha\beta}(k)+H_{\alpha\beta}(k)[\![g]\!]$.

---

## 8. Validation (implement as automated tests)

| ID | Test | Pass criterion |
| --- | --- | --- |
| T1 | Adjoint identity $\langle B,C_0[X]\rangle=\langle C_0^\dagger[B],X\rangle$, random $B,X$ | machine precision |
| T2 | Convention check against the solver: $F-\big(S-(S^{-1}+\tfrac12Y_0[F])^{-1}\big)$ | at solver tolerance |
| T3 | Critical eigenvalue $E_0$ | ≈ 1 (deviation consistent with accuracy of $n_c$) |
| T4 | M = 1, Percus–Yevick hard spheres, grid N = 100, Δk = 0.4 (φ_c ≈ 0.515912) | λ ≈ 0.735, Γ ≈ 0.071 σ_HS² (refs. 27, 70), Γ_mix = 0; μ ≈ −0.48 (sum-rule vertex; ≈ −0.011 with the convolution vertex), F_c(0) ≈ 0.0057 (0.0051 with $\tilde c$), Δσ² ≈ 1.3×10⁻³ (1.2×10⁻³ with $\tilde c$). Reference implementation: `reference/mono_newton.py`, `reference/mono_sumrule.py`. The paper's Δσ² = 0.0045 is not reproduced by any version; do not use it as a target. |
| T5 | Artificial labelling: M = 2, 3 identical species ($c_{\alpha\beta}=c$, $S_{\alpha\beta}=x_\alpha\delta_{\alpha\beta}+x_\alpha x_\beta(S-1)$, $F$ from the mixture solver) | λ, Γ, Δσ² equal the M = 1 values; Φ ≈ 0 |
| T6 | Grid convergence in Δk and N; 2nd- vs 4th-order derivatives | stable to the reported digits |
| T7 | Integrand oracle: `reference/verify_expansion.py`, `verify_identical.py`, `verify_sumrule_vertex.py`, `verify_mu_identical.py` | integrands of §3, §6 and §7 agree pointwise with the reference formulas |
| T8 | Composition diagnostics | three-part split of §7 reported; composition part vanishes like δ² as polydispersity δ → 0 and converges as M grows; with identical species μ_γ is the same for every γ |

Do not report polydisperse numbers before T1–T5 pass.

---

## 9. Do not "fix" the formulas towards the paper

Appendix B of the paper, as printed, gives the wrong Γ:
(B2) lacks the minus sign; (B6) is already the full O(q) coefficient while (B5) halves it,
so −¼(q·w)² must be −(q·w)²; (B7) has k⁵ where k⁴ is correct; (B9)–(B11) drop the density n,
the −(k̂·q)²(∂ₖA)²/4 term and parts of the trace; (B12) is wrong; (A36) is not similar to
(A33). Separately, the paper's noise coupling μ, Eq. (84) (from (A35) and (77)), uses the convolution
vertex at a zero-momentum leg, where an exact sum rule fixes the triplet term; §7 restores it.
The formulas in this spec are the corrected ones. If T4 fails, debug the code, and
report the discrepancy rather than editing the spec.

---

## 10. Performance notes

* Cost per operator application is O(N³M²): inside the (i, j, l) sum only Hadamard products
  of precomputed matrices appear. Vectorise over l (NumPy) or JIT the triple loop (Numba).
* Optional O(N²M²): every weight is ℓ times a polynomial in ℓ² of degree ≤ 3 and the l-range
  for each (i, j) is contiguous, so prefix sums over l of ℓ^(2m+1)·{Q_l, P_l, F_l} replace the
  inner loop.
* Store H and Ĥ as symmetric (M(M+1)/2 per k), Ψ as antisymmetric (M(M−1)/2 per k).
