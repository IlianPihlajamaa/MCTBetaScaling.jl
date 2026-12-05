# SBR coupling constants for mixtures

This page explains how the package computes the coupling constants of the stochastic β-relaxation (SBR) equation,

```math
s(\mathbf x)+\sigma=-\Gamma\nabla^2 g-\lambda g^2+\partial_t\!\int_0^t g(t-\tau)\,g(\tau)\,d\tau,
\qquad [\![s(\mathbf x)s(\mathbf x')]\!]=\Delta\sigma^2\,\delta(\mathbf x-\mathbf x'),
```

for an $M$-component Brownian mixture, for example a polydisperse system discretised into $M$ size classes. The input is the critical-point statics. Near the transition, $F_{\alpha\beta}(k,t)\approx F^c_{\alpha\beta}(k)+H_{\alpha\beta}(k) [\mkern-3mu[g]\mkern-3mu]$.

The formulas follow `sbr_constants_handoff/docs/SPEC.md`, which is the contract for the implementation. The code sits next to the one-component code, one file per quantity, as `MixtureState` methods: `MixtureState` and the Y₀ operators in `src/BipolarKernel.jl`, the plateau map in `src/SteadyState.jl`, C₀ and the critical eigenvectors in `src/Stability.jl`, `compute_lambda` in `src/lambda.jl`, `compute_gamma` in `src/Gamma.jl`, `compute_mu`, `compute_Fc0`, `compute_DeltaSigma2` and `extrapolate_S0` in `src/DeltaSigma2.jl`, `compute_sigma_mixture` in `src/SeparationParameter.jl`. `compute_sbr_constants` (`src/MCTBetaScaling.jl`) runs them all on one pair of eigenvectors. The example pipeline for Percus–Yevick hard-sphere mixtures is `example/MixturePY.jl`.

Lengths are measured in the unit of the $k$-grid: the mean diameter for polydisperse systems and the big diameter for binaries. $\Gamma$ has units of length² and $\Delta\sigma^2$ units of length³ (it multiplies $\delta(\mathbf x-\mathbf x')$); $\lambda$ and $C$ are dimensionless. Example: pure small spheres of diameter 0.5 in big-diameter units give $\Gamma=0.0973\times0.5^2$ and $\Delta\sigma^2=1.15\times10^{-3}\times0.5^3$. The dimension is $d=3$ throughout. The bare diffusion constants do not enter any of the constants.

## 1. Conventions

* Species $\alpha=1\dots M$ have number fractions $x_\alpha$ with $\sum x_\alpha=1$. The total number density at the critical point is $n_c$.
* **Kob–Nauroth normalisation:** $S_{\alpha\beta}(k)=N^{-1}\sum_{i\in\alpha,j\in\beta}\langle e^{-i\mathbf k\cdot(\mathbf r_i-\mathbf r_j)}\rangle$, so $S\to\mathrm{diag}(x)$ at large $k$.
* **Ornstein–Zernike:** $S^{-1}(k)=\mathrm{diag}(1/x)-n c(k)$, with $c$ symmetric.
* **Plateau:** $F_i=F^c(k_i)$ is the critical non-ergodicity matrix, the solution of $F=S-(S^{-1}+\mathcal F[F,F])^{-1}$ on the same grid. We write $A_i=S_i-F_i$, which is symmetric positive definite.
* **Notation:** $N_{\alpha\beta}=n/(x_\alpha x_\beta)$; $\circ$ is the Hadamard (entrywise) product, juxtaposition is the matrix product, and $\mathrm{Tr}$ is the species trace.
* **Inner product:** $\langle X,Y\rangle=\Delta k\sum_i\mathrm{Tr}[X_i^{\mathsf T}Y_i]$.

## 2. Discretisation

**Grid.** All three wave-vector magnitudes, $k$, $p=\lvert \mathbf k-\mathbf q\rvert$ and $\ell$, live on the midpoint grid $k_i=(i-\tfrac12)\Delta k$ for $i=1\dots N$. `MixtureState` asserts this. The standard grid is $N=100$ and $\Delta k=0.4$, so $k_{\max}=40$.

**Bipolar quadrature.** The 3D integral uses the midpoint rule in $\ell$:

```math
\int\!\frac{d^3p}{(2\pi)^3}f(p,\ell)\approx\sum_{j=1}^N\sum_{l=|i-j|+1}^{\min(i+j-1,N)}w_{ijl}\,f(p_j,\ell_l),
\qquad w_{ijl}=\frac{\Delta k^2\,p_j\,\ell_l}{4\pi^2k_i}.
```

The triangle inequality fixes the $l$-range for each $(i,j)$. The integrands are built from the invariants $K_a=\tfrac12(k^2-p^2+\ell^2)$, $K_p=\tfrac12(k^2+p^2-\ell^2)$, $P_a=\tfrac12(k^2-p^2-\ell^2)$, $\cos\theta=K_p/(kp)$ and $G=-(\ell^2K_p+p^2K_a)/p$.

**Cost.** One application of an operator costs $O(N^3M^2)$ if done directly. Every weight is $\ell$ times a polynomial in $\ell^2$ of degree at most 3, and the $l$-range is contiguous. The code therefore precomputes prefix sums over $l$ of $\ell^{2m+1}\lbrace Q_l,P_l,F_l\rbrace$, with $P_l=c_lF_l$ and $Q_l=c_lF_lc_l$, and stores them in `MixtureState` as `sK0` and `sK01`. An application then costs $O(N^2M^2)$.

**Derivatives.**
* $A'$ and $A''$ use fourth-order central differences with the even extension at the origin ($f_0=f_1$, $f_{-1}=f_2$, valid on the midpoint grid) and one-sided stencils at the cutoff. This is `even_derivatives(…; scheme=:fd4)`; `Aderiv=:spline` uses a cubic spline instead, and test T6 checks the two against each other.
* $c'$ and $c''$ are entrywise quintic splines by default. When the closure is analytic, you pass them in as `dc=(c′, c″)`.
* The radial Laplacian is $\nabla^2f=f''+2f'/k$.

**Limits $q\to0$.**
* $c(0)$: by default, a polynomial in $k^2$ through the first three grid values. A closure can pass $S(0)=(\mathrm{diag}(1/x)-n\,c(0))^{-1}$ as the `S0` keyword, as for the one-component `compute_Fc0`.
* $S(0)=(\mathrm{diag}(1/x)-n c(0))^{-1}$.
* $\partial c/\partial n_\gamma$, the derivative with respect to the partial density at fixed other partial densities: central differences of the closure, $[c(n_\gamma(1+\delta))-c(n_\gamma(1-\delta))]/(2n_\gamma\delta)$. That is $2M$ closure evaluations, passed in as `dcdn`.

## 3. Core kernel and stability operator

```math
\mathcal K_0[X]_{ijl}=K_a^2\,Q_l\circ X_j+K_aK_p\big[P_l\circ(X_jc_j)+P_l^{\mathsf T}\circ(c_jX_j)\big]+K_p^2\,F_l\circ(c_jX_jc_j),
```

```math
Y_0[X]_i=N\circ\sum_{j,l}\frac{w_{ijl}}{k_i^4}\mathcal K_0[X]_{ijl},\qquad C_0[X]_i=A_i\,Y_0[X]_i\,A_i .
```

* The mode-coupling functional is $\mathcal F[F,F]=\tfrac12Y_0[F]$.
* $Y_0^{(1)}$ is $Y_0$ with $w_{ijl}\to w_{ijl}\cos\theta_{ijl}$, the $l=1$ channel.
* $C_0^\dagger$, the exact discrete adjoint of $C_0$ under $\langle\cdot,\cdot\rangle$, is implemented separately (`sbr_C0adj`). Its formula is in SPEC §3.

## 4. Critical eigenvectors

1. $H$ is the dominant right eigenvector of $C_0$, and $\hat H$ that of $C_0^\dagger$. Both are found by power iteration on symmetric matrices. The eigenvalue $E_0$ is 1 at the critical point and $1-O(\sqrt\varepsilon)$ slightly above it.
2. **Kob–Nauroth normalisation:** with $s_1=\langle\hat H,H\rangle$ and $s_2=\langle\hat H,HA^{-1}H\rangle$, set $H\leftarrow(s_1/s_2)H$ and $\hat H\leftarrow(s_2/s_1^2)\hat H$. Afterwards $\langle\hat H,H\rangle=\langle\hat H,HA^{-1}H\rangle=1$, which also fixes the sign.

## 5. Exponent parameter λ

```math
\lambda=\Delta k\sum_i\mathrm{Tr}\big[\hat H_i\,A_i\,\mathcal F[H,H]_i\,A_i\big].
```

## 6. Gradient coefficient Γ = Γ_dir + Γ_mix

$\Gamma$ is minus the $q^2$ coefficient of the critical eigenvalue of the generalised stability operator $C_q[X]=A(k_+) Y_q[X] A(k_-)$, where $k_\pm=\lvert \mathbf k\pm\mathbf q/2\rvert$.

For $M\ge2$, $C_q$ has an $O(q)$ part that is antisymmetric in the species. Second-order perturbation theory then gives

```math
-\Gamma q^2=\langle\hat H,C_2H\rangle+\langle\hat H,C_1(1-C_0)^{-1}C_1H\rangle .
```

The first term is $\Gamma_{\rm dir}$ and the second is $\Gamma_{\rm mix}$. The second term vanishes for $M=1$, and also when all species are identical.

**Building blocks.** $y_1$, $y_1^{(1)}$ and $\mathcal Y_2$ are the $O(q)$ and $O(q^2)$ parts of $Y_q$. They contain $c'$, $\nabla^2c$ and the invariants above. SPEC §6 gives them in full; in code they are `sbr_y1`, `sbr_y11` and `sbr_Y2`.

**Γ_dir.**

```math
\mathcal C_{2,i}=A_i\mathcal Y_2[H]_iA_i+\tfrac18\big[\nabla^2A_i\,Y0H_i\,A_i+A_i\,Y0H_i\,\nabla^2A_i\big]-\tfrac14A'_iY0H_iA'_i+\tfrac12\big[A'_iy1_iA_i-A_iy1_iA'_i\big],
```

with $Y0H_i=A_i^{-1}H_iA_i^{-1}$ and $y1=y_1[H]$. Then $\Gamma_{\rm dir}=-\tfrac13\langle\hat H,\mathcal C_2\rangle$.

**Γ_mix.**
1. Form the antisymmetric source $\Phi_i=\tfrac12(A'_iA_i^{-1}H_i-H_iA_i^{-1}A'_i)+A_i y1_i A_i$.
2. Solve $\Psi-A Y_0^{(1)}[\Psi] A=\Phi$ for antisymmetric $\Psi$, with matrix-free GMRES (Krylov.jl, relative tolerance 1e-12).
3. Then

```math
\Gamma_{\rm mix}=-\tfrac13\Big\langle\hat H,\ \tfrac12\big(A'Y_0^{(1)}[\Psi]A-AY_0^{(1)}[\Psi]A'\big)+A\,y_1^{(1)}[\Psi]\,A\Big\rangle .
```

## 7. Noise variance Δσ² and separation parameter σ

**Vertex.** The noise couples to the critical mode through a vertex with one zero-momentum leg. There an exact sum rule fixes the triplet direct correlation, $c_3(k,-k;0)=\partial c/\partial n_\gamma$. The vertex is therefore $\delta_{\alpha\gamma}c_{\alpha\nu}(k)+n x_\alpha \partial c_{\alpha\nu}(k)/\partial n_\gamma$, not the convolution form, Eq. (84) of arXiv:2512.13092:

```math
\mu_\gamma=\Delta k\sum_i\Big\{\frac{1}{x_\gamma}\big[c_iF_i\hat H_iA_i\big]_{\gamma\gamma}+n_c\,\mathrm{Tr}\Big[\hat H_iA_i\Big(\frac{\partial c}{\partial n_\gamma}\Big)_iF_i\Big]\Big\}.
```

**Frozen fluctuations at q → 0.** The same zero-momentum leg appears in the $q\to0$ memory, with $\tilde c=c+n_c\sum_\gamma x_\gamma \partial c/\partial n_\gamma$:

```math
m_x=\frac{n_c\Delta k}{4\pi^2}\sum_ik_i^2\Big\{\mathrm{Tr}[\tilde c_iF_i\tilde c_iF_i]+\tfrac23k_i\mathrm{Tr}[c'_iF_i\tilde c_iF_i]+\tfrac15k_i^2\mathrm{Tr}[c'_iF_ic'_iF_i]\Big\},
```

```math
F^c(0)=S(0)-\frac{x\,x^{\mathsf T}}{x^{\mathsf T}S(0)^{-1}x+m_x},\qquad \Delta\sigma^2=n_c\,\mu^{\mathsf T}F^c(0)\,\mu .
```

$F^c$ must not be evaluated naively at $q=0$. The limit $t\to\infty$ is taken before $q\to0$, and the two channels behave differently:

* **Total density.** The memory stays finite, so the frozen fraction is $m/(1+m)<1$. In elastic terms, $1-f_c(0)$ is the liquid's bulk modulus divided by the glass's longitudinal modulus. At $M=1$, $f_c(0)\approx0.44$.
* **Composition** ($x^{\mathsf T}v=0$). The interdiffusion memory diverges like $W/q^2$, so composition fluctuations are fully frozen: $F^c(0)v=S(0)v$.

**Output.** `compute_sbr_constants` returns:
* `Δσ2`: the sum-rule vertex with $\tilde c$ in $m_x$;
* `Δσ2_std`: the sum-rule vertex with $\tilde c\to c$ in $m_x$;
* `Δσ2_conv`: the paper's convolution vertex, kept for comparison only;
* `split`: the exact three-part split, with $\bar\mu=\sum_\gamma x_\gamma\mu_\gamma$ and $\delta\mu=\mu-\bar\mu\mathbb 1$:

```math
\Delta\sigma^2=n_c\Big[\underbrace{\bar\mu^2F_{NN}(0)}_{\rm density}+\underbrace{2\bar\mu\,\mathbb 1^{\mathsf T}S(0)\delta\mu}_{\rm cross}+\underbrace{\delta\mu^{\mathsf T}S(0)\delta\mu}_{\rm composition}\Big],\qquad F_{NN}(0)=\mathbb 1^{\mathsf T}S(0)\mathbb 1-\frac{1}{x^{\mathsf T}S(0)^{-1}x+m_x}.
```

The three parts can cancel strongly. For the Berthier mixture below they are 0.072, −0.130 and 0.059, summing to 1.8×10⁻³.

**Separation parameter.** `compute_sigma_mixture` applies one step of the plateau map with the statics at $n=n_c(1+\varepsilon)$, keeping $F^c$ fixed, and projects the result on $\hat H$:

```math
\sigma\approx\langle\hat H,\ S_n-(S_n^{-1}+\mathcal F_n[F^c,F^c])^{-1}-F^c\rangle .
```

This gives $\sigma=C\varepsilon$, and $C$ is obtained from $\varepsilon=10^{-6}$. For $M=1$ `compute_C` takes the same derivative analytically in $n$; the two agree to $10^{-5}$ (test/test_sbr_mixture.jl).

## 8. Pipeline for Percus–Yevick hard-sphere mixtures (`example/MixturePY.jl`)

1. **Statics.** These use Baxter's exact solution of PY for additive hard-sphere mixtures (R. J. Baxter, *J. Chem. Phys.* **52**, 4559 (1970)), through `OrnsteinZernike.solve_3dPYMC_exact`. It gives $c_{\alpha\beta}(k)$ in closed form at any $k$:
   * $c'$ and $c''$ come from fourth-order differences of the closed form with step $h=10^{-2}$;
   * $c(0)$ comes from a quadratic in $q^2$ through $q=0.01, 0.02, 0.03$;
   * $\partial c/\partial n_\gamma$ comes from central differences with $\delta=10^{-5}$.

   Baxter's solution matches the one-component $c_{PY}$ to machine precision at any diameter. For the 10-species mixture it matches the iterative PY solver to within that solver's grid error. Non-additive diameters are not supported.
2. **Plateau.** A starting point deep in the glass, at $\varphi_g=0.57$–$0.60$, comes from the Picard solver of ModeCouplingTheory.jl (`MultiComponentModeCouplingKernel`, $\gamma_i=k_i^2 \mathrm{diag}(x)S_i^{-1}$). It is then polished by Newton on $F=S-(S^{-1}+\tfrac12Y_0[F])^{-1}$. Newton applies the exact Jacobian $\delta F\mapsto\delta F-\tilde A Y_0[\delta F] \tilde A$, with $\tilde A=(S^{-1}+\tfrac12Y_0[F])^{-1}$, matrix-free with GMRES. If $\tilde A$ were replaced by $S-F$, which is correct only at the fixed point, Newton would diverge for large steps in $\varphi$. If the residual stops decreasing (by less than 10 % per step after 3 steps), the state counts as liquid.
3. **Critical packing.** `critical_packing` does three things:
   * it walks down from $\varphi_g$ in steps of 0.01, continuing each glass plateau from the nearest glass state above;
   * it bisects to a relative width of $10^{-7}$;
   * it fits $1-E_0=\alpha\sqrt{\varphi-\varphi_c}+\beta(\varphi-\varphi_c)+\gamma(\varphi-\varphi_c)^{3/2}$ on seven glass states just above the bracket, and takes $\varphi_c$ from the fit.

   The fitted $\varphi_c$ falls inside the bisection bracket, and the $\varphi_c$ values agree with an independent Picard bisection to $2\times10^{-5}$. `fit=false` skips the fit, which is enough for phase diagrams.
4. **Constants at $\varphi_c$.** All constants drift like $\sqrt\varepsilon$ above the transition; for example, λ = 0.767 at ε = 10⁻⁶ against 0.769 at $\varphi_c$. They are therefore computed at $\varphi=\varphi_c(1+\varepsilon)$ for $\varepsilon=10^{-3},3\times10^{-4},\dots,10^{-6}$, and the critical values come from a least-squares fit in $1,\sqrt\varepsilon,\varepsilon,\varepsilon^{3/2}$.

**Resolution of small particles.** The grid is fixed in the unit of length. A species of diameter $d$ sees $\Delta k d$ and $k_{\max}d$, so small particles need $k_{\max}d_{\rm small}\gtrsim40$. Example: a binary with $\delta=0.5$ on $N=100$, $k_{\max}=40$ (big diameters) gives $\varphi_c=0.5214$ at $x_b=0$, whereas the scale-free one-component value is 0.5159. With $N=200$ and $k_{\max}=80$ both ends give 0.5159.

**Scripts.**

| Script | What it computes |
| --- | --- |
| `example/BerthierPoly.jl` | $P(D)=A/D^3$, $D_{\max}/D_{\min}=2.219$, mean diameter 1. The distribution is quantised into 10 equal-probability bins, each represented by its centre of mass ($D=0.740\dots1.477$, polydispersity $0.227$). |
| `example/BinaryPY.jl δ x_s` | Constants for one binary; lengths in big diameters, $\delta=d_s/d_b$. |
| `example/BinaryPhic.jl δ Nk` | $\varphi_c$ against the number fraction $x_b$ and against the small particles' share of the packing fraction, $\hat x_s=(1-x_b)\delta^3/(x_b+(1-x_b)\delta^3)$. |
| `example/BinaryConstants.jl δ Nk x_b…` | Constants at several compositions, one CSV row per point, written to `example/results/`. |

## 9. Validation (`test/test_sbr_mixture.jl`, SPEC §8)

| Test | Check |
| --- | --- |
| T1 | $\langle B,C_0[X]\rangle=\langle C_0^\dagger[B],X\rangle$ to machine precision. |
| T2 | $F$ from ModeCouplingTheory.jl is the fixed point of the long-time map to $10^{-10}$. |
| T3 | $E_0\approx1$, $E_0^\dagger=E_0$, and both normalisations hold. |
| T4 | $M=1$ PY: λ, Γ_dir, μ, Δσ² and Δσ²_conv equal the one-component code (`compute_gamma`; `compute_mu`, `compute_DeltaSigma2` with and without `dcdn`). μ, $F_c(0)$ and Δσ² equal `reference/mono_sumrule.py` at the same state to $10^{-4}$. $\Gamma_{\rm mix}=0$. |
| T5 | Labelled identical species, $M=2,3$: λ, Γ and Δσ² equal the $M=1$ values; $\Phi=0$. |
| T6 | The fourth-order and spline derivatives of $A$ agree. |
| T7 | ForwardDiff of the exact $C_q$ against $y_1$ and $\mathcal Y_2$; the python integrand oracles in `reference/`. |
| T8 | The split sums to Δσ². With identical species every $\mu_\gamma$ is the same and the composition part is 0. In a binary the composition part scales like $\delta^2$: its ratio for $\delta$ halved goes 5.24, 4.24, 4.04. |

Reference values for one-component PY on $N=100$, $\Delta k=0.4$, extrapolated to $\varepsilon\to0$:

| | λ | Γ | μ (sum rule / convolution) | $F_c(0)$ ($\tilde c$ / $c$) | Δσ² ($\tilde c$ / $c$ / convolution) | C |
| --- | --- | --- | --- | --- | --- | --- |
| $\varphi_c=0.515912$ | 0.735 | 0.0973 | −0.477 / −0.011 | 0.0051 / 0.0057 | 1.15×10⁻³ / 1.29×10⁻³ / 6×10⁻⁷ | 1.54 |

The handoff's T4 quotes Γ ≈ 0.071. That number is $\xi_0^2$, not Γ; the discrepancy is still open. The paper's Δσ² = 0.0045 follows from neither vertex.

## 10. Results

Berthier polydisperse mixture with additive PY hard spheres (non-additivity ignored), 10 bins, $N=100$, $k_{\max}=40$ mean diameters:

| $\varphi_c$ | λ | Γ (Γ_dir + Γ_mix) | Δσ² ($\tilde c$ / $c$ / convolution) | split: density / cross / composition | C |
| --- | --- | --- | --- | --- | --- |
| 0.519488 | 0.769 | 0.174 (0.178 − 0.004) | 1.82×10⁻³ / 1.93×10⁻³ / 1.37×10⁻³ | 0.072 / −0.130 / 0.059 | 1.44 |

Binary PY with $\delta=0.5$, $N=200$, $k_{\max}=80$ big diameters: $\varphi_c$ rises from 0.5159 at both one-component ends to about 0.533 at $\hat x_s\approx0.41$ ($x_b\approx0.15$). The SBR constants for this scan are written to `example/results/sbr_binary_delta0.5_Nk200.csv`.

None of the polydisperse numbers above has been checked for convergence in $N$ or $\Delta k$, nor in the number of bins.
