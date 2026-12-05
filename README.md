# MCTBetaScaling.jl
[![Build status (Github Actions)](https://github.com/IlianPihlajamaa/MCTBetaScaling.jl/workflows/CI/badge.svg)](https://github.com/IlianPihlajamaa/MCTBetaScaling.jl/actions)
[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://IlianPihlajamaa.github.io/MCTBetaScaling.jl/stable)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://IlianPihlajamaa.github.io/MCTBetaScaling.jl/dev)

Asymptotic analysis of mode-coupling theory (MCT) near the glass transition, built on
[ModeCouplingTheory.jl](https://github.com/IlianPihlajamaa/ModeCouplingTheory.jl):

- solvers for the β-scaling equation and for its stochastic extension, stochastic β-relaxation (SBR);
- the parameters of these equations computed from the static structure factor `S(k)`: the exponent parameter `λ`, the separation parameter `σ = Cε`, the variance `Δσ²` of its quenched fluctuations, and the gradient coefficient `Γ`.

## Beta-scaling equation

The beta-scaling model is implemented to make it easier to find critical exponents of MCT. The equation is

$$\sigma - \delta t + \lambda (g(t))^2 = \partial_t∫g(t-\tau)g(\tau)d\tau.$$

Here, $\sigma$ is the distance from the critical point, $\lambda$ is the relevant eigenvalue of the stability matrix. $g(t)$ describes the deviation of the order parameter from the plateau. $\delta$ is an optional hopping parameter, defaulting to 0 if not specified. Each of the parameters have to be floating point numbers.  

### Installation

The package is not registered. This means you need to add it from this github repository directly.

```julia
import Pkg
Pkg.activate(".") # activate current folder as virtual environment
Pkg.add("ModeCouplingTheory") # dependency
Pkg.add("Plots") # plotting
Pkg.add(url="https://github.com/IlianPihlajamaa/MCTBetaScaling.jl")
```


### Example
In order to solve the beta-scaling equation, we have to specify the parameters defining the equation and a time-scale `t0` that shifts the results.
```julia
using ModeCouplingTheory, MCTBetaScaling, Plots
λ = 0.7; ϵ = -0.1; t0 = 0.001
equation = BetaScalingEquation(λ, ϵ, t0)
sol = solve(equation, TimeDoublingSolver(t_max=10^4.))
plot(log10.(sol.t), log10.(abs.(sol.F)), ylabel="log_{10}(|g(t)|)", xlabel="log_{10}(t)", label="g(t)")
```

![image](docs/src/images/beta.png)

In the figure, the slopes of the straight lines are given by the parameters $-a$ and $b$, which describe the relaxation towards and away from the plateau value of the correlator. These exponents are automatically computed, and are stored in `equation.coeff.a` and `equation.coeff.b`.

## Stochastic beta-relaxation (SBR)

SBR turns $\sigma$ into quenched disorder and adds a gradient term:

$$\sigma(x) - \delta t + \lambda (g(x,t))^2 + \alpha \nabla^2 g(x,t) = \partial_t∫g(x,t-\tau)g(x,\tau)d\tau,$$

with $\sigma(x) = C\varepsilon + s(x)$, $\varepsilon = (n - n_c)/n_c$, and $s(x)$ a Gaussian field with $\langle s(x)\rangle = 0$ and $\langle s(x)s(x')\rangle = \Delta\sigma^2\,\delta(x-x')$. The gradient coefficient $\alpha$ is $\Gamma$ below. Here $s = \mu u$, where the random field $u$ has variance $n_c F_c(q)$, and only its $q \to 0$ limit $n_c F_c(0)$ enters.

`StochasticBetaScalingEquation` solves it on a periodic hypercubic lattice in any dimension (equal size and number of sites along every axis). `σ` holds one value per site. For lattice spacing $\Delta x$ in $d$ dimensions, white noise of strength $\Delta\sigma^2$ gives a per-site variance of $\Delta\sigma^2/\Delta x^d$:

```julia
using ModeCouplingTheory, MCTBetaScaling
λ, α, t₀ = 0.75, 0.1, 0.001
Ls = (100.0, 100.0)                                   # physical size along each axis
ns = (100, 100)                                       # lattice sites along each axis
σ  = sqrt(3 * 0.01) .* (2 .* rand(prod(ns)) .- 1)     # uniform, variance 0.01
equation = StochasticBetaScalingEquation(λ, α, σ, t₀, Ls, ns)
sol = solve(equation, TimeDoublingSolver(t_max=10^10., Δt=1e-12, N=64, tolerance=1e-10))
g = get_F(sol, :, 1)                                  # g(t) at site 1
```

## SBR constants from MCT

All the constants of the SBR equation come from the static structure factor, through the critical plateau $f_c(k) = F_c(k)/S(k)$ and the critical right and left eigenvectors $h_0^R$, $h_0^L$ of the MCT stability matrix. These carry the Götze normalisations $\int h_0^L h_0^R = 1$ and $\int h_0^L (h_0^R)^2/(1-f_c) = 1$. Those normalisations fix the coefficients of $g^2$ and of $\partial_t\int gg$ to $\lambda$ and $1$, and the normalisation of $g$ along with them. Values are for Percus–Yevick hard spheres in $d = 3$, extrapolated to the critical point $\varepsilon \to 0$ on a midpoint grid with $N_k = 200$, $\Delta k = 0.2$ and $k_{\max} = 40$. Lengths are in units of the particle diameter.

| SBR constant | Definition | PY hard spheres | Function |
|---|---|---|---|
| $\lambda$ | exponent parameter | 0.7348 | `compute_lambda` |
| $C$ | $\sigma = C\varepsilon$, $C = \int h_0^L C^{(0)}$ | 1.546 | `compute_C` |
| $\Delta\sigma^2$ | $\mu^2 n_c F_c(0)$, $\mu = \int h_0^L\, S c f_c (1-f_c)$, $F_c(0) = f_c(0)S(0)$ | 6.79 × 10⁻⁷ ($\mu = -0.01095$, $f_c(0) = 0.4324$) | `compute_mu`, `compute_Fc0`, `compute_DeltaSigma2` |
| $\Gamma$ (= $\alpha$) | $q^2$ coefficient of the top eigenvalue of the stability operator at wavevector $q$, $E_0(q) = E_0 - \Gamma q^2 + O(q^4)$ | 0.09726 | `compute_gamma`; `glass_sweep` and `sweep_summary` for $\varepsilon \to 0$ |

The table's $\Delta\sigma^2$ uses the paper's noise vertex (Eqs. 84 and 86), the convolution vertex at a zero-momentum leg. There an exact sum rule fixes the triplet correlation, $c_3(k,-k;0) = \partial c/\partial n$, so the vertex is $c + n\,\partial c/\partial n$ (sbr_constants_handoff/docs/SPEC.md §7). With it, $\mu \approx -0.48$ and $\Delta\sigma^2 \approx 1.2\times10^{-3}$ ($1.3\times10^{-3}$ if $c$ is not replaced by $c + n\,\partial c/\partial n$ in the $q \to 0$ memory); `compute_mu`, `compute_Fc0` and `compute_DeltaSigma2` with `dcdn` $= \partial c/\partial n$ compute this, as does `compute_sbr_constants` with `dcdn`. The paper's printed 0.0045 follows from neither vertex.

The critical packing fraction on this grid is $\varphi_c = 0.515875$ (`find_critical_packing`). `sweep_summary` also returns $2g(1-\lambda) = 1.2805$, where $1 - E_0 = 2g(1-\lambda)\sqrt\varepsilon$ on the glass side. Since $g^2 = C/(1-\lambda)$, this slope is $2\sqrt{C(1-\lambda)}$. The tabulated $C$ and $\lambda$ give 1.2805 for it, which ties together `compute_C`, `compute_lambda` and the eigenvector normalisations that `compute_mu` also uses. It returns $\xi_0^2 = \Gamma/(2g(1-\lambda)) = 0.0759$ as well, the prefactor of the dynamic correlation length $\xi = \xi_0\,\varepsilon^{-1/4}$.

The functions take a `dDimModeCouplingKernel` from ModeCouplingTheory.jl and the normalized plateau `f(k)`. `compute_sbr_constants(kernel, f; dcdn)` returns all four constants at once (with the sum-rule $\Delta\sigma^2$, its variants, $\mu$, $F_c(0)$ and the eigenvectors); it has the same name and fields as the mixture method below. `compute_lambda` and `compute_gamma` also accept a `BipolarMCTKernel`. See the docstrings for the exact arguments. All the constants move like $\sqrt\varepsilon$ near the transition, so the table extrapolates them from the critical point of the discretised equations. The following script reproduces the table in about a minute:

```julia
using ModeCouplingTheory, MCTBetaScaling
Nk, kmax = 200, 40.0
k = (kmax / Nk) .* ((1:Nk) .- 0.5)                     # midpoint grid, as ModeCouplingTheory.jl requires

# Percus–Yevick hard spheres at packing fraction φ; the grid weights are shared by every φ
template = BipolarMCTKernel(1.0, 1.0, 1.0, k, ones(Nk), 3)
function system(φ)
    c, c1, c2 = dcf_PY(k, φ)                           # c(k), c′(k), c″(k)
    return BipolarMCTKernel(template, 6φ / π, @. 1 / (1 - 6φ / π * c)), (c1, c2)
end

φc = find_critical_packing(system, 0.52).φc
εs = [1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6]

# λ, Γ, 2g(1-λ) and ξ₀² along φ = φc(1+ε), extrapolated to ε → 0
sm = sweep_summary(glass_sweep(system, φc, εs))

# C, μ and F_c(0) on the same states, extrapolated the same way (powers of √ε)
Cs, μs, F0s = Float64[], Float64[], Float64[]
for ε in εs
    φ  = φc * (1 + ε)
    K, _ = system(φ)
    f  = steady_state(K) ./ K.Sk
    kd = ModeCouplingTheory.dDimModeCouplingKernel(K.ρ, 1.0, 1.0, collect(k), K.Sk, 3)
    dcdn = (c_PY.(k, φ + 1e-6) .- c_PY.(k, φ - 1e-6)) ./ 2e-6 .* (π / 6)   # dc/dn
    push!(Cs, compute_C(kd, f, dcdn)[1])
    push!(μs, compute_mu(kd, f))
    push!(F0s, compute_Fc0(kd, f; dc = dcf_PY(k, φ)[2], S0 = S0_PY(φ)))   # F_c(0)
end
crit(y) = ([ones(length(εs)) sqrt.(εs) εs εs .^ 1.5] \ y)[1]
C, μ, Fc0 = crit(Cs), crit(μs), crit(F0s)
Δσ² = μ^2 * (6φc / π) * Fc0                            # compute_DeltaSigma2 at the critical point

(; φc, λ = sm.λc, C, Δσ², Γ = sm.Γc)
```

The mode-coupling expressions are typically found scattered across the MCT literature, and are all contained (with microscopic expressions) in Laudicina et al. PRE 114 (3), 035411, (2026).

### Mixtures and polydisperse systems

`compute_sbr_constants(MixtureState(k, x, n, S, F))` gives $\lambda$, $\Gamma = \Gamma_\mathrm{dir} + \Gamma_\mathrm{mix}$ and $\Delta\sigma^2$ for $M$ species (a polydisperse system discretised into $M$ size classes), following `sbr_constants_handoff/docs/SPEC.md`. `compute_sigma_mixture` gives $\sigma$. Pass `dcdn` (the closure's $\partial c/\partial n_\gamma$ for each species) to get the sum-rule $\Delta\sigma^2$ and its split into density, cross and composition parts; without it the paper's convolution form is used, with a warning. `S` and `F` are vectors of $M\times M$ matrices on the midpoint grid, Kob–Nauroth normalised ($S \to \mathrm{diag}(x)$), with `F` the plateau of `solve_steady_state` with a `MultiComponentModeCouplingKernel` on the same grid. $\Gamma_\mathrm{mix}$, the second-order coupling through the $O(q)$ part of the stability operator, vanishes for $M = 1$. For $M = 1$ the results equal `compute_lambda`, `compute_gamma`, `compute_DeltaSigma2` (which takes the same `dcdn` for the sum-rule vertex, and gives the convolution vertex without it) and `sbr_constants_handoff/reference/mono_sumrule.py` (sum-rule vertex), and for artificially labelled identical species they equal the one-component values (test/test_sbr_mixture.jl).

Also provided:

- `BipolarMCTKernel`: the MCT memory kernel in `d` dimensions on the bipolar grid of `dDimModeCouplingKernel` (`weights=:midpoint`, the same discretisation), or with the angular measure integrated exactly over each cell (`weights=:anglecell`, better in `d = 2`). It stores its weights on the triangle only, and recomputes them on the fly for large grids, instead of two dense `Nk³` arrays.
- `steady_state` (Picard iteration, then Newton, for the plateau close to the transition), `stability_matrix`, `perron_pair`, `find_critical_packing`.
- Direct correlation functions: `c_PY`, `S_PY` and `dcf_PY` (Percus–Yevick hard spheres, with exact derivatives), `dcf_derivatives` (spline derivatives of a tabulated `c(k)`), and `solve_PY` / `dcf_PY_numeric` (numerical Percus–Yevick for hard hyperspheres in `d` dimensions).

The [example](example/) folder has scripts for each quantity: `lambda.jl`, `DeltaSigma2.jl`, `gamma.jl`, and `main.jl` for SBR.

## References
- W. Götze, J. Phys.: Condens. Matter 2, 8485 (1990) — β-scaling equation.
- T. Franosch, M. Fuchs, W. Götze, M. R. Mayr and A. P. Singh, Phys. Rev. E 55, 7153 (1997) — asymptotic parameters for hard spheres.
- T. Rizzo, EPL 106, 56003 (2014) — stochastic β-relaxation.
- G. Biroli, J.-P. Bouchaud, K. Miyazaki and D. R. Reichman, Phys. Rev. Lett. 97, 195701 (2006) — inhomogeneous MCT and the dynamic correlation length.
- M. S. Wertheim, Phys. Rev. Lett. 10, 321 (1963) — Percus–Yevick hard spheres.
- C.C.L. Laudicina, L.M.C. Janssen, G. Szamel Phys. Rev. Lett. 137 (11), 118201 & Phys. Rev. E 114 (3), 035411 — computation of all coupling constants for SBR from S(k). 
