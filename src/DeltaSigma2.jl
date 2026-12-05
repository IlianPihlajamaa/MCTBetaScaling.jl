using LinearAlgebra
using ModeCouplingTheory
import ModeCouplingTheory: dDimModeCouplingKernel, surface_d_dim_unit_sphere

"""
    compute_mu(kernel::dDimModeCouplingKernel, f; dcdn=0) -> μ
    compute_mu(kernel::dDimModeCouplingKernel, f, hL; dcdn=0) -> μ

Compute the constant

    μ = ∫dk/s_d (h₀ᴸ(k)/k^{d-1}) S(k) c(k) f_c(k) (1 - f_c(k))

of a monodisperse system, with `c(k)` the direct correlation function stored in
the kernel (`n c = 1 - 1/S`).

`f` is the *normalized* critical nonergodicity parameter `f_c(k) = F_c(k)/S(k)` on
`kernel.k_array`. The two-argument form obtains `hL = h₀ᴸ(k)/k^{d-1}` from
[`compute_lambda`](@ref); the three-argument form uses `hL` as given, without
renormalizing it. The integral is taken with the same radial measure
`∫dk/s_d → Σ_k Δk k^{d-1}` that `compute_lambda` pairs `hL` with.

`dcdn = ∂c/∂n` on the grid replaces `c` by the sum-rule vertex `c + n ∂c/∂n`, as `μ` of
[`compute_sbr_constants`](@ref) (SPEC §7); the default `0` gives the paper's Eq. (77)/(84).
"""
function compute_mu(kernel::dDimModeCouplingKernel, f::AbstractVector; dcdn=0)
    _, _, hL, _ = compute_lambda(kernel, f)
    return compute_mu(kernel, f, hL; dcdn)
end

function compute_mu(kernel::dDimModeCouplingKernel, f::AbstractVector, hL::AbstractVector; dcdn=0)
    Nk = kernel.Nk
    @assert length(f) == Nk && length(hL) == Nk "f and hL must live on the kernel grid (kernel.Nk = $Nk)."

    k_array = kernel.k_array
    Δk      = k_array[2] - k_array[1]
    w       = @. Δk * k_array^(kernel.d - 1)

    return sum(@. w * hL * kernel.Sk * (kernel.C + kernel.ρ * dcdn) * f * (1 - f))
end


"""
    S0_PY(η) -> S(0)

Exact `k → 0` limit of the Percus–Yevick hard-sphere structure factor at packing
fraction `η` (compressibility route),

    S(0) = (1 - η)⁴ / (1 + 2η)² .
"""
S0_PY(η::Real) = (1 - η)^4 / (1 + 2η)^2

"""
    extrapolate_S0(kernel; npoints=3) -> S(0)

Extrapolate the structure factor to `k = 0` from the kernel grid, which starts at
`k₁ = Δk/2`. The direct correlation function `c(k)` stored in the kernel is even
and smooth in `k`, so a polynomial in `k²` is interpolated through its first
`npoints` grid values, `c(0)` is read off as the constant term, and
`S(0) = 1/(1 - n c(0))` (Ornstein–Zernike). No closure is assumed. For PY hard
spheres compare with [`S0_PY`](@ref).
"""
function extrapolate_S0(kernel::Union{dDimModeCouplingKernel,BipolarMCTKernel}; npoints::Integer=3)
    @assert 1 ≤ npoints ≤ kernel.Nk "npoints must lie in 1:kernel.Nk."
    return 1 / (1 - kernel.ρ * _at_k0(kernel.k_array, kernel.C, npoints))
end

"""
    extrapolate_S0(st::MixtureState; npoints=3) -> S(0)

`M`-species version: `c(0)` entrywise as above, `S(0) = (diag(1/x) - n c(0))⁻¹`.
"""
function extrapolate_S0(st::MixtureState; npoints::Integer=3)
    M  = length(st.x)
    c0 = [_at_k0(st.k, [c[a, b] for c in st.c], npoints) for a in 1:M, b in 1:M]
    return inv(Diagonal(1 ./ st.x) - st.n * c0)
end

# Constant term of the polynomial in k² through the first `npoints` grid values of y.
_at_k0(k, y, npoints) = ([k[i]^(2j) for i in 1:npoints, j in 0:npoints-1] \ y[1:npoints])[1]

"""
    compute_Fc0(kernel, f; dc=dcf_derivatives(kernel.k_array, kernel.C)[1], S0=extrapolate_S0(kernel), dcdn=0) -> F_c(0)

Long-wavelength limit `F_c(0) = f_c(0) S(0)` of the critical plateau, from the exact
`k → 0` limit of the MCT functional, `f_c(0)/(1 - f_c(0)) = m(0)`, with

    m(0) = (n_c S(0)/2) ∫dᵈp/(2π)ᵈ ⟨[c(p) + p s² c′(p)]²⟩_s F_c(p)²
         = (n_c S(0)/2) Ω_d/(2π)ᵈ ∫dp p^{d-1} [c² + (2/d) p c c′ + 3/(d(d+2)) p² c′²] F_c(p)² ,

`s = k̂·p̂`. The vertex `k̂·(p c(p) + (k-p) c(|k-p|))` is `O(k)` by cancellation, which
the bipolar grid does not resolve in its first few cells: the plateau `f` on the grid
falls off spuriously at the smallest `k`, so it cannot be extrapolated to `k = 0`. The
limit formula needs `F_c(p)` only where the grid is accurate.

`kernel` is a `dDimModeCouplingKernel` or a [`BipolarMCTKernel`](@ref); only its grid,
`S(k)`, `c(k)`, density and dimension are used. `f` is the *normalized* critical plateau
`F_c(k)/S(k)` on `kernel.k_array`; `dc` is
`c′(k)` on the same grid (by default from a quintic spline through `kernel.C`, see
[`dcf_derivatives`](@ref)); `S0 = S(k→0)` (by default from [`extrapolate_S0`](@ref)).
For PY hard spheres pass the exact ones, `dc = dcf_PY(k, η)[2]` and `S0 = S0_PY(η)`.
`dcdn = ∂c/∂n` replaces `c` by `c + n ∂c/∂n` in `c²` and `c c′` (not in `c′²`), as `m_x(c̃)`
of [`compute_sbr_constants`](@ref) (SPEC §7).
"""
function compute_Fc0(kernel::Union{dDimModeCouplingKernel,BipolarMCTKernel}, f::AbstractVector;
                     dc::AbstractVector=dcf_derivatives(kernel.k_array, kernel.C)[1],
                     S0::Real=extrapolate_S0(kernel), dcdn=0)
    Nk, d, k = kernel.Nk, kernel.d, kernel.k_array
    @assert length(f) == Nk && length(dc) == Nk "f and dc must live on the kernel grid (kernel.Nk = $Nk)."
    Δk = k[2] - k[1]
    c  = kernel.C .+ kernel.ρ .* dcdn
    F  = f .* kernel.Sk
    I  = sum(@. Δk * k^(d - 1) * (c^2 + 2k * c * dc / d + 3k^2 * dc^2 / (d * (d + 2))) * F^2)
    m0 = kernel.ρ * S0 / 2 * surface_d_dim_unit_sphere(d) / (2π)^d * I
    return S0 * m0 / (1 + m0)
end

"""
    compute_DeltaSigma2(kernel::dDimModeCouplingKernel, f; dcdn=0, Fc0=compute_Fc0(kernel, f; dcdn)) -> Δσ²
    compute_DeltaSigma2(kernel::dDimModeCouplingKernel, f, hL; dcdn=0, Fc0=compute_Fc0(kernel, f; dcdn)) -> Δσ²

Compute the variance of the quenched fluctuations of the separation parameter,

    Δσ² = μ² n_c F_c(0) ,

with `μ` from [`compute_mu`](@ref) (same arguments, same `hL` convention), `n_c` the
density stored in the kernel and `F_c(0) = f_c(0) S(0)` the long-wavelength limit of the
critical plateau, which sets the variance `n_c F_c(q)` of the noise as `q → 0`. By default
`F_c(0)` comes from [`compute_Fc0`](@ref) with a spline `c′` and an extrapolated `S(0)`;
for PY hard spheres pass `Fc0 = compute_Fc0(kernel, f; dc = dcf_PY(k, η)[2], S0 = S0_PY(η), dcdn)`.
`dcdn = ∂c/∂n` gives the sum-rule vertex in `μ` and `F_c(0)`: `Δσ2` of
[`compute_sbr_constants`](@ref) at `M = 1` (its `Δσ2_std` when `Fc0` is computed without `dcdn`).
"""
compute_DeltaSigma2(kernel::dDimModeCouplingKernel, f::AbstractVector;
                    dcdn=0, Fc0::Real=compute_Fc0(kernel, f; dcdn)) =
    compute_mu(kernel, f; dcdn)^2 * kernel.ρ * Fc0

compute_DeltaSigma2(kernel::dDimModeCouplingKernel, f::AbstractVector, hL::AbstractVector;
                    dcdn=0, Fc0::Real=compute_Fc0(kernel, f; dcdn)) =
    compute_mu(kernel, f, hL; dcdn)^2 * kernel.ρ * Fc0

# ---------------------------------------------------------------------------
# M-component μ, F^c(0) and Δσ² (SPEC §7).
# ---------------------------------------------------------------------------
"""
    compute_mu(st::MixtureState, Ĥ=critical_eigenvectors(st).Ĥ; dcdn=nothing) -> μ

`μ_γ` of SPEC §7, one per species, projected on the normalised left critical eigenvector
`Ĥ`. `dcdn[γ][i] = (∂c/∂n_γ)(k_i)` (partial densities, others fixed) adds the sum-rule
term `n x_α ∂c/∂n_γ` to the vertex; `nothing` gives the paper's convolution form, Eq. (84).
At `M = 1` this is the one-component `compute_mu` with the same `dcdn`.
"""
function compute_mu(st::MixtureState, Ĥ=critical_eigenvectors(st).Ĥ; dcdn=nothing)
    (; k, Δk, x, n, A, c, F) = st
    μ = [Δk / x[γ] * sum((c[i] * F[i] * Ĥ[i] * A[i])[γ, γ] for i in eachindex(k)) for γ in eachindex(x)]
    dcdn === nothing && return μ
    return μ .+ [n * Δk * sum(tr(Ĥ[i] * A[i] * dcdn[γ][i] * F[i]) for i in eachindex(k)) for γ in eachindex(x)]
end

"""
    compute_Fc0(st::MixtureState; S0=extrapolate_S0(st), dcdn=nothing) -> F^c(0)

`M×M` long-wavelength limit of the critical plateau, SPEC §7,
`F^c(0) = S(0) - x xᵀ/(xᵀS(0)⁻¹x + m_x)`: the composition modes stay frozen, the density
channel relaxes through the `q → 0` memory `m_x`. With `dcdn` (as in [`compute_mu`](@ref))
`m_x` uses `c̃ = c + n Σ_γ x_γ ∂c/∂n_γ`. At `M = 1` this is the one-component `compute_Fc0`.
"""
function compute_Fc0(st::MixtureState; S0=extrapolate_S0(st), dcdn=nothing)
    (; k, Δk, x, n, c, c1, F) = st
    ct = dcdn === nothing ? c : [c[i] .+ n .* sum(x[γ] .* dcdn[γ][i] for γ in eachindex(x)) for i in eachindex(k)]
    mx = n * Δk / (4π^2) * sum(k[i]^2 * (tr(ct[i] * F[i] * ct[i] * F[i]) +
                                         2k[i] / 3 * tr(c1[i] * F[i] * ct[i] * F[i]) +
                                         k[i]^2 / 5 * tr(c1[i] * F[i] * c1[i] * F[i])) for i in eachindex(k))
    return S0 - x * x' / (dot(x, S0 \ x) + mx)
end

"""
    compute_DeltaSigma2(st::MixtureState, Ĥ=critical_eigenvectors(st).Ĥ; S0=extrapolate_S0(st),
                        dcdn=nothing, Fc0=compute_Fc0(st; S0, dcdn)) -> Δσ²

`Δσ² = n μᵀ F^c(0) μ` of SPEC §7, with [`compute_mu`](@ref) and [`compute_Fc0`](@ref).
Pass `dcdn` for the sum-rule vertex (SPEC §7 says to); without it this is the paper's
convolution form. At `M = 1` this is the one-component `compute_DeltaSigma2`.
"""
function compute_DeltaSigma2(st::MixtureState, Ĥ=critical_eigenvectors(st).Ĥ; S0=extrapolate_S0(st),
                             dcdn=nothing, Fc0=compute_Fc0(st; S0, dcdn))
    μ = compute_mu(st, Ĥ; dcdn)
    return st.n * dot(μ, Fc0 * μ)
end

# Exact split of n μᵀF^c(0)μ into total density, cross and composition parts (SPEC §7),
# μ̄ = xᵀμ, δμ = μ - μ̄: xᵀδμ = 0, so F^c(0) acts as S(0) on δμ.
function _DeltaSigma2_split(st::MixtureState, μ, Fc0)
    n, o = st.n, ones(length(st.x))
    μ̄  = dot(st.x, μ)
    δμ = μ .- μ̄
    return (; density=n * μ̄^2 * dot(o, Fc0 * o), cross=2n * μ̄ * dot(o, Fc0 * δμ), composition=n * dot(δμ, Fc0 * δμ))
end
