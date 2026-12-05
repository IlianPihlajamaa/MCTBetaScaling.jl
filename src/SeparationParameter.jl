using LinearAlgebra
using ModeCouplingTheory
import ModeCouplingTheory: dDimModeCouplingKernel

"""
    compute_C(kernel::dDimModeCouplingKernel, f, dcdn) -> (C, C0)
    compute_C(kernel::dDimModeCouplingKernel, f, dcdn, hL) -> (C, C0)

Compute the constant of the separation parameter `σ = C ε`, `ε = (n - n_c)/n_c`, of a monodisperse system,

    C = ∫dk/s_d (h₀ᴸ(k)/k^{d-1}) C⁽⁰⁾(k) .

`f` is the *normalized* critical nonergodicity parameter `f_c(k) = F_c(k)/S(k)` and `dcdn` the density derivative of the direct correlation function `dc(k)/dn` at `n = n_c`, both on `kernel.k_array`. `dS/dn` is not an input: it follows from Ornstein–Zernike, `(n/S) dS/dn = n S (c + n dc/dn)`.

# Method

As `σ` of [`compute_sigma_mixture`](@ref) (SPEC §7, here analytic in `n` instead of a finite step):
`C⁽⁰⁾` is the density derivative of the long-time map `Φ(F) = S - (S⁻¹ + 𝓕[F,F]/S)⁻¹ = S 𝓕/(1 + 𝓕)`
at fixed *unnormalized* `F_c`, divided by `S` to pair with `hL`:

    C⁽⁰⁾(k) = (n_c/S(k)) ∂Φ_k/∂n |_{F_c}
            = (n_c/S(k)) dS(k)/dn · f_c(k)(2 - f_c(k))
              + (1-f_c(k))² [ m_c(k) + n_c S(k) ∫dp/(2π)ᵈ ṽᶜ_k(p,k-p) δṽ_k(p,k-p) F_c(p) F_c(|k-p|) ] ,

    δṽ_k(p,p') = k⁻¹ k̂·( p n_c dc(p)/dn + p′ n_c dc(p′)/dn ) .

The derivative at fixed normalized `f_c` differs from it by `(1 - C⁽¹⁾) f_c (n/S) dS/dn`, whose
projection is `(1 - E0)⟨hL, f_c (n/S) dS/dn⟩`: the two give the same `C` at the critical point.

# Returns

`C` and the integrand `C0 = C⁽⁰⁾(k)` on the grid. The four-argument form uses
`hL = h₀ᴸ(k)/k^{d-1}` as given (e.g. from `compute_lambda`), without
renormalizing it.
"""
function compute_C(kernel::dDimModeCouplingKernel, f::AbstractVector, dcdn::AbstractVector)
    _, _, hL, _ = compute_lambda(kernel, f)
    return compute_C(kernel, f, dcdn, hL)
end

function compute_C(kernel::dDimModeCouplingKernel, f::AbstractVector, dcdn::AbstractVector, hL::AbstractVector)
    Nk = kernel.Nk
    @assert length(f) == Nk && length(dcdn) == Nk && length(hL) == Nk "f, dcdn and hL must live on the kernel grid (kernel.Nk = $Nk)."

    d       = kernel.d
    n       = kernel.ρ
    k_array = kernel.k_array
    Sk      = kernel.Sk
    C       = kernel.C
    Δk      = k_array[2] - k_array[1]
    D₀      = kernel.kBT / kernel.m

    fc = collect(float.(f))
    om = @. 1 - fc
    @assert all(x -> x > 0, om) "f_c(k) must be < 1 on the whole grid."

    Cn   = @. n * dcdn                      # n_c dc/dn
    dlnS = @. n * Sk * (C + Cn)             # (n_c/S) dS/dn, Ornstein–Zernike

    C0 = zeros(Float64, Nk)
    @inbounds for iq in 1:Nk
        q  = k_array[iq]
        γq = D₀ * q^2 / Sk[iq]
        sm = 0.0                            # Σ J v²        S f S f
        sx = 0.0                            # Σ J v vₙ      S f S f
        for ik in 1:Nk
            k = k_array[ik]
            for ip in abs(iq - ik) + 1 : min(Nk, ik + iq - 1)
                p  = k_array[ip]
                a  = q^2 + k^2 - p^2
                b  = q^2 - k^2 + p^2
                v  = a * C[ik]  + b * C[ip]
                vn = a * Cn[ik] + b * Cn[ip]
                w  = kernel.J[iq, ik, ip] * Sk[ik] * fc[ik] * Sk[ip] * fc[ip]
                sm += w * v^2
                sx += w * v * vn
            end
        end
        m_c = kernel.prefactor * sm / γq
        C0[iq] = dlnS[iq] * fc[iq] * (1 + om[iq]) + om[iq]^2 * (m_c + 2 * kernel.prefactor * sx / γq)
    end

    # ∫dk/s_d (h₀ᴸ/k^{d-1}) g(k) → Σ_k Δk k^{d-1} hL_k g_k, as in compute_lambda.
    w = @. Δk * k_array^(d - 1)
    return (sum(@. w * hL * C0), C0)
end

"""
    compute_sigma_mixture(st, Ĥ, n_new, S_new) -> σ

Separation parameter of SPEC §7 (optional part): one plateau-map step at density `n_new`
with statics `S_new` on the grid of `st`, `F^c` held fixed, projected on `Ĥ` (from
[`compute_sbr_constants`](@ref)). Hard spheres: `n_new = n_c(1 + ε)` gives `σ ≈ Cε`.
"""
function compute_sigma_mixture(st::MixtureState, Ĥ, n_new, S_new)
    stn = MixtureState(st.k, st.x, n_new, S_new, st.F; dc=(st.c1, st.c1))   # dc unused here
    return _ip(st, Ĥ, sbr_plateau_map(stn) .- st.F)
end
