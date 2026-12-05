using LinearAlgebra
using ModeCouplingTheory
import ModeCouplingTheory: dDimModeCouplingKernel

"""
    compute_lambda(kernel::dDimModeCouplingKernel, f) -> (λ, hR, hL, C1)

Compute the mode-coupling exponent parameter `λ` of the mean-field (one-loop) MCT scenario, following the conventions of the asymptotic analysis around the ergodic–nonergodic transition.

`f` is the *normalized* critical nonergodicity parameter
`f_c(k) = F_c(k) / S(k) ∈ [0, 1]`, given on the kernel grid `kernel.k_array`.

# Method

With `γ_q = (kBT/m) q² / S(q)` the bare relaxation rate, the normalized memory functional at the plateau reads `F_c(q)/(1-F_c(q)) ≡ 𝓕_q[f] = Σ_{k,p} A[q,k,p] f_k f_p`, where `A[q,k,p]` is the symmetric mode-coupling vertex assembled from the kernel (prefactor, angular weight `J`, vertex `V`, and structure factors).

The stability operator (Jacobian of the memory kernel) is

    C⁽¹⁾[q,k] = (1-f_c(q))² ∂𝓕_q/∂f_k = 2 (1-f_c(q))² Σ_p A[q,k,p] f_p          (Eq. MCT_stab_matrix_3D)

Its largest eigenvalue equals `1` at the critical point. Let `h₀ᴿ` be the corresponding right eigenvector and `h₀ᴸ(k)/k^{d-1}` the corresponding left eigenvector,

    Σ_p C⁽¹⁾[k,p] h₀ᴿ(p)                 = E₀ h₀ᴿ(k)
    Σ_p (h₀ᴸ(p)/p^{d-1}) C⁽¹⁾[p,k]       = (h₀ᴸ(k)/k^{d-1}) E₀ ,

fixed by the two Götze normalizations (with `∫dk/s_d → Σ_k Δk k^{d-1}`)

    ∫dk/s_d (h₀ᴸ(k)/k^{d-1}) h₀ᴿ(k)              = 1                          
    ∫dk/s_d (h₀ᴸ(k)/k^{d-1}) h₀ᴿ(k)²/(1-f_c(k))  = 1 .                        

The exponent parameter is then

    λ = ∫dk/s_d ∫dp/(2π)ᵈ (h₀ᴸ(k)/k^{d-1}) C⁽²⁾(k,p) h₀ᴿ(|k-p|) h₀ᴿ(p)

with the second-variation of memory kernel
    C⁽²⁾[q,k,p] = ½ n S(q) (1-f_c(q))² ṽ_q(k,p)² S(k) S(p) = (1-f_c(q))² A[q,k,p] .

# Returns

`λ`, the normalized right eigenvector `hR = h₀ᴿ`, the normalized left eigenvector `hL = h₀ᴸ(k)/k^{d-1}`, and the stability matrix `C1 = C⁽¹⁾`.
"""
compute_lambda(kernel::dDimModeCouplingKernel, f::AbstractVector) =
    compute_lambda(BipolarMCTKernel(kernel), f)

"""
    compute_lambda(kernel::BipolarMCTKernel, f) -> (λ, hR, hL, C1)

[`compute_lambda`](@ref) for a [`BipolarMCTKernel`](@ref): same conventions and returns (normalised `f`, Götze normalisations, `hL = h₀ᴸ(k)/k^{d-1}`, `C1 = C⁽¹⁾` in the `f`-representation), built on the kernel's own weights.

Both normalisations divide out of the ratio

    λ = Σ_i ĥ_i (1-f_i)² m_i[S∘h] / Σ_i ĥ_i h_i²/(1-f_i),   h = ρR/S,  ĥ = S∘ℓ ,

with `ρR`, `ℓ` the Perron vectors of [`stability_matrix`](@ref) and `m` the [`memory_functional`](@ref).
"""
function compute_lambda(K::BipolarMCTKernel, f::AbstractVector)
    Nk = K.Nk
    @assert length(f) == Nk "length(f) must match the kernel grid (kernel.Nk = $Nk)."
    d, k, S, Δk = K.d, K.k_array, K.Sk, K.Δk
    fc = collect(float.(f))
    om = @. 1 - fc
    @assert all(x -> x > 0, om) "f_c(k) must be < 1 on the whole grid."

    C0 = stability_matrix(K, S .* fc)
    _, ρR, ℓ = perron_pair(C0)
    C1 = Diagonal(1 ./ S) * C0 * Diagonal(S)

    hR = ρR ./ S                             # right eigenvector of C1
    hL = @. S * ℓ / k^(d - 1)                # (left eigenvector of C1)/k^{d-1}
    w  = @. Δk * k^(d - 1)
    Σ1 = sum(@. w * hL * hR)
    Σ2 = sum(@. w * hL * hR^2 / om)
    hR .*= Σ1 / Σ2
    hL .*= Σ2 / Σ1^2

    mh = memory_functional(K, S .* hR)      # Σ_{k,p} A[q,k,p] hR_k hR_p
    λ  = sum(@. w * hL * om^2 * mh)
    return (λ, hR, hL, C1)
end

"""
    compute_lambda(st::MixtureState, ev=critical_eigenvectors(st)) -> (λ, H, Ĥ)

`M`-species exponent parameter of SPEC §5, `λ = ⟨Ĥ, A 𝓕[H,H] A⟩`, with the Kob–Nauroth
normalised critical eigenvectors `H`, `Ĥ` ([`critical_eigenvectors`](@ref)), which it
returns as the one-component method returns `hR`, `hL`. For `M = 1` it equals the
one-component `λ` (test/test_sbr_mixture.jl).
"""
function compute_lambda(st::MixtureState, ev=critical_eigenvectors(st))
    FH = sbr_functional(st, ev.H)
    return _ip(st, ev.Ĥ, [st.A[i] * FH[i] * st.A[i] for i in eachindex(FH)]), ev.H, ev.Ĥ
end
