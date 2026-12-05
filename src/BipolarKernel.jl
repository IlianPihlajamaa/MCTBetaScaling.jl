using LinearAlgebra
using ModeCouplingTheory
import ModeCouplingTheory: MemoryKernel, evaluate_kernel!, evaluate_kernel, dDimModeCouplingKernel, surface_d_dim_unit_sphere
import SpecialFunctions: beta_inc, beta

# ---------------------------------------------------------------------------
# Bipolar quadrature on the MCT grid.
#
# For any g(p, |k-p|),
#
#   ∫dᵈp/(2π)ᵈ g = Ω_{d-1} 2^{3-d}/(2π)ᵈ k^{2-d} ∫dp ∫_{|k-p|}^{k+p} dr p r J^{(d-3)/2} g(p, r)
#                = Ω_{d-1}/(2π)ᵈ ∫dp p^{d-1} ∫_{-1}^{1} ds (1-s²)^{(d-3)/2} g ,
#
# J = 4k²p² - (k²+p²-r²)², s = (k²+p²-r²)/2kp, Ω_{d-1} = surface_d_dim_unit_sphere(d-1).
# On the grid k_i = (i - ½)Δk the legs p = k_j, r = k_l close a triangle with k_i iff
# |i-j|+1 ≤ l ≤ i+j-1, and the grid truncates l ≤ Nk. The cell edges of r are then
# exactly |k_i - p_j| and k_i + p_j.
# ---------------------------------------------------------------------------
@inline triangle_bounds(i, j, Nk) = (abs(i - j) + 1, min(i + j - 1, Nk))

# J^{(d-3)/2}, without a pow call in the common dimensions.
@inline function _Jpow(k, p, r, d)
    d == 3 && return one(k)
    J = 4k^2 * p^2 - (k^2 + p^2 - r^2)^2
    d == 2 && return 1 / sqrt(J)
    d == 4 && return sqrt(J)
    return J^((d - 3) / 2)
end

"""
    angular_cdf(s, d)

`G_d(s) = ∫_{-1}^{s} (1-t²)^{(d-3)/2} dt`, the cumulative angular measure between two wavevectors in `d` dimensions; `G_d(1) = Ω_d/Ω_{d-1}`.
"""
@inline function angular_cdf(s, d)
    d == 2 && return asin(s) + π / 2
    d == 3 && return 1 + s
    d == 4 && return (s * sqrt(1 - s^2) + asin(s)) / 2 + π / 4
    a = (d - 1) / 2
    return 2.0^(d - 2) * beta_inc(a, a, (1 + s) / 2)[1] * beta(a, a)
end

# cos∠(k, p) on the edge r = mΔk of the r-cells.
@inline _cos_edge(k, p, m, Δk) = clamp((k^2 + p^2 - (m * Δk)^2) / (2k * p), -one(k), one(k))

"""
    BipolarMCTKernel(ρ, kBT, m, k_array, Sₖ, d; weights=:midpoint, store=length(k_array) ≤ 250)
    BipolarMCTKernel(kernel::dDimModeCouplingKernel)

One-component mode-coupling memory kernel in `d` dimensions,

    K(k) = ρ kBT/(2m) ∫dᵈp/(2π)ᵈ V(k,p)² F(p) F(|k-p|),   V = k̂·[p c(p) + (k-p) c(|k-p|)] ,

discretised with the bipolar quadrature `∫dᵈp/(2π)ᵈ g → Σ_{j,l} w_{ijl} g(p_j, r_l)` on the midpoint grid `k_array` (`k₁ = Δk/2`), over the triangle `|i-j|+1 ≤ l ≤ min(i+j-1, Nk)`. It is a `ModeCouplingTheory.MemoryKernel`, so `solve_steady_state` works with it, and [`compute_gamma`](@ref), [`compute_lambda`](@ref) and [`steady_state`](@ref) use the same weights — the stability matrix is then the exact Jacobian of the discrete plateau map.

# Weights

* `:midpoint`: `w_{ijl} = Ω_{d-1} 2^{3-d}/(2π)ᵈ k_i^{2-d} p_j r_l J^{(d-3)/2} Δk²`, the discretisation of `dDimModeCouplingKernel` (the two kernels agree to rounding).
* `:anglecell`: the angular measure is integrated exactly over each `r`-cell at `p = p_j`, `w̃_{ijl} = Ω_{d-1}/(2π)ᵈ p_j^{d-1} Δk [G_d(s_{l-1}) - G_d(s_l)]` with `G_d` the [`angular_cdf`](@ref) and `s_m` the cosine on the cell edge `r = mΔk`, then symmetrised, `w = (w̃_{ijl} + w̃_{ilj})/2`. In `d = 2` this integrates the `J^{-1/2}` edge singularity that `:midpoint` samples.

`store = true` keeps the weights in a packed triangle (`≈ Nk³/2` numbers); otherwise they are recomputed on the fly.
"""
struct BipolarMCTKernel{T} <: MemoryKernel
    d::Int
    ρ::T
    kBT::T
    m::T
    Nk::Int
    k_array::Vector{T}
    Δk::T
    Sk::Vector{T}
    C::Vector{T}                 # c(k) = (1 - 1/S(k))/ρ
    weights::Symbol
    offsets::Matrix{Int}         # start of the (i,j) segment in W; 0×0 when not stored
    W::Vector{T}
end

function BipolarMCTKernel(ρ, kBT, m, k_array, Sₖ, d::Integer; weights::Symbol=:midpoint,
                          store::Bool=length(k_array) <= 250)
    T  = float(promote_type(typeof(ρ), typeof(kBT), typeof(m), eltype(k_array), eltype(Sₖ)))
    k  = collect(T, k_array)
    S  = collect(T, Sₖ)
    Nk = length(k)
    Δk = k[2] - k[1]
    @assert length(S) == Nk "k_array and Sₖ must have the same length."
    @assert k[1] ≈ Δk / 2 "The first grid point must be exactly half the grid spacing."
    @assert all(diff(k) .≈ Δk) "The grid must be equidistant."
    @assert weights in (:midpoint, :anglecell) "weights must be :midpoint or :anglecell."
    @assert d >= 2 "d must be at least 2."
    C = @. (1 - 1 / S) / T(ρ)
    K = BipolarMCTKernel{T}(d, T(ρ), T(kBT), T(m), Nk, k, Δk, S, C, weights, zeros(Int, 0, 0), T[])
    store || return K

    offsets = zeros(Int, Nk, Nk)
    n = 0
    for j in 1:Nk, i in 1:Nk
        lo, hi = triangle_bounds(i, j, Nk)
        offsets[i, j] = n
        n += hi - lo + 1
    end
    W = Vector{T}(undef, n)
    Threads.@threads for i in 1:Nk
        for j in 1:Nk
            lo, hi = triangle_bounds(i, j, Nk)
            _weights!(view(W, offsets[i, j] .+ (1:hi-lo+1)), K, i, j, lo, hi)
        end
    end
    return BipolarMCTKernel{T}(d, T(ρ), T(kBT), T(m), Nk, k, Δk, S, C, weights, offsets, W)
end

BipolarMCTKernel(kernel::dDimModeCouplingKernel; kwargs...) =
    BipolarMCTKernel(kernel.ρ, kernel.kBT, kernel.m, kernel.k_array, kernel.Sk, kernel.d;
                     weights=:midpoint, kwargs...)

"""
    BipolarMCTKernel(template::BipolarMCTKernel, ρ, Sₖ)

Kernel at a new density and structure factor on the grid of `template`, sharing (not
copying) its stored weights, which depend on the grid only.
"""
function BipolarMCTKernel(K::BipolarMCTKernel{T}, ρ, Sₖ) where {T}
    S = collect(T, Sₖ)
    @assert length(S) == K.Nk "Sₖ must live on the grid of the template kernel."
    C = @. (1 - 1 / S) / T(ρ)
    return BipolarMCTKernel{T}(K.d, T(ρ), K.kBT, K.m, K.Nk, K.k_array, K.Δk, S, C, K.weights,
                               K.offsets, K.W)
end

# Fill buf[1:hi-lo+1] with w_{ijl}, l = lo:hi.
function _weights!(buf, K::BipolarMCTKernel{T}, i, j, lo, hi) where {T}
    d, Δk, k = K.d, K.Δk, K.k_array
    ki, pj = k[i], k[j]
    Ω = T(surface_d_dim_unit_sphere(d - 1))
    if K.weights === :midpoint
        P = Ω * T(2)^(3 - d) / T(2π)^d * Δk^2 / ki^(d - 2)
        @inbounds for l in lo:hi
            rl = k[l]
            buf[l-lo+1] = P * pj * rl * _Jpow(ki, pj, rl, d)
        end
    else
        Q = Ω / T(2π)^d * Δk / 2                       # the ½ of the symmetrisation
        a = Q * pj^(d - 1)
        Gprev = angular_cdf(_cos_edge(ki, pj, lo - 1, Δk), d)
        @inbounds for l in lo:hi
            Gl = angular_cdf(_cos_edge(ki, pj, l, Δk), d)
            rl = k[l]                                   # w̃_{ilj}: p-leg r_l, r-cell j
            Gj = angular_cdf(_cos_edge(ki, rl, j - 1, Δk), d) - angular_cdf(_cos_edge(ki, rl, j, Δk), d)
            buf[l-lo+1] = a * (Gprev - Gl) + Q * rl^(d - 1) * Gj
            Gprev = Gl
        end
    end
    return buf
end

# w_{ijl}, l = lo:hi, as a view: into the packed store, or into `buf` after filling it.
@inline function triangle_weights(K::BipolarMCTKernel, buf, i, j, lo, hi)
    n = hi - lo + 1
    isempty(K.W) && return view(_weights!(buf, K, i, j, lo, hi), 1:n)
    return view(K.W, K.offsets[i, j]+1:K.offsets[i, j]+n)
end

# k² U₀ with U₀ = ṽ_k(p, k-p) = k·[c(r)(k-p) + c(p)p]/k², the bare MCT vertex.
@inline function _N0(k2, p2, r2, cr, cp)
    μ = (k2 + p2 - r2) / 2
    return cr * (k2 - μ) + cp * μ
end

"""
    memory_functional(kernel::BipolarMCTKernel, F) -> m

`m(k) = K(k)/γ(k) = (ρ S(k)/2) ∫dᵈp/(2π)ᵈ U₀² F(p) F(|k-p|)`, `γ = kBT k²/(m S)`, with
`U₀ = V/k` the vertex of [`BipolarMCTKernel`](@ref); `m = f/(1-f)` at the plateau.
Generic in the element type of `F` (ForwardDiff-compatible).
"""
memory_functional(K::BipolarMCTKernel{T}, F::AbstractVector) where {T} =
    memory_functional!(similar(F, promote_type(T, eltype(F))), K, F)

function memory_functional!(out::AbstractVector, K::BipolarMCTKernel{T}, F::AbstractVector) where {T}
    Nk, k, C = K.Nk, K.k_array, K.C
    @assert length(F) == Nk
    Threads.@threads for i in 1:Nk
        buf = Vector{T}(undef, Nk)
        k2  = k[i]^2
        acc = zero(eltype(out))
        for j in 1:Nk
            lo, hi = triangle_bounds(i, j, Nk)
            w  = triangle_weights(K, buf, i, j, lo, hi)
            p2 = k[j]^2
            cp = C[j]
            s  = zero(eltype(out))
            @inbounds @simd for l in lo:hi
                N0 = _N0(k2, p2, k[l]^2, C[l], cp)
                s += w[l-lo+1] * N0^2 * F[l]
            end
            acc += s * F[j]
        end
        out[i] = K.ρ * K.Sk[i] / 2 * acc / k2^2
    end
    return out
end

function evaluate_kernel!(out::Diagonal, K::BipolarMCTKernel, F::AbstractVector, t)
    memory_functional!(out.diag, K, F)
    @. out.diag *= K.kBT * K.k_array^2 / (K.m * K.Sk)        # K = γ m
    return out
end

function evaluate_kernel(K::BipolarMCTKernel, F::AbstractVector, t)
    out = Diagonal(similar(F, promote_type(eltype(K.Sk), eltype(F))))
    return evaluate_kernel!(out, K, F, t)
end

# ---------------------------------------------------------------------------
# M-component (polydisperse) kernel: statics, plateau and the bipolar l-sums.
# Formulas from sbr_constants_handoff/docs/SPEC.md, cited as §n; d = 3.
#
# Every operator of §3–§6 has the form
#
#   Y[X]_i = N ∘ Σ_j Σ_l (w_ijl/k_i⁴) asm( g(k_i, p_j, ℓ_l) .* blocks(ℓ_l), J(X_j) ),
#
# linear in the ℓ-leg blocks {Q_l = c_l L_l c_l, P_l = c_l L_l, F_l = L_l} (L = F^c, or H
# for 𝓕[H,H]) and in the p-leg matrices J(X_j) (X_j c_j, c_j X_j, ...). So the l-sums
# Σ_l (w/k⁴) g_m block_m(l) are taken once per (i, j) (`_lsums`, O(N³M²)), and each
# application only Hadamard-multiplies them with J(X_j) (`_apply`, O(N²M²)).
# `_integrand` evaluates the same `coef`/`asm` at a single triangle, for the tests (T7).
# Y₀ and Y₀⁽¹⁾ live here; the q-expansion operators y₁, y₁⁽¹⁾, 𝒴₂ in Gamma.jl.
# ---------------------------------------------------------------------------

# Triangle invariants, §2.
@inline function _invariants(k, p, ℓ)
    Ka = (k^2 - p^2 + ℓ^2) / 2
    Kp = (k^2 + p^2 - ℓ^2) / 2
    Pa = (k^2 - p^2 - ℓ^2) / 2
    G  = -(ℓ^2 * Kp + p^2 * Ka) / p
    return Ka, Kp, Pa, G
end

# Scalar coefficient of each ℓ-block, per operator.
function _cK0(k, p, ℓ)                                   # §3, blocks (Q, P, F)
    Ka, Kp = _invariants(k, p, ℓ)
    return (Ka^2, Ka * Kp, Kp^2)
end
_cK01(k, p, ℓ) = (_invariants(k, p, ℓ)[2] / (k * p)) .* _cK0(k, p, ℓ)   # §3, w → w cosθ

# p-leg matrices J(X_j) and the assembly asm(L, J), L the (weighted) ℓ-blocks.
_jK0(X, c, c1, Lc) = (X, X * c, c * X, c * X * c)
_aK0(L, J) = L[1] .* J[1] .+ L[2] .* J[2] .+ L[2]' .* J[3] .+ L[3] .* J[4]

const _OP_Y0  = (coef=_cK0,  kinds=(:Q, :P, :F), jdata=_jK0, asm=_aK0)
const _OP_Y01 = (coef=_cK01, kinds=(:Q, :P, :F), jdata=_jK0, asm=_aK0)

_block(kind, cl, Ll) = kind === :Q ? cl * Ll * cl : kind === :P ? cl * Ll : Ll

"""
    _integrand(op, k, p, ℓ, cl, Ll, X, cp, c1p, Lcp)

The braces `{…}` of operator `op` at one triangle `(k, p, ℓ)`, without `N∘` and `w/k⁴`:
`cl, Ll` on the ℓ-leg, `X, c(p), c′(p), ∇²c(p)` on the p-leg.
"""
function _integrand(op, k, p, ℓ, cl, Ll, X, cp, c1p, Lcp)
    g = op.coef(k, p, ℓ)
    return op.asm(ntuple(m -> g[m] .* _block(op.kinds[m], cl, Ll), length(g)),
                  op.jdata(X, cp, c1p, Lcp))
end

# (i, j) ↦ Σ_l (w_ijl/k_i⁴) g_m(k_i, p_j, ℓ_l) block_m(ℓ_l), for every block m of `op`.
function _lsums(k, op, c, L)
    Nk, M, Δk = length(k), size(L[1], 1), k[2] - k[1]
    blocks = map(kd -> [_block(kd, c[l], L[l]) for l in 1:Nk], op.kinds)
    nb  = length(op.kinds)
    out = Matrix{NTuple{nb,Matrix{Float64}}}(undef, Nk, Nk)
    Threads.@threads for i in 1:Nk
        for j in 1:Nk
            acc = ntuple(_ -> zeros(M, M), nb)
            lo, hi = triangle_bounds(i, j, Nk)
            for l in lo:hi
                w = Δk^2 * k[j] * k[l] / (4π^2 * k[i]^5)      # w_ijl / k_i⁴, §2
                g = op.coef(k[i], k[j], k[l])
                for m in 1:nb
                    axpy!(w * g[m], blocks[m][l], acc[m])
                end
            end
            out[i, j] = acc
        end
    end
    return out
end

function _apply(st, op, sums, X)
    Nk = length(st.k)
    J  = [op.jdata(X[j], st.c[j], st.c1[j], st.Lc[j]) for j in 1:Nk]
    Y  = Vector{Matrix{Float64}}(undef, Nk)
    Threads.@threads for i in 1:Nk
        acc = zero(st.Nm)
        for j in 1:Nk
            acc .+= op.asm(sums[i, j], J[j])
        end
        Y[i] = st.Nm .* acc
    end
    return Y
end

"""
    MixtureState(k, x, n, S, F; dc=nothing, Aderiv=:fd4)

Critical-point statics of an `M`-species mixture, as SPEC §1–2 needs them: number fractions
`x`, total density `n`, and on the midpoint grid `k` (`k₁ = Δk/2`) the Kob–Nauroth partial
structure factors `S` (`S → diag(x)` at large `k`) and the critical plateau `F = F^c`, both
vectors of symmetric `M×M` matrices. `F` must be the plateau of the same discrete functional
(T2, [`sbr_plateau_map`](@ref)), e.g. `get_F` of `solve_steady_state` with a
`MultiComponentModeCouplingKernel` on the same grid.

`c` follows from Ornstein–Zernike. `dc = (c′, c″)` (vectors of matrices) defaults to a
quintic spline through each entry of `c` ([`dcf_derivatives`](@ref)); pass the analytic
closure when there is one. `A′, ∇²A` come from [`even_derivatives`](@ref) with `scheme = Aderiv`.
"""
struct MixtureState
    k::Vector{Float64}
    Δk::Float64
    x::Vector{Float64}
    n::Float64
    Nm::Matrix{Float64}                         # N_αβ = n/(x_α x_β)
    S::Vector{Matrix{Float64}}
    c::Vector{Matrix{Float64}}
    c1::Vector{Matrix{Float64}}                 # c′
    Lc::Vector{Matrix{Float64}}                 # ∇²c
    F::Vector{Matrix{Float64}}
    A::Vector{Matrix{Float64}}                  # S - F
    Ainv::Vector{Matrix{Float64}}
    A1::Vector{Matrix{Float64}}                 # A′
    LA::Vector{Matrix{Float64}}                 # ∇²A
    sK0::Matrix{NTuple{3,Matrix{Float64}}}      # l-sums of Y₀
    sK01::Matrix{NTuple{3,Matrix{Float64}}}     # l-sums of Y₀⁽¹⁾
end

function MixtureState(k, x, n, S, F; dc=nothing, Aderiv::Symbol=:fd4)
    k  = collect(Float64, k)
    Nk = length(k)
    Δk = k[2] - k[1]
    @assert k[1] ≈ Δk / 2 && all(diff(k) .≈ Δk) "k must be the midpoint grid k_i = (i - ½)Δk."
    x = collect(Float64, x)
    M = length(x)
    @assert sum(x) ≈ 1 "the number fractions x must sum to 1."
    @assert length(S) == Nk && length(F) == Nk "S and F need one matrix per grid point."
    @assert all(s -> size(s) == (M, M), S) && all(f -> size(f) == (M, M), F) "S and F must be $M×$M."
    S = [_sym(Matrix{Float64}(s)) for s in S]
    F = [_sym(Matrix{Float64}(f)) for f in F]
    c = [_sym((Diagonal(1 ./ x) - inv(s)) / n) for s in S]          # §1, Ornstein–Zernike
    c1, c2 = dc === nothing ? _entrywise(dcf_derivatives, k, c) :
             ([Matrix{Float64}(a) for a in dc[1]], [Matrix{Float64}(a) for a in dc[2]])
    Lc = [c2[i] .+ 2 .* c1[i] ./ k[i] for i in 1:Nk]
    A  = S .- F
    A1, A2 = _entrywise((k, y) -> even_derivatives(k, y; scheme=Aderiv), k, A)
    LA = [A2[i] .+ 2 .* A1[i] ./ k[i] for i in 1:Nk]
    return MixtureState(k, Δk, x, float(n), n ./ (x * x'), S, c, c1, Lc, F, A, inv.(A), A1, LA,
                        _lsums(k, _OP_Y0, c, F), _lsums(k, _OP_Y01, c, F))
end

# ⟨X, Y⟩ = Δk Σ_i Tr[X_iᵀ Y_i], §1.
_ip(st, X, Y) = st.Δk * sum(dot(X[i], Y[i]) for i in eachindex(X))

"Y₀[X] of SPEC §3."
sbr_Y0(st::MixtureState, X) = _apply(st, _OP_Y0, st.sK0, X)
"Y₀⁽¹⁾[X] of SPEC §3 (weights `w cosθ`)."
sbr_Y01(st::MixtureState, X) = _apply(st, _OP_Y01, st.sK01, X)
"𝓕[L, L] of SPEC §5 (= ½Y₀[L] with `L` on both legs; `L = F` gives the MCT functional, §3)."
sbr_functional(st::MixtureState, L) = _apply(st, _OP_Y0, _lsums(st.k, _OP_Y0, st.c, L), L) ./ 2
