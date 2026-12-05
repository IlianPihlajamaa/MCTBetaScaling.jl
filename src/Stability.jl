using LinearAlgebra

"""
    stability_matrix(kernel::BipolarMCTKernel, F) -> C0

MCT stability matrix in the `δF` representation at the plateau `F` (unnormalised, `F = S f`),

    C0[i,j] = ρ A(k_i)² Σ_l w_{ijl} U₀(k_i,p_j,r_l)² B(r_l),   A = S - F,  B = F ,

the exact Jacobian `∂Φ_i/∂F_j` of the discrete plateau map [`steady_state_map`](@ref). It has non-negative entries, so its top eigenvalue `E0` is real and simple (Perron); `E0 = 1` at the critical point. The `f`-representation used by [`compute_lambda`](@ref) is `C1 = S⁻¹ C0 S`.
"""
function stability_matrix(K::BipolarMCTKernel{T}, F::AbstractVector) where {T}
    Nk, k, C = K.Nk, K.k_array, K.C
    A  = K.Sk .- F
    C0 = zeros(promote_type(T, eltype(F)), Nk, Nk)
    Threads.@threads for i in 1:Nk
        buf = Vector{T}(undef, Nk)
        k2  = k[i]^2
        pre = K.ρ * A[i]^2 / k2^2                   # U₀² = N₀²/k⁴
        for j in 1:Nk
            lo, hi = triangle_bounds(i, j, Nk)
            w  = triangle_weights(K, buf, i, j, lo, hi)
            p2 = k[j]^2
            cp = C[j]
            s  = zero(eltype(C0))
            @inbounds @simd for l in lo:hi
                N0 = _N0(k2, p2, k[l]^2, C[l], cp)
                s += w[l-lo+1] * N0^2 * F[l]
            end
            C0[i, j] = pre * s
        end
    end
    return C0
end

"""
    perron_pair(C) -> (E0, ρR, ℓ)

Largest real eigenvalue of `C` with its right (`C ρR = E0 ρR`) and left (`ℓᵀ C = E0 ℓᵀ`) eigenvectors, both scaled to unit sum (positive for a Perron matrix).
"""
function perron_pair(C::AbstractMatrix)
    ER = eigen(C)
    iR = argmax(real.(ER.values))
    ρR = real.(ER.vectors[:, iR])
    EL = eigen(collect(transpose(C)))
    ℓ  = real.(EL.vectors[:, argmax(real.(EL.values))])
    ρR ./= sum(ρR)
    ℓ  ./= sum(ℓ)
    return real(ER.values[iR]), ρR, ℓ
end

"C₀[X] = A Y₀[X] A of SPEC §3."
sbr_C0(st::MixtureState, X) = [st.A[i] * Y * st.A[i] for (i, Y) in enumerate(sbr_Y0(st, X))]

"""
    sbr_C0adj(st, B)

Exact adjoint of [`sbr_C0`](@ref) for `⟨X, Y⟩ = Δk Σ Tr[XᵀY]` (SPEC §3).
"""
function sbr_C0adj(st::MixtureState, B)
    Nk = length(st.k)
    Bt = [st.Nm .* (st.A[i] * B[i] * st.A[i]) for i in 1:Nk]
    out = Vector{Matrix{Float64}}(undef, Nk)
    Threads.@threads for j in 1:Nk
        T1, T2, T3, T4 = zero(st.Nm), zero(st.Nm), zero(st.Nm), zero(st.Nm)
        for i in 1:Nk
            LQ, LP, LF = st.sK0[i, j]
            T1 .+= LQ .* Bt[i]
            T2 .+= Bt[i] .* LP
            T3 .+= Bt[i] .* LP'
            T4 .+= Bt[i] .* LF
        end
        c = st.c[j]
        out[j] = T1 .+ T2 * c .+ c * T3 .+ c * T4 * c
    end
    return out
end

# Dominant eigenpair by power iteration, from X0.
function _dominant(op, X0; tol=1e-12, maxiter=100_000)
    nrm(X) = sqrt(sum(sum(abs2, Xi) for Xi in X))
    X = X0 ./ nrm(X0)
    for _ in 1:maxiter
        Y = op(X)
        E = sum(dot(X[i], Y[i]) for i in eachindex(X))
        Y = Y ./ nrm(Y)
        δ = nrm(Y .- X)
        X = Y
        δ < tol && return E, X
    end
    error("power iteration did not converge in $maxiter steps.")
end

"""
    critical_eigenvectors(st; tol=1e-12) -> (; E0, E0adj, H, Ĥ)

Dominant right eigenvector `H` of [`sbr_C0`](@ref) and `Ĥ` of [`sbr_C0adj`](@ref) by power
iteration, Kob–Nauroth normalised (SPEC §4): `⟨Ĥ, H⟩ = 1`, `⟨Ĥ, H A⁻¹ H⟩ = 1`.
"""
function critical_eigenvectors(st::MixtureState; tol=1e-12)
    E0, H     = _dominant(X -> sbr_C0(st, X), st.F; tol)
    E0adj, Ĥ  = _dominant(B -> sbr_C0adj(st, B), st.F; tol)
    s1 = _ip(st, Ĥ, H)
    s2 = _ip(st, Ĥ, [H[i] * st.Ainv[i] * H[i] for i in eachindex(H)])
    return (; E0, E0adj, H=(s1 / s2) .* H, Ĥ=(s2 / s1^2) .* Ĥ)
end
