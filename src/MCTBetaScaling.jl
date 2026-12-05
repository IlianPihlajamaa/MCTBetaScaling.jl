


module MCTBetaScaling
    using ModeCouplingTheory, SpecialFunctions, LinearAlgebra

    export BetaScalingEquation
    export StochasticBetaScalingEquation
    export compute_lambda
    export compute_gamma, gamma_matrices, glass_sweep, sweep_summary
    export BipolarMCTKernel, memory_functional, steady_state_map
    export stability_matrix, perron_pair, steady_state, find_critical_packing
    export c_PY, S_PY, dcf_PY, dcf_derivatives, dcf_spline
    export PYHyperspheres, solve_PY, dcf_PY_numeric
    export compute_C
    export compute_mu
    export compute_DeltaSigma2, compute_Fc0
    export S0_PY, extrapolate_S0
    export MixtureState, compute_sbr_constants, compute_sigma_mixture

    # One file per quantity, each with the one-component and the M-component (MixtureState) methods.
    for file in ["HelperFunctions.jl", "BetaScaling.jl", "StochasticBetaScaling.jl", "Structure.jl",
                 "BipolarKernel.jl", "Stability.jl", "SteadyState.jl", "lambda.jl",
                 "Gamma.jl", "SeparationParameter.jl", "DeltaSigma2.jl"]
        include(file)
    end

    """
        compute_sbr_constants(st::MixtureState; S0=extrapolate_S0(st), dcdn, tol=1e-12, gmres_rtol=1e-12)
            -> (; λ, Γ, Γ_dir, Γ_mix, Δσ2, Δσ2_std, Δσ2_conv, split, E0, E0adj, H, Ĥ, Φ, Ψ, μ, μ_conv, Fc0, Fc0_std, gmres)

    All SBR constants of an `M`-species mixture at its critical point (SPEC §4–§7), sharing one
    pair of critical eigenvectors: [`compute_lambda`](@ref), [`compute_gamma`](@ref),
    [`compute_mu`](@ref), [`compute_Fc0`](@ref) on a [`MixtureState`](@ref).

    `dcdn[γ][i] = (∂c/∂n_γ)(k_i)` gives the sum-rule vertex: `Δσ2` uses it in `μ` and `F^c(0)`,
    `Δσ2_std` only in `μ`, `Δσ2_conv` is the paper's Eq. 84; `split` is the (density, cross,
    composition) decomposition of `Δσ2`. `S0 = S(k→0)` (`M×M`). `E0` should be ≈ 1 (T3).
    """
    function compute_sbr_constants(st::MixtureState; S0=extrapolate_S0(st), dcdn=nothing, tol=1e-12,
                                   gmres_rtol=1e-12)
        dcdn === nothing && @warn "compute_sbr_constants: no dcdn given, Δσ2 uses the convolution vertex (SPEC §7 says not to)"
        ev = critical_eigenvectors(st; tol)
        λ  = first(compute_lambda(st, ev))
        G  = compute_gamma(st, ev; gmres_rtol)
        μ, μ_conv    = compute_mu(st, ev.Ĥ; dcdn), compute_mu(st, ev.Ĥ)
        Fc0, Fc0_std = compute_Fc0(st; S0, dcdn), compute_Fc0(st; S0)
        n = st.n
        return (; λ, G.Γ, G.Γ_dir, G.Γ_mix, Δσ2=n * dot(μ, Fc0 * μ), Δσ2_std=n * dot(μ, Fc0_std * μ),
                Δσ2_conv=n * dot(μ_conv, Fc0_std * μ_conv), split=_DeltaSigma2_split(st, μ, Fc0),
                ev.E0, ev.E0adj, ev.H, ev.Ĥ, G.Φ, G.Ψ, μ, μ_conv, Fc0, Fc0_std, G.gmres)
    end

    """
        compute_sbr_constants(kernel::dDimModeCouplingKernel, f; dcdn, dc=dcf_derivatives(kernel.k_array, kernel.C),
                              S0=extrapolate_S0(kernel))
            -> (; λ, Γ, Γ_A, Γ_V, C, Δσ2, Δσ2_std, Δσ2_conv, E0, hR, hL, μ, μ_conv, Fc0, Fc0_std)

    One-component version: all SBR constants from the normalized plateau `f`, sharing one pair
    of eigenvectors `hR`, `hL` ([`compute_lambda`](@ref)), with [`compute_gamma`](@ref),
    [`compute_C`](@ref), [`compute_mu`](@ref) and [`compute_Fc0`](@ref). `dcdn = ∂c/∂n` (needed
    by `C`) also gives the sum-rule `Δσ2`, `Δσ2_std` and `Δσ2_conv` as in the mixture method,
    whose values it equals at `M = 1`. `dc = (c′, c″)`; `S0 = S(k→0)`.
    """
    function compute_sbr_constants(kernel::dDimModeCouplingKernel, f::AbstractVector; dcdn::AbstractVector,
                                   dc=dcf_derivatives(kernel.k_array, kernel.C), S0::Real=extrapolate_S0(kernel))
        λ, hR, hL, _ = compute_lambda(kernel, f)
        G = compute_gamma(kernel, f; dc)
        C = first(compute_C(kernel, f, dcdn, hL))
        μ, μ_conv    = compute_mu(kernel, f, hL; dcdn), compute_mu(kernel, f, hL)
        Fc0, Fc0_std = compute_Fc0(kernel, f; dc=dc[1], S0, dcdn), compute_Fc0(kernel, f; dc=dc[1], S0)
        n = kernel.ρ
        return (; λ, G.Γ, G.Γ_A, G.Γ_V, C, Δσ2=n * μ^2 * Fc0, Δσ2_std=n * μ^2 * Fc0_std,
                Δσ2_conv=n * μ_conv^2 * Fc0_std, G.E0, hR, hL, μ, μ_conv, Fc0, Fc0_std)
    end

end # module
