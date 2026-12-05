using LinearAlgebra

@testset "DeltaSigma2" begin

    # Same PY hard-sphere critical point as the λ test, η_c ≈ 0.51593.
    η = 0.51593;
    ρ = η*6/π; kBT = 1.0; m = 1.0

    Nk = 100; kmax = 40.0
    dk = kmax/Nk; k_array = dk*(collect(1:Nk) .- 0.5)
    Sₖ = S_PY.(k_array, η)
    γ = @. k_array^2*kBT/(m*Sₖ)
    kernel = ModeCouplingTheory.dDimModeCouplingKernel(ρ, kBT, m, k_array, Sₖ, 3)
    sol = solve_steady_state(γ, Sₖ, kernel; tolerance=10^-8, verbose=false)
    fk = get_F(sol, 1, :) ./ Sₖ

    λ, hR, hL, C1 = compute_lambda(kernel, fk)
    μ = compute_mu(kernel, fk, hL)
    @test compute_mu(kernel, fk) ≈ μ

    # the kernel's c(k) is the PY direct correlation function the grid was built from
    @test kernel.C ≈ c_PY.(k_array, η)

    @test μ ≈ -0.012334664133691468 rtol=1e-6     # regression pin, Nk=100, kmax=40

    # --- S(0) -------------------------------------------------------------------
    # extrapolating c(k) in k² from the grid must reproduce the exact PY S(0)
    @test S0_PY(η) ≈ (1 - η)^4 / (1 + 2η)^2
    @test extrapolate_S0(kernel) ≈ S0_PY(η) rtol=1e-5

    # --- F_c(0) from the k → 0 limit of the MCT functional ----------------------------
    dcex = dcf_PY(k_array, η)[2]
    Fc0  = compute_Fc0(kernel, fk; dc=dcex, S0=S0_PY(η))
    @test compute_Fc0(kernel, fk) ≈ Fc0 rtol=1e-5            # spline c′, extrapolated S(0)
    @test Fc0 / S0_PY(η) ≈ 0.43726510467740876 rtol=1e-6      # regression pin, f_c(0)

    # the limit formula against the continuum functional m(q) = (n S(q)/2q²)∫[q̂·v]² F F at
    # small q, for a smooth plateau (q = 0.02 avoids the Float64 cancellation of c_PY below
    # k ≈ 0.02); and the midpoint sum is converged on a fine grid
    Fsyn(p) = 0.45 * S_PY(p, η) * exp(-0.01p^2)
    β = [j / sqrt(4j^2 - 1) for j in 1:63]
    E = eigen(SymTridiagonal(zeros(64), β)); xs, ws = E.values, 2 .* E.vectors[1, :] .^ 2
    cη(p) = c_PY(p, η)
    function m_cont(q)
        acc = 0.0; N = 400; h = kmax / N
        for cell in 0:N-1, (x, w) in zip(xs, ws)
            p = h * (cell + (x + 1) / 2)
            inner = sum(ws[i] * (r = sqrt(q^2 + p^2 - 2q * p * xs[i]);
                                 (p * xs[i] * cη(p) + (q - p * xs[i]) * cη(r))^2 * Fsyn(r)) for i in eachindex(xs))
            acc += w * h / 2 * p^2 * Fsyn(p) * inner
        end
        return ρ * S_PY(q, η) / (2q^2) / (4π^2) * acc
    end
    kf = collect((kmax / 400) .* ((1:400) .- 0.5))
    Kf = BipolarMCTKernel(BipolarMCTKernel(1.0, 1.0, 1.0, kf, ones(400), 3; store=false), ρ, S_PY.(kf, η))
    F0f = compute_Fc0(Kf, Fsyn.(kf) ./ Kf.Sk; dc=dcf_PY(kf, η)[2], S0=S0_PY(η))
    m = m_cont(0.02)
    @test F0f ≈ S0_PY(η) * m / (1 + m) rtol=1e-3

    # --- Δσ² = μ² n_c F_c(0) ----------------------------------------------------------
    Δσ² = compute_DeltaSigma2(kernel, fk, hL; Fc0)
    @test Δσ² ≈ μ^2 * ρ * Fc0
    @test compute_DeltaSigma2(kernel, fk; Fc0) ≈ Δσ²
    @test compute_DeltaSigma2(kernel, fk, hL) ≈ Δσ² rtol=1e-5     # default F_c(0)
    @test Δσ² ≈ 8.718399152682948e-7 rtol=1e-6                    # regression pin, Nk=100, kmax=40

    # --- μ without eigenvectors -------------------------------------------------------
    # A uniform static u in Eqs. (44)–(46) of Laudicina, Janssen & Szamel (arXiv:2512.13092)
    # turns 1/S into 1/S - c u in the bare term, so the plateau obeys F/(S-F) = m[F](1 + S c u),
    # whose source is Eq. (77). On the glass side (1 - E0)² ∝ σ + μu = Cε + μu, hence
    # ∂_u(1-E0)² / ∂_ε(1-E0)² → μ/C as ε → 0: only the top eigenvalue enters, no h₀ᴸ and no
    # normalisation. (The paper's Δσ² = 0.0045 would need |μ|/C ≈ 0.57.)
    MB = MCTBetaScaling
    function one_minus_E0(η, u, F)
        S = S_PY.(k_array, η)
        K = BipolarMCTKernel(6η / π, 1.0, 1.0, k_array, S, 3)
        a = 1 .+ S .* K.C .* u
        for _ in 1:50                                  # Newton with the exact Jacobian
            m = MB.memory_functional(K, F)
            J = Diagonal(@. a * (1 + m)^2 / (1 + a * m)^2) * stability_matrix(K, F)
            r = F .- @. S * a * m / (1 + a * m)
            norm(r, Inf) < 1e-14 && return 1 - first(perron_pair(J))
            F = F .- (I - J) \ r
        end
        error("plateau with u did not converge")
    end
    φc = 0.5159121341                                  # η_c of this grid
    εs = (1e-4, 4e-5, 1.6e-5, 6.4e-6)
    ratio_fd, ratio_code = Float64[], Float64[]
    for ε in εs
        ηε = φc * (1 + ε); ρε = 6ηε / π
        Sε = S_PY.(k_array, ηε)
        Kε = BipolarMCTKernel(ρε, 1.0, 1.0, k_array, Sε, 3)
        Fε = steady_state(Kε); fε = Fε ./ Sε
        hLε = compute_lambda(Kε, fε)[3]
        kdε = ModeCouplingTheory.dDimModeCouplingKernel(ρε, 1.0, 1.0, k_array, Sε, 3)
        dcdn = (dcf_PY(k_array, ηε + 1e-6)[1] .- dcf_PY(k_array, ηε - 1e-6)[1]) ./ 2e-6 .* (π / 6)
        push!(ratio_code, compute_mu(kdε, fε, hLε) / compute_C(kdε, fε, dcdn, hLε)[1])
        y(e, u) = one_minus_E0(e, u, Fε)^2
        δ = ε / 20
        push!(ratio_fd, (y(ηε, δ) - y(ηε, -δ)) / (y(ηε * (1 + δ), 0.0) - y(ηε * (1 - δ), 0.0)))
    end
    X = [ones(4) sqrt.(collect(εs)) collect(εs)]       # both drift like √ε; compare at ε → 0
    @test (X \ ratio_fd)[1] ≈ (X \ ratio_code)[1] rtol=2e-3

end
