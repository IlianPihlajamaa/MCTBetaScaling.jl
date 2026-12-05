using LinearAlgebra, ForwardDiff, Random
import ModeCouplingTheory: MultiComponentModeCouplingKernel, dDimModeCouplingKernel

# Tests T1–T8 of sbr_constants_handoff/docs/SPEC.md §8 for the MixtureState methods.
@testset "sbr_mixture" begin
    MB  = MCTBetaScaling
    SM  = ModeCouplingTheory.SMatrix
    sym(R) = (R + R') / 2
    Dr(f, r) = ForwardDiff.derivative(f, r)

    # --- T7: pointwise integrands vs ForwardDiff of the exact C_q (port of verify_expansion.py)
    rng = MersenneTwister(1)
    M, n = 3, 0.93
    x  = rand(rng, M) .+ 0.3; x ./= sum(x)
    Nm = n ./ (x * x')
    Cs = [sym(randn(rng, M, M)) for _ in 1:3]
    cfun(r) = sum(Cs[m] .* (exp(-r^2 * (0.7, 0.25, 1.6)[m]) * cos((0.0, 1.3, 0.4)[m] * r)) for m in 1:3)
    As = [sym(randn(rng, M, M)) for _ in 1:2]
    Afun(r) = Diagonal(x) + sum(As[m] .* exp(-r^2 * (0.4, 1.1)[m]) for m in 1:2)
    Fa = sym(randn(rng, M, M))
    # Four-term Hadamard form of Y_q[X] (k± = k ± q/2, p± = p ± q/2, ℓ-leg a = k - p unshifted).
    function Yq(kv, pv, q, X)
        a = kv - pv
        kp, km, pp, pm = kv + q / 2, kv - q / 2, pv + q / 2, pv - q / 2
        ca, cpp, cpm = cfun(norm(a)), cfun(norm(pp)), cfun(norm(pm))
        K = dot(kp, a) * dot(km, a) .* (ca * Fa * ca) .* X .+ dot(kp, a) * dot(km, pm) .* (ca * Fa) .* (X * cpm) .+
            dot(kp, pp) * dot(km, a) .* (Fa * ca) .* (cpp * X) .+ dot(kp, pp) * dot(km, pm) .* Fa .* (cpp * X * cpm)
        return Nm .* K ./ (dot(kp, kp) * dot(km, km))
    end
    Cq(kv, pv, q, X) = Afun(norm(kv + q / 2)) * Yq(kv, pv, q, X) * Afun(norm(kv - q / 2))
    halftrhess(f) = [tr(ForwardDiff.hessian(q -> f(q)[a, b], zeros(3))) / 2 for a in 1:M, b in 1:M]
    for _ in 1:3
        kv, pv = randn(rng, 3), randn(rng, 3)
        k, p, ℓ = norm(kv), norm(pv), norm(kv - pv)
        cl, cp, c1p = cfun(ℓ), cfun(p), Dr(cfun, p)
        Lcp = Dr(r -> Dr(cfun, r), p) + 2c1p / p
        pt(op, X) = Nm .* MB._integrand(op, k, p, ℓ, cl, Fa, X, cp, c1p, Lcp) ./ k^4
        X, Ψ = randn(rng, M, M), randn(rng, M, M)          # general, non-symmetric arguments
        Y0, y1, y11, Y2 = pt(MB._OP_Y0, X), pt(MB._OP_y1, X), pt(MB._OP_y11, X), pt(MB._OP_Y2, X)
        @test Y0 ≈ Yq(kv, pv, zeros(3), X) rtol = 1e-12
        @test pt(MB._OP_Y01, X) ≈ dot(kv, pv) / (k * p) .* Y0 rtol = 1e-12
        ∇Y = ForwardDiff.jacobian(q -> vec(Yq(kv, pv, q, X)), zeros(3))
        @test y1 ≈ reshape(∇Y * kv / k, M, M) rtol = 1e-10     # k̂·y₁vec
        @test y11 ≈ reshape(∇Y * pv / p, M, M) rtol = 1e-10    # p̂·y₁vec
        A, A1 = Afun(k), Dr(Afun, k)
        LA = Dr(r -> Dr(Afun, r), k) + 2A1 / k
        C2 = A * Y2 * A + (LA * Y0 * A + A * Y0 * LA) / 8 - A1 * Y0 * A1 / 4 + (A1 * y1 * A - A * y1 * A1) / 2
        @test C2 ≈ halftrhess(q -> Cq(kv, pv, q, X)) rtol = 1e-9
        Y0Ψ, y11Ψ = pt(MB._OP_Y0, Ψ), pt(MB._OP_y11, Ψ)       # l = 1 coupling, X = (q·p̂)Ψ
        @test dot(kv, pv) / (2k * p) * (A1 * Y0Ψ * A - A * Y0Ψ * A1) + A * y11Ψ * A ≈
              halftrhess(q -> Cq(kv, pv, q, dot(q, pv) / p .* Ψ)) rtol = 1e-9
    end

    # --- T1: exact discrete adjoint, random statics on a small grid --------------------
    Nk = 16
    kg = 0.5 .* ((1:Nk) .- 0.5)
    Sg = [Matrix(Diagonal(x)) .+ 0.05 .* exp(-kk^2 / 4) .* sym(randn(rng, M, M)) for kk in kg]
    st = MixtureState(kg, x, n, Sg, [0.5 .* s for s in Sg])
    X, B = [randn(rng, M, M) for _ in 1:Nk], [randn(rng, M, M) for _ in 1:Nk]
    @test MB._ip(st, B, MB.sbr_C0(st, X)) ≈ MB._ip(st, MB.sbr_C0adj(st, B), X) rtol = 1e-12

    # --- M = 1 Percus–Yevick hard spheres -------------------------------------------
    η, Nk = 0.51593, 100
    ρ  = 6η / π
    k  = collect(40 / Nk .* ((1:Nk) .- 0.5))
    Sk = S_PY.(k, η)
    K  = BipolarMCTKernel(ρ, 1.0, 1.0, k, Sk, 3)
    F  = steady_state(K)
    f  = F ./ Sk
    _, dc1, dc2 = dcf_PY(k, η)
    m1(v) = [fill(float(a), 1, 1) for a in v]
    st1 = MixtureState(k, [1.0], ρ, m1(Sk), m1(F); dc=(m1(dc1), m1(dc2)))
    S01 = fill(S0_PY(η), 1, 1)
    dn  = 1e-5                                   # ∂c/∂n by central differences of the closure (§1)
    dcdn1 = (c_PY.(k, η * (1 + dn)) .- c_PY.(k, η * (1 - dn))) ./ (2ρ * dn)
    R1  = compute_sbr_constants(st1; S0=S01, dcdn=[m1(dcdn1)])

    # T2: F is the fixed point of the spec's long-time map.
    @test maximum(abs, only.(MB.sbr_plateau_map(st1) .- st1.F)) < 1e-12
    # T3: η is ε ≈ 3.5e-5 above η_c of this grid, hence E0 = 0.9925.
    @test R1.E0 ≈ 1 atol = 1e-2
    @test R1.E0 ≈ first(perron_pair(stability_matrix(K, F))) rtol = 1e-10
    @test R1.E0adj ≈ R1.E0 rtol = 1e-10
    @test MB._ip(st1, R1.Ĥ, R1.H) ≈ 1
    @test MB._ip(st1, R1.Ĥ, [R1.H[i] * st1.Ainv[i] * R1.H[i] for i in 1:Nk]) ≈ 1
    # T4, against the existing one-component code and reference/mono_sumrule.py at this state
    # (φ = 0.515912(1 + 3.49e-5)). The spec's λ ≈ 0.735 and Γ ≈ 0.071 are not asserted:
    # λ is off-critical here and the repo's Γc is 0.097.
    λ_ref, _, hL, _ = compute_lambda(K, f)
    G = compute_gamma(K, f; dc=(dc1, dc2))
    @test R1.λ ≈ λ_ref rtol = 1e-10
    @test R1.Γ_dir ≈ G.Γ rtol = 1e-10
    @test abs(R1.Γ_mix) < 1e-20
    kd = dDimModeCouplingKernel(ρ, 1.0, 1.0, k, Sk, 3)
    @test R1.Δσ2_conv ≈ compute_DeltaSigma2(kd, f, hL; Fc0=compute_Fc0(K, f; dc=dc1, S0=S0_PY(η))) rtol = 1e-9
    @test only(R1.μ_conv) ≈ -0.01233449689301044 rtol = 1e-4        # python oracle, Eq. (84)
    @test only(R1.μ) ≈ -0.47719125657464895 rtol = 1e-4             # sum-rule vertex
    @test only(R1.Fc0_std) ≈ 0.00581553094173819 rtol = 1e-4
    @test only(R1.Fc0) ≈ 0.005203592955633298 rtol = 1e-4           # c̃ in m_x
    @test R1.Δσ2 ≈ 0.0011675632903066125 rtol = 2e-4
    @test R1.Δσ2_std ≈ 0.001304867713348917 rtol = 2e-4
    @test sum(R1.split) ≈ R1.Δσ2 && abs(R1.split.composition) < 1e-20
    # the one-component functions with the same sum-rule vertex
    Fc0_1(dcdn) = compute_Fc0(K, f; dc=dc1, S0=S0_PY(η), dcdn)
    @test only(R1.μ) ≈ compute_mu(kd, f, hL; dcdn=dcdn1) rtol = 1e-9
    @test R1.Δσ2 ≈ compute_DeltaSigma2(kd, f, hL; dcdn=dcdn1, Fc0=Fc0_1(dcdn1)) rtol = 1e-9
    @test R1.Δσ2_std ≈ compute_DeltaSigma2(kd, f, hL; dcdn=dcdn1, Fc0=Fc0_1(0)) rtol = 1e-9
    # σ = Cε: compute_C is the same fixed-F derivative of the long-time map, analytic in n.
    ε, δ = 1e-6, 1e-6
    dcdn = (dcf_PY(k, η + δ)[1] .- dcf_PY(k, η - δ)[1]) ./ (2δ) .* (π / 6)
    σ = compute_sigma_mixture(st1, R1.Ĥ, ρ * (1 + ε), m1(S_PY.(k, η * (1 + ε))))
    @test σ / ε ≈ compute_C(kd, f, dcdn, hL)[1] rtol = 1e-5
    # one-component compute_sbr_constants: the same constants in one call
    R0 = compute_sbr_constants(kd, f; dcdn=dcdn1, dc=(dc1, dc2), S0=S0_PY(η))
    @test R0.λ ≈ R1.λ rtol = 1e-10
    @test R0.Γ ≈ R1.Γ rtol = 1e-10
    @test all(isapprox.((R0.Δσ2, R0.Δσ2_std, R0.Δσ2_conv), (R1.Δσ2, R1.Δσ2_std, R1.Δσ2_conv); rtol=1e-9))
    @test R0.C ≈ σ / ε rtol = 1e-5

    # T6: 4th-order differences vs spline for A′, A″.
    st1s = MixtureState(k, [1.0], ρ, m1(Sk), m1(F); dc=(m1(dc1), m1(dc2)), Aderiv=:spline)
    @test compute_sbr_constants(st1s; S0=S01, dcdn=[m1(dcdn1)]).Γ ≈ R1.Γ rtol = 2e-2

    # --- T5: artificial labelling, F from the package's mixture solver ----------------
    mixture_plateau(xs, ρ, S) = begin
        Ms = length(xs)
        kern = MultiComponentModeCouplingKernel(ρ .* xs, 1.0, ones(Ms), k, [SM{Ms,Ms}(Symmetric(s)) for s in S])
        γ = [SM{Ms,Ms}(k[i]^2 * Diagonal(xs) * inv(S[i])) for i in 1:Nk]
        get_F(solve_steady_state(γ, [SM{Ms,Ms}(Symmetric(s)) for s in S], kern; tolerance=1e-12), 1, :)
    end
    for Ms in (2, 3)
        xs = collect(1.0:Ms) ./ sum(1:Ms)
        J  = ones(Ms, Ms)
        SL = [Matrix(Diagonal(xs)) .+ (xs * xs') .* (Sk[i] - 1) for i in 1:Nk]
        stL = MixtureState(k, xs, ρ, SL, mixture_plateau(xs, ρ, SL); dc=([a .* J for a in dc1], [a .* J for a in dc2]))
        @test maximum(i -> maximum(abs, MB.sbr_plateau_map(stL)[i] .- stL.F[i]), 1:Nk) < 1e-10   # T2
        # identical particles: c_αβ = c(n) for every pair, so ∂c/∂n_γ = dc/dn for every γ
        RL = compute_sbr_constants(stL; S0=inv(Diagonal(1 ./ xs) - (1 - 1 / S0_PY(η)) .* J), dcdn=fill([a .* J for a in dcdn1], Ms))
        @test RL.λ ≈ R1.λ rtol = 1e-7
        @test RL.Γ ≈ R1.Γ rtol = 1e-7
        @test RL.Δσ2 ≈ R1.Δσ2 rtol = 1e-6
        @test RL.Δσ2_std ≈ R1.Δσ2_std rtol = 1e-6
        @test all(m -> m ≈ only(R1.μ), RL.μ)                       # T8: μ_γ the same for every γ
        @test abs(RL.split.composition) < 1e-12 * R1.Δσ2
        @test maximum(norm, RL.Φ) < 1e-12
    end

    # --- Genuinely distinct species: the Γ_mix path (c_αβ(k) = s³ c_PY(s k), s = (σ_α+σ_β)/2,
    # a stand-in closure that only makes the species distinct).
    # η = (π/6)Σ_γ n_γ σ_γ³, so ∂c_αβ/∂n_γ = s³ ∂_η c_PY(s k) (π/6) σ_γ³.
    xs, ηb = [0.5, 0.5], 0.53
    function binary(δ)
        σd = [1.0, 1.0 + δ]
        ρb = 6ηb / π / dot(xs, σd .^ 3)
        s  = [(a + b) / 2 for a in σd, b in σd]
        cb = [[s[a, b]^3 * c_PY(s[a, b] * kk, ηb) for a in 1:2, b in 1:2] for kk in k]
        dη = [[s[a, b]^3 * (c_PY(s[a, b] * kk, ηb * (1 + dn)) - c_PY(s[a, b] * kk, ηb * (1 - dn))) / (2ηb * dn)
               for a in 1:2, b in 1:2] for kk in k]
        Sb = [inv(Diagonal(1 ./ xs) - ρb * c) for c in cb]
        st = MixtureState(k, xs, ρb, Sb, mixture_plateau(xs, ρb, Sb))
        return st, compute_sbr_constants(st; dcdn=[[π / 6 * σd[γ]^3 .* d for d in dη] for γ in 1:2])
    end
    stb, Rb = binary(0.2)
    @test maximum(i -> maximum(abs, MB.sbr_plateau_map(stb)[i] .- stb.F[i]), 1:Nk) < 1e-10   # T2
    @test Rb.gmres.solved
    @test Rb.E0adj ≈ Rb.E0 rtol = 1e-10
    @test maximum(norm, Rb.Φ) > 1e-3 && abs(Rb.Γ_mix) > 1e-4
    @test maximum(P -> norm(P + P'), Rb.Ψ) < 1e-14 && maximum(h -> norm(h - h'), Rb.H) < 1e-14
    Y01Ψ = MB.sbr_Y01(stb, Rb.Ψ)
    @test maximum(i -> norm(Rb.Ψ[i] - stb.A[i] * Y01Ψ[i] * stb.A[i] - Rb.Φ[i]), 1:Nk) < 1e-10 * maximum(norm, Rb.Φ)

    # T8: the three-part split is exact, and the composition part vanishes like δ².
    @test sum(Rb.split) ≈ Rb.Δσ2
    # (ratio 5.24, 4.24, 4.04 for δ = 0.1/0.05, 0.04/0.02, 0.02/0.01)
    @test binary(0.02)[2].split.composition / binary(0.01)[2].split.composition ≈ 4 rtol = 0.03
end
