#
# SBR constants (λ, Γ = Γ_dir + Γ_mix, Δσ², C) of an additive hard-sphere mixture in the Percus–Yevick
# approximation, at its MCT critical packing fraction. Shared by BerthierPoly.jl and BinaryPY.jl.
# Statics: Baxter's exact PY solution (OrnsteinZernike.jl); constants:
# MCTBetaScaling.compute_sbr_constants (sbr_constants_handoff/docs/SPEC.md).
#
import Pkg
Pkg.activate(@__DIR__)
using LinearAlgebra, OrnsteinZernike, ModeCouplingTheory, MCTBetaScaling
const MB = MCTBetaScaling
@assert OrnsteinZernike.solve_3dPYMC_exact([6 * 0.5 / π], [1.0], 3.0)[1][1] ≈ c_PY(3.0, 0.5)

# A mixture: diameters D, number fractions x, midpoint grid of Nk points up to kmax.
mixture(D, x; Nk=100, kmax=40.0) = (; D=float.(D), x=float.(x) ./ sum(x), k=collect(kmax / Nk .* ((1:Nk) .- 0.5)))

density(m, φ) = φ / (π / 6 * dot(m.x, m.D .^ 3))
cPYρ(m, ρ, q) = OrnsteinZernike.solve_3dPYMC_exact(ρ, m.D, q)[1]          # c_αβ(q), Baxter
cPY(m, n, q)  = cPYρ(m, n .* m.x, q)

function statics(m, φ)
    (; x, k) = m
    Nk, M = length(k), length(x)
    n  = density(m, φ)
    c  = [cPY(m, n, q) for q in k]
    h  = 1e-2                                     # 4th-order differences of the analytic c(k)
    cs = [[cPY(m, n, q + s * h) for q in k] for s in (-2, -1, 1, 2)]
    c1 = [(cs[1][i] - 8cs[2][i] + 8cs[3][i] - cs[4][i]) / (12h) for i in 1:Nk]
    c2 = [(-cs[1][i] + 16cs[2][i] - 30c[i] + 16cs[3][i] - cs[4][i]) / (12h^2) for i in 1:Nk]
    S  = [inv(Diagonal(1 ./ x) - n * ci) for ci in c]
    qs = (0.01, 0.02, 0.03)                       # c(0): quadratic in q² through small q
    V  = [q^(2j) for q in qs, j in 0:2]
    c0 = [(V \ [cPY(m, n, q)[a, b] for q in qs])[1] for a in 1:M, b in 1:M]
    d  = 1e-5                                     # ∂c/∂n_γ at fixed other partial densities (SPEC §1)
    dcdn = map(1:M) do γ
        ρp = n .* x; ρm = copy(ρp); ρp[γ] *= 1 + d; ρm[γ] *= 1 - d
        [(cPYρ(m, ρp, q) - cPYρ(m, ρm, q)) / (2n * x[γ] * d) for q in k]
    end
    return (; φ, n, S, dc=(c1, c2), S0=inv(Diagonal(1 ./ x) - n * c0), dcdn)
end

# --- plateau: Newton on F = S - (S⁻¹ + 𝓕[F,F])⁻¹, exact Jacobian applied matrix-free (GMRES) --
function plateau(m, sta, F; tol=1e-10, maxit=60)
    Nk, M = length(m.k), length(m.x)
    rprev = Inf
    for it in 1:maxit
        st = MixtureState(m.k, m.x, sta.n, sta.S, F; dc=sta.dc)
        Y  = MB.sbr_Y0(st, st.F)
        Ã  = [inv(inv(st.S[i]) + Y[i] / 2) for i in 1:Nk]   # = S - F only at the fixed point
        r  = [st.F[i] - (st.S[i] - Ã[i]) for i in 1:Nk]
        rn = maximum(norm, r)
        rn < tol && return st
        it > 3 && rn > 0.9rprev && return nothing  # Newton stalls: no glass solution (liquid side of the fold)
        rprev = rn
        op(v) = v .- MB._pack([Ã[i] * Z * Ã[i] for (i, Z) in enumerate(MB.sbr_Y0(st, MB._unpack(v, M)))])   # exact Jacobian
        δ, _ = MB.Krylov.gmres(MB._LinOp(op, Nk * M^2), MB._pack(r); atol=0.0, rtol=1e-8, itmax=300)
        F = st.F .- MB._unpack(δ, M)
        (any(f -> !all(isfinite, f), F) || maximum(norm, F) < 1e-6) && return nothing
    end
    return nothing
end
E0(st) = first(MB._dominant(X -> MB.sbr_C0(st, X), st.F; tol=1e-10))

# Glass plateau at φ from the package's Picard solver (far from the transition it converges fast).
function picard_plateau(m, φ)
    (; x, k) = m
    M    = length(x)
    sta  = statics(m, φ)
    SM   = ModeCouplingTheory.SMatrix{M,M,Float64}
    kern = ModeCouplingTheory.MultiComponentModeCouplingKernel(sta.n .* x, 1.0, ones(M), k, [SM(s) for s in sta.S])
    γ    = [SM(q^2 * Diagonal(x) * inv(s)) for (q, s) in zip(k, sta.S)]
    sol  = solve_steady_state(γ, [SM(s) for s in sta.S], kern; tolerance=1e-8)
    return plateau(m, sta, [Matrix(f) for f in get_F(sol, 1, :)])
end

"""
    critical_packing(m; φg=0.60, rtol=1e-7, fit=true, verbose=true) -> (φc, at)

Walk down from the glass state at `φg` in steps of 0.01, bisect to relative width `rtol`, then fit
the fold of 1 - E0 on seven glass states just above. `at(φ)` returns the glass plateau at φ
(continued from the nearest glass state above) or `nothing` on the liquid side. `fit=false` skips
the fold fit and returns the middle of the bisection bracket.
"""
function critical_packing(m; φg=0.60, rtol=1e-7, fit=true, verbose=true)
    st = picard_plateau(m, φg)
    st === nothing && error("φ = $φg is not in the glass; start higher (φg keyword)")
    glass = Dict(φg => st)                        # φ => plateau, glass states only
    function at(φ)
        φd = minimum(filter(>(φ), collect(keys(glass))))
        t  = @elapsed st = plateau(m, statics(m, φ), glass[φd].F)
        st === nothing || (glass[φ] = st)
        verbose && (println("  φ = $φ  ", st === nothing ? "liquid" : "glass", "  ($(round(t, digits=1)) s)"); flush(stdout))
        return st
    end
    φhi, φlo = φg, φg - 0.01
    while at(φlo) !== nothing
        φhi, φlo = φlo, φlo - 0.01
    end
    while (φhi - φlo) > rtol * φhi
        φm = (φhi + φlo) / 2
        at(φm) === nothing ? (φlo = φm) : (φhi = φm)
    end
    fit || return (φhi + φlo) / 2, at
    φfit = sort([φhi * (1 + 1e3rtol / 2^j) for j in 0:6]; rev=true)
    φc, _ = MB._fold_fit(φfit, 1 .- [E0(at(φ)) for φ in φfit])
    verbose && println("bisection: φc ∈ [$φlo, $φhi];  fold fit: φc = $φc, n_c = $(density(m, φc))")
    return φc, at
end

"""
    sbr_constants_PY(m; φg=0.60, εs=[1e-3, …, 1e-6], unit="mean diameter") -> NamedTuple

Constants at φc(1 + ε) ([`critical_packing`](@ref)), extrapolated to ε → 0 in powers of √ε.
"""
function sbr_constants_PY(m; φg=0.60, εs=[1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6], unit="mean diameter")
    (; x, k) = m
    println("D = ", round.(m.D, digits=5), ",  x = ", round.(x, digits=5)); flush(stdout)
    φc, at = critical_packing(m; φg)

    # --- constants along φ = φc(1 + ε), extrapolated to ε → 0 in powers of √ε ---------------
    rows = []
    for ε in sort(εs; rev=true)
        φ   = φc * (1 + ε)
        st  = at(φ)
        sta = statics(m, φ)
        R   = compute_sbr_constants(st; sta.S0, sta.dcdn)
        δn  = 1e-6
        σ   = compute_sigma_mixture(st, R.Ĥ, sta.n * (1 + δn), statics(m, φ * (1 + δn)).S)
        row = (; ε, R.E0, R.λ, R.Γ, R.Γ_dir, R.Γ_mix, R.Δσ2, R.Δσ2_std, R.Δσ2_conv,
               Δσ2_density=R.split.density, Δσ2_cross=R.split.cross, Δσ2_composition=R.split.composition,
               μbar=dot(x, R.μ), C=σ / δn, R.gmres.solved)
        println(row); flush(stdout)
        push!(rows, row)
    end
    e = first.(rows)
    crit(s) = ([ones(length(e)) sqrt.(e) e e .^ 1.5] \ [getfield(r, s) for r in rows])[1]
    keys_ = (:λ, :Γ, :Γ_dir, :Γ_mix, :Δσ2, :Δσ2_std, :Δσ2_conv, :Δσ2_density, :Δσ2_cross, :Δσ2_composition, :μbar, :C)
    res = (; φc, n_c=density(m, φc), NamedTuple{keys_}(crit.(keys_))...)
    println("\nCritical point (M = $(length(x)), Nk = $(length(k)), k_max = $(round(k[end] + (k[2] - k[1]) / 2, digits=6)), lengths in units of the $unit):")
    foreach(s -> println("  ", rpad(s, 16), " = ", res[s]), keys(res))
    return res
end
