#
# Variance of the quenched fluctuations of the separation parameter,
#
# Δσ² = μ² n_c F_c(0), with
# μ = ∫dk/s_d (h₀ᴸ(k)/k^{d-1})S(k)c(k)f_c(k)(1 - f_c(k)) ,
# and F_c(0) = f_c(0) S(0) the k → 0 limit of the critical plateau (compute_Fc0),
# for Percus–Yevick hard spheres.
#
import Pkg
Pkg.activate(@__DIR__); Pkg.instantiate()
using ModeCouplingTheory, MCTBetaScaling

# --- Wavevector grid -------------------------------------------------------
Nk   = 300
kmax = 60.0
dk   = kmax / Nk
k    = dk .* (collect(1:Nk) .- 0.5)

η  = 0.51593
ρ  = 6 / π * η
Sk = S_PY.(k, η)
kernel = ModeCouplingTheory.dDimModeCouplingKernel(ρ, 1.0, 1.0, k, Sk, 3)
sol    = solve_steady_state(@.(k^2 / Sk), Sk, kernel; tolerance=1e-8)
fc     = get_F(sol, 1, :) ./ Sk

println("at η = $η:")
println("  μ                                        : ", round(compute_mu(kernel, fc); sigdigits=5))

println("  S(0): extrapolated / exact PY            : ", round(extrapolate_S0(kernel); sigdigits=6),
        " / ", round(S0_PY(η); sigdigits=6))
Fc0 = compute_Fc0(kernel, fc; dc=dcf_PY(k, η)[2], S0=S0_PY(η))
println("  f_c(0) = F_c(0)/S(0)                     : ", round(Fc0 / S0_PY(η); sigdigits=5))
println("  Δσ², spline c′ and extrapolated S(0)     : ", round(compute_DeltaSigma2(kernel, fc); sigdigits=5))
println("  Δσ², exact PY c′ and S(0)                : ", round(compute_DeltaSigma2(kernel, fc; Fc0); sigdigits=5))

# --- Critical value, ε → 0 -----------------------------------------------------
# μ is a small remainder of a sign-changing integrand, and η = 0.51593 sits ε ≈ 3.5e-5 above this grid's critical point, where μ still moves like √ε (by ~20%, so Δσ² by ~40%). So locate φc of the discrete equation, solve the plateau just above it, and fit μ and F_c(0) as Xc + a√ε + bε.

template = BipolarMCTKernel(1.0, 1.0, 1.0, k, ones(Nk), 3)
system(φ) = BipolarMCTKernel(template, 6φ / π, S_PY.(k, φ))
φc = find_critical_packing(system, 0.52).φc

εs = [1e-4, 3e-5, 1e-5, 3e-6, 1e-6]
μs = Float64[]
F0s = Float64[]
F  = nothing
for ε in εs
    K = system(φc * (1 + ε))
    global F = steady_state(K; F0 = F === nothing ? K.Sk : F)
    kd = ModeCouplingTheory.dDimModeCouplingKernel(K.ρ, 1.0, 1.0, k, K.Sk, 3)
    φ  = φc * (1 + ε)
    push!(μs, compute_mu(kd, F ./ K.Sk))
    push!(F0s, compute_Fc0(kd, F ./ K.Sk; dc=dcf_PY(k, φ)[2], S0=S0_PY(φ)))
end
crit(y) = ([ones(length(εs)) sqrt.(εs) εs] \ y)[1]
μc   = crit(μs)
F0c  = crit(F0s)
nc   = 6φc / π
Δσ²c = μc^2 * nc * F0c

println("\nε → 0 (φc = $(round(φc; digits=10))):")
for (ε, μ, F0) in zip(εs, μs, F0s)
    println("  ε = $(rpad(ε, 7))  μ = ", round(μ; sigdigits=5), "   F_c(0) = ", round(F0; sigdigits=5))
end
println("  μc                                       : ", round(μc; sigdigits=5))
println("  F_c(0) at φc                             : ", round(F0c; sigdigits=5))
println("  Δσ²c = μc² n_c F_c(0)                    : ", round(Δσ²c; sigdigits=5))
