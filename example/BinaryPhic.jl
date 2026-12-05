#
# MCT critical packing fraction φc of a binary PY hard-sphere mixture against the number fraction
# x_b of big particles, at fixed size ratio δ = d_small/d_big. Pipeline in MixturePY.jl.
#
#   julia -t 4 example/BinaryPhic.jl 0.5 200     # δ, Nk (k_max = 0.4 Nk big diameters)
#
# The grid is in big diameters, so the small particles see Δk d_s = 0.4δ and k_max d_s = 0.4 Nk δ.
# Both one-component ends (x_b = 0, 1) give the same φc only if both species are resolved: at δ = 0.5,
# Nk = 200 gives the small particles the standard grid (k_max d_s = 40); Nk = 100 shifts the x_b = 0
# end from 0.5159 to 0.5214.
#
include("MixturePY.jl")
using CairoMakie

δ   = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.5
Nk  = length(ARGS) ≥ 2 ? parse(Int, ARGS[2]) : 200
xbs = [0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0]
grid = (; Nk, kmax=0.4Nk)

φcs = map(xbs) do xb
    m = xb == 0 ? mixture([δ], [1.0]; grid...) : xb == 1 ? mixture([1.0], [1.0]; grid...) :
        mixture([1.0, δ], [xb, 1 - xb]; grid...)
    t = @elapsed φc = first(critical_packing(m; φg=0.57, rtol=1e-4, fit=false, verbose=false))   # 4 decimals
    println("x_b = $xb  φc = $φc  ($(round(t, digits=1)) s)"); flush(stdout)
    φc
end

x̂ss = @. (1 - xbs) * δ^3 / (xbs + (1 - xbs) * δ^3)  # small particles' share of the packing fraction
out = joinpath(@__DIR__, "phic_binary_delta$(δ)_Nk$(Nk)")
open(out * ".csv", "w") do io
    println(io, "x_b,xhat_s,phi_c")
    foreach((a, h, b) -> println(io, a, ",", h, ",", b), xbs, x̂ss, φcs)
end
fig = Figure(size=(900, 380))
Label(fig[0, 1:2], "Binary PY hard spheres, δ = $δ (MCT, Nk = $Nk, k_max = $(grid.kmax) d_big)"; font=:bold)
ax1 = Axis(fig[1, 1]; xlabel="number fraction of big particles  x_b", ylabel="φ_c")
ax2 = Axis(fig[1, 2]; xlabel="small particles' share of φ:  x̂_s = (1-x_b)δ³/(x_b + (1-x_b)δ³)", ylabel="φ_c")
scatterlines!(ax1, collect(xbs), φcs)
scatterlines!(ax2, x̂ss, φcs)
save(out * ".png", fig)
println("wrote $out.png and $out.csv")
