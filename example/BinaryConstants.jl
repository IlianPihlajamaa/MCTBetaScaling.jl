#
# SBR constants of a binary PY hard-sphere mixture (size ratio δ = d_small/d_big) at the given number
# fractions x_b of big particles, on Nk points with k_max = 0.4 Nk big diameters. Each point appends a
# row to example/results/sbr_binary_delta<δ>_Nk<Nk>.csv, so several processes can share a scan. Pipeline in MixturePY.jl.
#
#   julia -t 2 example/BinaryConstants.jl 0.5 200 0.0 0.05 0.1   # δ, Nk, x_b values
#   julia example/BinaryConstants.jl plot 0.5 200                 # plot the CSV
#
include("MixturePY.jl")

const COLS = (:λ, :Γ, :Γ_dir, :Γ_mix, :Δσ2, :Δσ2_std, :Δσ2_conv, :Δσ2_density, :Δσ2_cross, :Δσ2_composition, :μbar, :C)
csvpath(δ, Nk) = joinpath(mkpath(joinpath(@__DIR__, "results")), "sbr_binary_delta$(δ)_Nk$(Nk).csv")
x̂s(xb, δ) = (1 - xb) * δ^3 / (xb + (1 - xb) * δ^3)   # small particles' share of the packing fraction

function run_points(δ, Nk, xbs)
    path = csvpath(δ, Nk)
    isfile(path) || open(io -> println(io, join(("x_b", "xhat_s", "phi_c", "n_c", COLS...), ",")), path, "w")
    for xb in xbs
        D, x = xb == 0 ? ([δ], [1.0]) : xb == 1 ? ([1.0], [1.0]) : ([1.0, δ], [xb, 1 - xb])
        R = sbr_constants_PY(mixture(D, x; Nk, kmax=0.4Nk); φg=0.57, unit="big diameter")
        open(io -> println(io, join((xb, x̂s(xb, δ), R.φc, R.n_c, (R[c] for c in COLS)...), ",")), path, "a")
    end
end

function plot_csv(δ, Nk)
    lines_ = readlines(csvpath(δ, Nk))
    head = Symbol.(split(lines_[1], ","))
    rows = sort([parse.(Float64, split(l, ",")) for l in lines_[2:end]]; by=r -> r[2])
    col(s) = [r[findfirst(==(s), head)] for r in rows]
    xs = col(:xhat_s)
    fig = Figure(size=(1000, 620))
    Label(fig[0, 1:3], "Binary PY hard spheres, δ = $δ (MCT, Nk = $Nk, k_max = $(0.4Nk) d_big; lengths in d_big)"; font=:bold)
    for (j, (s, lab)) in enumerate(((:phi_c, "φ_c"), (:λ, "λ"), (:C, "C"), (:Γ, "Γ"), (:Γ_mix, "Γ_mix"), (:Δσ2, "Δσ²")))
        ax = Axis(fig[(j - 1) ÷ 3 + 1, (j - 1) % 3 + 1]; xlabel="small particles' share of φ  x̂_s", ylabel=lab)
        scatterlines!(ax, xs, col(s))
    end
    save(replace(csvpath(δ, Nk), ".csv" => ".png"), fig)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if ARGS[1] == "plot"
        @eval using CairoMakie                   # only for plotting: slow to load
        Base.invokelatest(plot_csv, parse(Float64, ARGS[2]), parse(Int, ARGS[3]))
    else
        run_points(parse(Float64, ARGS[1]), parse(Int, ARGS[2]), parse.(Float64, ARGS[3:end]))
    end
end
