#
# SBR constants (λ, Γ = Γ_dir + Γ_mix, Δσ², C) of a binary Percus–Yevick hard-sphere mixture.
# Size ratio δ = d_small/d_big ≤ 1, number fraction of small particles x_s; lengths in units of
# the big diameter. Pipeline in MixturePY.jl.
#
#   julia -t 4 example/BinaryPY.jl 0.8 0.5     # δ = 0.8, x_s = 0.5
#
include("MixturePY.jl")

binary(δ, x_s; kw...) = mixture([1.0, δ], [1 - x_s, x_s]; kw...)

if abspath(PROGRAM_FILE) == (@__FILE__)
    δ, x_s = length(ARGS) == 2 ? parse.(Float64, ARGS) : (0.8, 0.5)
    @assert 0 < δ <= 1 && 0 < x_s < 1
    # shortcut: the grid (Nk = 100, k_max = 40 big diameters) resolves the small particles only to
    # k_max d_s = 40δ; for δ ≲ 0.5 pass e.g. binary(δ, x_s; Nk=200, kmax=80).
    sbr_constants_PY(binary(δ, x_s); unit="big diameter")
end
