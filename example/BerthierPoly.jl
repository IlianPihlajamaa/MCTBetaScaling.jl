#
# SBR constants (λ, Γ = Γ_dir + Γ_mix, Δσ², C) of the polydisperse mixture of Berthier et al.
# (P(D) = A/D³, D_max/D_min = 2.219, mean diameter 1), with the interaction replaced by additive
# hard spheres in the Percus–Yevick approximation (non-additivity ζ ignored).
# The distribution is quantised into NS equiprobable bins, each represented by its centre of mass.
# Pipeline in MixturePY.jl.
#
include("MixturePY.jl")

# --- diameters ---------------------------------------------------------------------------
const NS   = 10
const Dmax = (2.219 + 1) / 2                     # D_min = D_max/(2D_max - 1), D_max/D_min = 2.219
const Dmin = Dmax / (2Dmax - 1)
const Anrm = Dmin * Dmax / (Dmax - Dmin)
Dinv(F) = 1 / sqrt(1 / Dmin^2 - 2F / Anrm)       # inverse of the CDF (A/2)(1/D_min² - 1/D²)
const edges = Dinv.((0:NS) ./ NS)
const D = [NS * Anrm * (1 / edges[j] - 1 / edges[j+1]) for j in 1:NS]   # bin centres of mass
const x = fill(1.0 / NS, NS)
@assert edges[end] ≈ Dmax && sum(x .* D) ≈ 1

abspath(PROGRAM_FILE) == (@__FILE__) && sbr_constants_PY(mixture(D, x))
