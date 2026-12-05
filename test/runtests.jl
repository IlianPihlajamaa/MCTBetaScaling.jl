using Test, ModeCouplingTheory, MCTBetaScaling


for target in ["beta", "lambda", "gamma", "separation_parameter", "DeltaSigma2", "sbr_mixture", "laplacian", "stochastic"]
    @testset "$target" begin
        include("test_$target.jl")
    end
end
