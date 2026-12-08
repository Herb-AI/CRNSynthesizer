# Aqua and JET for the simulator extension and the benchmark scripts, which need this environment:
#   julia --project=benchmark benchmark/checks.jl
using CRNSynthesizer
using Optimization, OptimizationOptimJL, OrdinaryDiffEqTsit5, ForwardDiff
using Aqua, JET, Test

ext = Base.get_extension(CRNSynthesizer, :CRNSynthesizerSimulationExt)

@testset "Extension" begin
    Aqua.test_unbound_args(ext)
    # Implementing the parent package's stubs is not piracy
    Aqua.test_piracies(ext; treat_as_own = [
        CRNSynthesizer.score, CRNSynthesizer.simulate])
    JET.test_package(ext; target_modules = [ext])
end

# Scripts run in a module under Main, so `(Main,)` keeps the reports to the scripts' own code.
@testset "JET $script" for script in [
    "accuracy.jl", "feasibility.jl", "molecule_tractability.jl",
    "plot_combined.jl", "plot_results.jl", "search_space.jl"]
    JET.test_file(joinpath(@__DIR__, script); target_modules = (Main,), concretization_timeout = 120)
end
