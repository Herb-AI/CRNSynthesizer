# Loaded only with the simulation stack, so the synthesizer itself precompiles without it
module CRNSynthesizerSimulationExt

using CRNSynthesizer
import CRNSynthesizer: score, simulate
using Optimization, OptimizationOptimJL, OrdinaryDiffEqTsit5
using ForwardDiff: ForwardDiff
# ForwardDiff loads DiffResults anyway; naming it lets DifferentiationInterface's ForwardDiff
# extension load while this extension precompiles its workload
using DiffResults: DiffResults
using OrdinaryDiffEqTsit5.OrdinaryDiffEqCore: DEVerbosity, SciMLLogging
using DataStructures: OrderedDict
using PrecompileTools: @setup_workload, @compile_workload

"""
    MassActionRHS(reactants, net, factorial_scale)
    MassActionRHS(network::ReactionNetwork) -> (rhs, species_list)

In-place right-hand side `f(du, u, k, t)` for mass-action kinetics, built from a network's
stoichiometry as data. It follows Catalyst's rate law, including the division by the factorials
of reactant coefficients (`combinatoric_ratelaws = true`):
https://docs.sciml.ai/Catalyst/stable/api/core_api/#Catalyst.oderatelaw

Every network becomes the same type, so Julia compiles this function once per process and
every network reuses it. The Catalyst route builds a `ReactionSystem`, converts it with
`ode_model` and compiles the code that ModelingToolkit generates, for each new network.
"""
struct MassActionRHS
    reactants::Vector{Vector{Tuple{Int, Int}}} # per reaction: (species index, non zero coefficient)
    net::Vector{Vector{Tuple{Int, Int}}} # per reaction: (species, net change)
    factorial_scale::Vector{Float64} # 1/product of factorials of reactant coefficients computed once
end

function (m::MassActionRHS)(du, u, k, t)
    fill!(du, zero(eltype(du)))
    @inbounds for reaction in eachindex(m.reactants)
        rate = k[reaction] * m.factorial_scale[reaction]
        for (species, coefficient) in m.reactants[reaction]
            rate *= u[species]^coefficient
        end
        for (species, net_change) in m.net[reaction]
            du[species] += net_change * rate
        end
    end
    return nothing
end

function MassActionRHS(network::ReactionNetwork)
    index = OrderedDict{Molecule, Int}()
    idx(molecule) = get!(index, molecule, length(index) + 1) # number new molecules as they appear
    reactants = Vector{Vector{Tuple{Int, Int}}}()
    net = Vector{Vector{Tuple{Int, Int}}}()
    factorial_scale = Float64[]
    for reaction in network.reactions
        push!(reactants, [(idx(molecule), coefficient)
                          for (coefficient, molecule) in reaction.inputs])
        push!(factorial_scale, 1 / prod(factorial(c) for (c, _) in reaction.inputs))
        change = Dict{Int, Int}()
        for (coefficient, molecule) in reaction.inputs
            change[idx(molecule)] = get(change, idx(molecule), 0) - coefficient
        end
        for (coefficient, molecule) in reaction.outputs
            change[idx(molecule)] = get(change, idx(molecule), 0) + coefficient
        end
        push!(net, [(species, v) for (species, v) in change if v != 0])
    end
    return MassActionRHS(reactants, net, factorial_scale), collect(keys(index))
end

"""
    simulate(network, u0, rates, tspan; saveat) -> (t, profiles)

Mass-action simulation of `network` from the starting amounts `u0` (a molecule => amount
dictionary), with one rate per reaction in `network.reactions`
order. Returns the save times and a molecule => amounts dictionary.
"""
function simulate(network::ReactionNetwork, u0::AbstractDict, rates, tspan; saveat)
    rhs, species_list = MassActionRHS(network)
    sol = solve(ODEProblem{true}(rhs, [u0[m] for m in species_list], tspan, rates), Tsit5(); saveat)
    return sol.t, Dict(m => sol[i, :] for (i, m) in enumerate(species_list))
end

"""
    fit_network(network, problem; max_iters, chunksize) -> (optsol, fitted_prob)

Fits the network's rates and unmeasured starting amounts to the problem's data.

Using Tsit5 as the recommended non-stiff solver:
https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/#Non-Stiff-Problems

The code was optimised for speed, where the basic usage of paremeter fitting for 
ODEs based on Catalyst.jl @reaction_network is described here:
https://docs.sciml.ai/Catalyst/stable/inverse_problems/optimization_ode_param_fitting/

Returns the optimiser result and the ODE problem with the fitted values (fitted_prob) unsolved. 
`solve(fitted_prob, Tsit5())` gives the fitted curves.
"""
function fit_network(
        network::ReactionNetwork, problem::ProblemDefinition; max_iters = 10000, chunksize = 2
)
    mass_action_rhs, species_list = MassActionRHS(network)

    f = ODEFunction{true, SciMLBase.FullSpecialize}(mass_action_rhs)

    u0_dummy = fill(1.0, length(species_list))
    ps_dummy = fill(0.1, length(network.reactions))

    data = permutedims(reduce(hcat, collect(values(problem.expected_profiles)))) # measured species × time

    measured = collect(keys(problem.expected_profiles))
    idxs = [findfirst(==(m), species_list) for m in measured]

    tspan = (problem.time_data[1], problem.time_data[end])
    oprob = ODEProblem{true, SciMLBase.FullSpecialize}(f, u0_dummy, tspan, ps_dummy)

    # Measured species' starting amounts are fitted due to noise.
    # Unmeasured species are fitted only if some reaction consumes them, and a species
    # that is never consumed starts at 0.
    # The optimiser vector is [free starting concentrations; log10(rates)].
    # Fitting parameters on a logarithmic scale can be considered advantagous:
    # https://docs.sciml.ai/Catalyst/stable/inverse_problems/petab_ode_param_fitting/#petab_parameters_scales
    # https://doi.org/10.1093/bioinformatics/btz020
    consumed = unique(s for rx in mass_action_rhs.reactants for (s, _) in rx)
    free_u0 = [idxs; setdiff(consumed, idxs)]
    n_free = length(free_u0)
    function full_u0(x)
        u0 = zeros(eltype(x), length(species_list)) # x may hold ForwardDiff Dual numbers
        u0[free_u0] = x[1:n_free]
        return u0
    end
    rates(x) = exp10.(x[(n_free + 1):end])

    # Reusing integrators (reinit! instead of remake + solve) 
    # is faster than building a new integrator for every fit
    caches = Dict{DataType, Any}() # One (integrator, u0 buffer) per number type: Float64 and ForwardDiff's Dual
    function objective_function(x, _)
        cache = get!(caches, eltype(x)) do
            u0 = full_u0(x)
            integ = init(
                remake(oprob; u0, p = rates(x)), Tsit5(); saveat = problem.time_data,
                save_idxs = idxs, verbose = DEVerbosity(SciMLLogging.None()), maxiters = max_iters)
            (integ, zero(u0)) # species outside free_u0 stay at 0 in this buffer
        end
        return sse!(cache, x, free_u0, n_free, data)
    end

    # Measured species start from their first sample, clamped within the boundaries
    initial_guesses = [clamp.(data[:, 1], 1e-3, 10 - 1e-3);
                       fill(1.0, n_free - length(idxs)); log10.(ps_dummy)]

    # Fixed chunksize, capped at the parameter count (ForwardDiff errors above it): auto size
    # compiles once per parameter count resulting in a slower fit on small networks.
    n_params = length(initial_guesses)
    ad = Optimization.AutoForwardDiff(; chunksize = min(chunksize, n_params))

    optf = OptimizationFunction(objective_function, ad)
    optprob = OptimizationProblem(
        optf,
        initial_guesses;
        lb = [fill(0.0, n_free); fill(-3.0, length(ps_dummy))],
        ub = [fill(10.0, n_free); fill(1.0, length(ps_dummy))]
    )
    # BFGS approximates the inverse of the Hessian, so it is faster than Newton's method
    # https://julianlsolvers.github.io/Optim.jl/stable/algo/lbfgs/#(L-)BFGS
    optimizer = BFGS(; linesearch = Optim.LineSearches.BackTracking(; maxstep = 1.0))
    # Optimiser stops once the objective is within 1e-6 of the previous value
    # https://julianlsolvers.github.io/Optim.jl/stable/user/config/#Termination
    optsol = solve(
        optprob, optimizer; maxiters = max_iters, f_reltol = 1e-6, outer_f_reltol = 1e-6)

    return optsol, remake(oprob; u0 = full_u0(optsol.u), p = rates(optsol.u))
end

"""
    sse!(cache, x, free_u0, n_free, data) -> sum of squared errors

Simulates the network for optimiser vector `x = [free starting amounts; log10 rates]` and
returns the sum of squared differences from `data` (measured species over time), or `Inf` if the
solve fails.

# Arguments
- `cache`: `(integ, u0)`, the integrator and a buffer for starting amounts that `fit_network` built
  for `eltype(x)` (Float64 or a ForwardDiff Dual). The buffer is 0 for species not in `free_u0`.
- `x`: the optimiser's current guess.
- `free_u0`: the species (indices) whose starting amount is fitted: the measured ones, then the
  unmeasured ones that some reaction consumes.
- `n_free`: `length(free_u0)`, so the rates are `x[n_free + 1:end]`.
- `data`: the measurements, one row per measured species and one column per sample time.
"""
function sse!(cache, x, free_u0, n_free, data)
    integ, u0 = cache
    for (j, s) in enumerate(free_u0)
        u0[s] = x[j]
    end
    for i in eachindex(integ.p)
        integ.p[i] = exp10(x[n_free + i])
    end
    reinit!(integ, u0)
    solve!(integ)
    SciMLBase.successful_retcode(integ.sol) || return convert(eltype(u0), Inf)
    s = zero(eltype(u0))
    for (j, u) in enumerate(integ.sol.u), i in eachindex(u)

        s += abs2(u[i] - data[i, j])
    end
    return s
end

"""
    score(network, problem) -> AICc

Fits `network` to `problem` and returns its AICc; lower is better.
AICc is one of the available scoring functions listed in PEtab Select:
https://petab-select.readthedocs.io/en/stable/index.html

    AICc = n ln(SSR/n) + 2K + 2K(K + 1)/(n - K - 1)

- `SSR`: the fit's sum of squared errors.
- `n`: data points, sample times x measured species.
- `K`: estimated parameters: the free starting amounts, one rate per reaction, and the error
  variance σ².
- `n ln(SSR/n) + 2K`: AIC for least squares, assuming normally distributed errors with a
  constant variance (Burnham & Anderson, p. 63), with the variance estimated as `SSR/n`.
- `2K(K + 1)/(n - K - 1)`: the small-sample correction.

References:
- Burnham, K. P. & Anderson, D. R. (2002). Model Selection and Multimodel Inference, 2nd ed.,
  Springer, section 2.2 (the least-squares form, p. 63). https://doi.org/10.1007/b97636
"""
function score(network, problem)
    optsol, _ = fit_network(network, problem)
    n = length(problem.time_data) * length(problem.expected_profiles)
    K = length(optsol.u) + 1
    n - K - 1 > 0 || return Inf
    return n * log(optsol.objective / n) + 2K + 2K * (K + 1) / (n - K - 1)
end

@setup_workload begin
    a, b, c = (CRNSynthesizer.Molecule([CRNSynthesizer.Atom("H")], CRNSynthesizer.Bond[], s, UInt8[])
    for s in ("[A]", "[B]", "[C]"))
    network = ReactionNetwork([
        Reaction([(1, a), (1, b)], [(1, c)]), Reaction([(1, c)], [(2, a)])])
    @compile_workload begin
        t, profiles = simulate(
            network, Dict(a => 1.0, b => 1.0, c => 0.0), [0.5, 0.1], (0.0, 4.0);
            saveat = 1.0)
        problem = ProblemDefinition(
            OrderedDict("H" => 1), [a, c], CRNSynthesizer.Molecule[], network;
            expected_profiles = Dict(a => profiles[a], c => profiles[c]), time_data = t)
        score(network, problem)
    end
end

end
