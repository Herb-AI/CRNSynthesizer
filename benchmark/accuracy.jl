using CRNSynthesizer
# Loads CRNSynthesizer's simulator extension, which provides `score`
using Optimization, OptimizationOptimJL, OrdinaryDiffEqTsit5, ForwardDiff
# `safe_score` turns errors into Inf, so fail loudly if the extension is missing
@assert !isnothing(Base.get_extension(CRNSynthesizer, :CRNSynthesizerSimulationExt))
using DataStructures

include("data/estherification.jl")
include("data/water.jl")
include("data/methane.jl")
include("data/ethylene.jl")

function safe_score(network, problem)
    try
        return score(network, problem)
    catch
        return Inf
    end
end

function rank_networks(networks, problem, network_goal)
    if !(network_goal in networks)
        println("\033[31mTarget network not found in the synthesized networks.\033[0m")
        # println(networks)
        return nothing
    end

    # Each fit builds its own integrators and touches no Python, so networks are scored across
    # threads: start Julia with `--threads=auto` to use them.
    networks = collect(networks)
    scores = Vector{Float64}(undef, length(networks))
    Threads.@threads for i in eachindex(networks)
        scores[i] = safe_score(networks[i], problem)
    end
    network_scores = OrderedDict(zip(networks, scores))

    sorted_network_scores = sort(collect(network_scores); by = x -> x[2], rev = false)
    println(
        "\033[32mTarget network is in position ",
        findfirst(x -> x[1] == network_goal, sorted_network_scores),
        " out of ",
        length(networks),
        " networks synthesized.\033[0m"
    )
end

max_time = 600

# num_molecules / num_reactions must not exceed what that stage can generate, or the next stage won't execute
const PROBLEMS = [
    (
        name = "Water problem with O2 missing",
        problem = water_problem(;
            selected_known_indices = [1, 3], selected_expected_indices = [1, 3]
        ),
        num_molecules = 14,
        num_reactions = 1000,
        num_networks = 200,
        fragments = true
    ),
    (
        name = "Methane Combustion problem with O2 and CO2 missing",
        problem = methane_problem(;
            selected_known_indices = [1, 3], selected_expected_indices = [1, 3]
        ),
        num_molecules = 20,
        num_reactions = 3000,
        num_networks = 200,
        fragments = true
    ),
    (
        name = "Ethylene problem with C₂H₄O missing",
        problem = ethylene_problem(;
            selected_known_indices = [1, 3], selected_expected_indices = [1, 3]
        ),
        # Without fragments: goal C₂H₄O is molecule 132, the goal reaction is reaction 583 and the
        # goal network is network 3
        num_molecules = 132,
        num_reactions = 583,
        num_networks = 200,
        fragments = false
    ),
    (
        name = "Estherification problem with H2O, CH2O2 and CH4O missing",
        problem = estherification_problem(;
            selected_known_indices = [2, 3, 6], selected_expected_indices = [2, 3, 6]
        ),
        # Without fragments: goal molecules are 34, 6 and 22, goal reactions 98 and 144, and the
        # goal network is network 378
        num_molecules = 34,
        num_reactions = 144,
        num_networks = 400,
        fragments = false
    )
]

# @profview for (name, problem, num_molecules, num_reactions, num_networks, fragments) in PROBLEMS
for (name, problem, num_molecules, num_reactions, num_networks, fragments) in PROBLEMS
    println()
    println("-------------------------------------------------------")
    println("\033[1mBenchmarking problem: $name\033[0m")

    network_goal = problem.goal_network

    # Setup
    options = Dict{Symbol, Any}(:unique_candidates => true, :similarity_metric => :none)
    molecule_settings = SynthesizerSettings(; max_time = max_time,
        max_programs = num_molecules, max_depth = 9, options = copy(options))
    reaction_settings = SynthesizerSettings(; max_time = max_time,
        max_programs = num_reactions, max_depth = 5, options = copy(options))
    network_settings = SynthesizerSettings(; max_time = max_time,
        max_programs = num_networks, max_depth = 5, options = copy(options))

    fragment_rules = OrderedDict{Int, Vector{Expr}}()
    starting_fragments = Expr[]
    # Substructure fragments of the known molecules, skipped where `fragments = false`
    for m in (fragments ? problem.known_molecules : Molecule[])
        e, s = parse_molecule_to_fragment_rules(m.canonical_smiles)
        for (k, v) in e
            if haskey(fragment_rules, k)
                append!(fragment_rules[k], v)
                unique!(fragment_rules[k])
            else
                fragment_rules[k] = v
            end
        end
        append!(starting_fragments, s)
    end
    starting_fragments = unique(starting_fragments)

    #= DNF for every problem Pipelines without molecule step are not feasible based on Wijers conclusions
    # Pipeline: Problem -> Networks
    elapsed_time = @elapsed networks = synthesize_networks(problem, network_settings)
    println(
        "[Problem → Networks] Found ",
        length(networks),
        " networks in ",
        elapsed_time,
        " seconds."
    )
    rank_networks(networks, problem, network_goal) =#

    #=
    # Pipeline: Problem -> Molecules -> Networks
    elapsed_time = @elapsed (networks,
        molecules) = synthesize_networks(
        problem, molecule_settings, network_settings;
        initial_molecules_count = num_molecules,
        fragment_rules = fragment_rules,
        starting_fragments = starting_fragments
    )
    println(
        "[Problem → Molecules → Networks] Found ",
        length(networks),
        " networks in ",
        elapsed_time,
        " seconds."
    )
    rank_networks(networks, problem, network_goal) =#

    #= Pipeline: Problem -> Reactions -> Networks
    elapsed_time = @elapsed (networks,
        reactions) = synthesize_networks_2(
        problem, reaction_settings, network_settings; initial_reactions_count = num_reactions
    )
    println(
        "[Problem → Reactions → Networks] Found ",
        length(networks),
        " networks in ",
        elapsed_time,
        " seconds."
    )
    rank_networks(networks, problem, network_goal) =#

    # Pipeline: Problem -> Molecules -> Reactions -> Networks
    elapsed_time = @elapsed (networks,
        reactions,
        molecules) = synthesize_networks(
        problem,
        molecule_settings,
        reaction_settings,
        network_settings;
        initial_molecules_count = num_molecules,
        initial_reactions_count = num_reactions,
        fragment_rules = fragment_rules,
        starting_fragments = starting_fragments
    )
    println(
        "[Problem → Molecules → Reactions → Networks] Found ",
        length(networks),
        " networks in ",
        elapsed_time,
        " seconds."
    )
    rank_networks(networks, problem, network_goal)
end
