# Estherification Reaction Experiment
using CRNSynthesizer, Optimization, OptimizationOptimJL, OrdinaryDiffEqTsit5, ForwardDiff
using Random: AbstractRNG
using StableRNGs: StableRNG

function estherification_problem(;
        selected_known_indices = 1:6, selected_expected_indices = 1:6,
        rng::AbstractRNG = StableRNG(4)
)
    # All possible molecules
    all_molecules = [
        from_SMILES("[H]-[C](=[O])-[O]-[H]"),
        from_SMILES("[C](-[C](-[H])(-[H])-[O]-[H])(-[H])(-[H])-[H]"),
        from_SMILES("[H]-[C](=[O])-[O]-[C](-[H])(-[H])-[C](-[H])(-[H])-[H]"),
        from_SMILES("[H]-[O]-[H]"),
        from_SMILES("[C](-[H])(-[H])(-[H])-[O]-[H]"),
        from_SMILES("[C](-[H])(=[O])-[O]-[C](-[H])(-[H])-[H]")
    ]
    CH₂O₂, C₂H₆O, C₃H₆O₂, H₂O, CH₄O, C₂H₄O₂ = all_molecules

    # CH₂O₂ + C₂H₆O --> C₃H₆O₂ + H₂O, k = 0.2
    # C₃H₆O₂ + CH₄O --> C₂H₄O₂ + C₂H₆O, k = 0.1
    goal_network = CRNSynthesizer.ReactionNetwork([
        CRNSynthesizer.Reaction(nothing, [(1, CH₂O₂), (1, C₂H₆O)], [(1, C₃H₆O₂), (1, H₂O)]),
        CRNSynthesizer.Reaction(nothing, [(1, C₃H₆O₂), (1, CH₄O)], [
            (1, C₂H₄O₂), (1, C₂H₆O)])
    ])

    # Simulate the goal network and add normal noise with standard deviation 0.1 to every sample
    u0 = Dict(
        CH₂O₂ => 2.0, C₂H₆O => 1.0, C₃H₆O₂ => 0.0, H₂O => 0.0, CH₄O => 2.0, C₂H₄O₂ => 0.0)
    time_data, profiles = simulate(goal_network, u0, [0.2, 0.1], (0.0, 10.0); saveat = 1.0)
    all_expected = [profiles[m] .+ 0.1 .* randn(rng, length(time_data))
                    for m in all_molecules]

    # Define the known molecules based on selected indices
    known_molecules = all_molecules[selected_known_indices]
    goal_molecules = Vector{Molecule}()
    for i in eachindex(all_molecules)
        if !(i in selected_known_indices)
            push!(goal_molecules, all_molecules[i])
        end
    end

    atom_valences = get_valences_from_molecules(all_molecules)

    # Build expected profiles dictionary
    expected_profiles = Dict{Molecule, Vector{Float64}}()
    for (i, idx) in enumerate(selected_expected_indices)
        if idx in selected_known_indices
            # Find position of this molecule in known_molecules
            known_idx = findfirst(j -> j == idx, selected_known_indices)
            expected_profiles[known_molecules[known_idx]] = all_expected[idx]
        end
    end

    # Define the problem
    problem = ProblemDefinition(
        atom_valences,
        known_molecules,
        goal_molecules,
        goal_network;
        expected_profiles = expected_profiles,
        time_data = time_data
    )

    return problem
end
