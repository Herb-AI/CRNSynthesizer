using CRNSynthesizer, Optimization, OptimizationOptimJL, OrdinaryDiffEqTsit5, ForwardDiff
using Random: AbstractRNG
using StableRNGs: StableRNG

function ethylene_problem(;
        selected_known_indices = 1:3, selected_expected_indices = 1:3,
        rng::AbstractRNG = StableRNG(3)
)
    # All possible molecules
    all_molecules = [
        from_SMILES("[H]-[O]-[H]"),           # H₂O
        from_SMILES("[H]-[C](-[O]-1)(-[H])-[C]-1(-[H])-[H]"),       # Ethylene oxide (three-membered ring)
        from_SMILES("[H]-[O]-[C](-[H])(-[H])-[C](-[H])(-[H])-[O]-[H]")         # Ethylene glycol
    ]
    H₂O, C₂H₄O, C₂H₆O₂ = all_molecules

    # Ethylene glycol formation: H₂O + C₂H₄O --> C₂H₆O₂, k = 0.2
    goal_network = CRNSynthesizer.ReactionNetwork([
        CRNSynthesizer.Reaction(nothing, [(1, H₂O), (1, C₂H₄O)], [(1, C₂H₆O₂)])
    ])

    # Simulate the goal network and add normal noise with standard deviation 0.1 to every sample
    u0 = Dict(H₂O => 4.0, C₂H₄O => 2.0, C₂H₆O₂ => 0.0)
    time_data, profiles = simulate(goal_network, u0, [0.2], (0.0, 10.0); saveat = 1.0)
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
