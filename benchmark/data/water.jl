# Water Formation Experiment
using CRNSynthesizer, Optimization, OptimizationOptimJL, OrdinaryDiffEqTsit5, ForwardDiff
using Random: AbstractRNG
using StableRNGs: StableRNG

function water_problem(;
        selected_known_indices = 1:3, selected_expected_indices = 1:3,
        rng::AbstractRNG = StableRNG(1)
)
    # All possible molecules
    all_molecules = [
        from_SMILES("[H]-[H]"), from_SMILES("[O]=[O]"), from_SMILES("[H]-[O]-[H]")
    ]
    H₂, O₂, H₂O = all_molecules

    # 2H₂ + O₂ --> 2H₂O, k = 0.2
    goal_network = CRNSynthesizer.ReactionNetwork([
        CRNSynthesizer.Reaction(nothing, [(2, H₂), (1, O₂)], [(2, H₂O)])
    ])

    # Simulate the goal network and add normal noise with standard deviation 0.1 to every sample
    u0 = Dict(H₂ => 4.0, O₂ => 2.0, H₂O => 0.0)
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
