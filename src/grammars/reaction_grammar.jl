# `Ordered` constraint on two consecutive list elements: outer{a, inner{b, c}} with a <= b
function ordered_pair(outer::Int, inner::Int)
    return Ordered(
        RuleNode(outer, [VarNode(:a), RuleNode(inner, [VarNode(:b), VarNode(:c)])]), [:a, :b])
end

function reaction_grammar_rules(; add_required_rule::Bool = false)
    grammar = @csgrammar begin
        reaction = Reaction(molecule_list, molecule_list)
        molecule_list = vcat([molecule], molecule_list)
        molecule_list = Vector{Molecule}()
    end

    if add_required_rule
        add_rule!(grammar, :(molecule_list = vcat([required_molecule], molecule_list)))
    end

    return grammar
end

function add_reaction_constraints!(
        grammar::AbstractGrammar;
        settings::SynthesizerSettings = SynthesizerSettings(),
        complete_grammar::Bool = true
)
    reaction = findfirst(==(:(Reaction(molecule_list, molecule_list))), grammar.rules)
    cons = findfirst(==(:(vcat([molecule], molecule_list))), grammar.rules)
    empty = findfirst(==(:(Vector{Molecule}())), grammar.rules)

    # Makes sure that there is at least one molecule in the reaction
    addconstraint!(grammar, Forbidden(RuleNode(reaction, [RuleNode(empty), VarNode(:c)])))
    addconstraint!(grammar, Forbidden(RuleNode(reaction, [VarNode(:c), RuleNode(empty)])))

    # Forbids reactions to be the same on both sides
    addconstraint!(grammar, Forbidden(RuleNode(reaction, [VarNode(:a), VarNode(:a)])))

    # Makes the molecule list ordered to break symmetries
    if !(
        haskey(settings.options, :disable_ordered_molecule_list) &&
        settings.options[:disable_ordered_molecule_list]
    )
        addconstraint!(grammar, ordered_pair(cons, cons))

        # Without required molecules the required rule is forbidden (see `network_grammar`)
        if haskey(grammar.bytype, :required_molecule)
            required = findfirst(==(:(vcat([required_molecule], molecule_list))), grammar.rules)
            # Makes sure that the required molecule is always at the front of the list
            addconstraint!(grammar, ordered_pair(required, required))
            addconstraint!(grammar, ordered_pair(cons, required))
            addconstraint!(grammar, ordered_pair(required, cons))
        end
    end

    # Make sure the reactions are atom balanced
    if !(
        haskey(settings.options, :disable_balanced_reaction) &&
        settings.options[:disable_balanced_reaction]
    )
        addconstraint!(grammar, BalancedReaction(; complete_grammar = complete_grammar))
    end

    return grammar
end

function partial_reaction_grammar(partial_reaction::Reaction)
    inputs = Vector{Molecule}()
    for (count, mol) in partial_reaction.inputs
        for _ in 1:count
            push!(inputs, mol)
        end
    end
    outputs = Vector{Molecule}()
    for (count, mol) in partial_reaction.outputs
        for _ in 1:count
            push!(outputs, mol)
        end
    end

    grammar = @csgrammar begin
        reaction = Reaction(vcat(molecule_list, input_molecules), vcat(molecule_list, output_molecules))
    end
    grammar = add_rule!(grammar, :(input_molecules = $inputs))
    grammar = add_rule!(grammar, :(output_molecules = $outputs))

    return grammar
end

function reaction_grammar(
        molecules::Vector{Molecule}; settings::SynthesizerSettings = SynthesizerSettings(),
        partial_reaction::Union{Nothing, Reaction} = nothing
)
    grammar = reaction_grammar_rules()

    for molecule in molecules
        add_rule!(grammar, :(molecule = $molecule))
    end
    # Add constraints before the merge below, which remaps these constraints' rule indices
    add_reaction_constraints!(grammar; settings = settings, complete_grammar = false)

    if !isnothing(partial_reaction)
        new_grammar = partial_reaction_grammar(partial_reaction)
        merge_grammars!(new_grammar, grammar)
        grammar = new_grammar

        # Add Forbidden constraints for empty input/output boundary cases after merging
        rule_expr = :(Reaction(vcat(molecule_list, input_molecules), vcat(molecule_list, output_molecules)))
        idx = findfirst(r -> r == rule_expr, grammar.rules)
        empty_list_idx = findfirst(r -> r == :(Vector{Molecule}()), grammar.rules)
        if !isnothing(idx)
            if !isnothing(empty_list_idx)
                if isempty(partial_reaction.inputs)
                    addconstraint!(grammar,
                        Forbidden(RuleNode(
                            idx, [RuleNode(empty_list_idx), VarNode(:a),
                                VarNode(:b), VarNode(:c)])))
                end
                if isempty(partial_reaction.outputs)
                    addconstraint!(grammar,
                        Forbidden(RuleNode(
                            idx, [VarNode(:a), VarNode(:b),
                                RuleNode(empty_list_idx), VarNode(:c)])))
                end
            end
        end
    end

    return grammar
end

function reaction_grammar(
        atoms::Vector{String}; settings::SynthesizerSettings = SynthesizerSettings()
)
    grammar = reaction_grammar_rules()
    merge_grammars!(grammar, SMILES_grammar(atoms; settings = settings))
    add_reaction_constraints!(grammar; settings = settings, complete_grammar = true)

    return grammar
end
