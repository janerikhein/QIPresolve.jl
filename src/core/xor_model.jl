"""
    PivotIndex

Represent a pivot location in a parity row.

The stored tuple is `(parity_index, conjunction_index_or_nothing)`, where
`nothing` denotes a pure parity pivot.
"""
const PivotIndex = Tuple{Int, Union{Int, Nothing}}
"""
    PivotSlot

Represent an optional stored pivot for one parity row.
"""
const PivotSlot = Union{Nothing, PivotIndex}

"""
    ParityModel

Store the parity-system representation used during parity presolve.

# Fields
- `var_id_to_pos`: Mapping from model variable ids to parity-column positions.
- `pos_to_var_id`: Inverse mapping from parity-column positions to model
  variable ids.
- `cons`: Parity constraints in row order.
- `pivots`: Stored pivot choice for each row, or `nothing` when unpivoted.
- `infeasible`: Whether the parity system has derived infeasibility.
"""
mutable struct ParityModel <: ParityBackend
    var_id_to_pos::Dict{VarId, Int}
    pos_to_var_id::Vector{Int}
    cons::Vector{XorConstraint}
    pivots::Vector{PivotSlot}
    infeasible::Bool
end

"""
    ParityModel(var_to_pos, pos_to_var, cons)

Construct a parity model with no pivots and `infeasible == false`.
"""
function ParityModel(
    var_to_pos::Dict{VarId, Int},
    pos_to_var::Vector{Int},
    cons::Vector{XorConstraint},
)
    pivots = Vector{PivotSlot}(undef, length(cons))
    fill!(pivots, nothing)
    return ParityModel(var_to_pos, pos_to_var, cons, pivots, false)
end

"""Parity models with disjoint column sets and a lookup for propagation events."""
struct ParityBlocks
    models::Vector{ParityModel}
    owner::Dict{VarId, Int}
end

function ParityBlocks(models::Vector{ParityModel})
    owner = Dict(vid => i for (i, model) in pairs(models) for vid in model.pos_to_var_id)
    return ParityBlocks(models, owner)
end

"""
    cleanup!(model)

Remove empty rows from `model` and detect empty contradictory rows.

# Returns
- The mutated `model`.

# Side Effects
- Deletes zero rows, deletes their pivot slots, and may set
  `model.infeasible = true`.
"""
function cleanup!(model::ParityModel)
    for i in length(model.cons):-1:1
        con = ensure_updated!(model.cons[i])
        constraint_nnz(con) == 0 || continue

        if con.rhs
            model.infeasible = true
        end
        deleteat!(model.cons, i)
        deleteat!(model.pivots, i)
    end

    return model
end

"""
    ensure_updated!(con)

Refresh cached metadata for `con` when needed.

# Returns
- The updated `con`.
"""
function ensure_updated!(con::XorConstraint)
    con.meta.requires_update && update!(con)
    return con
end

"""
    constraint_nnz(con)

Count active parity and conjunction terms in `con`.
"""
constraint_nnz(con::XorConstraint) = con.meta.nnz_par + con.meta.nnz_conj

"""
    has_unpivoted_con(model)

Check whether `model` still contains any nonempty unpivoted row.
"""
function has_unpivoted_con(model::ParityModel)
    for (i, con) in enumerate(model.cons)
        model.pivots[i] !== nothing && continue
        ensure_updated!(con)
        constraint_nnz(con) == 0 && continue
        return true
    end

    return false
end

"""
    has_unpivoted_xor_con(model)

Check whether `model` still contains any nonempty unpivoted pure-XOR row.
"""
function has_unpivoted_xor_con(model::ParityModel)
    for (i, con) in enumerate(model.cons)
        model.pivots[i] !== nothing && continue
        ensure_updated!(con)
        con.meta.is_pure_xor || continue
        constraint_nnz(con) == 0 && continue
        return true
    end

    return false
end

"""
    is_selected_row_type(con, include_xor, include_xor_and)

Check whether `con` matches the requested row-type filter.
"""
function is_selected_row_type(
    con::XorConstraint,
    include_xor::Bool,
    include_xor_and::Bool,
)
    ensure_updated!(con)
    return (con.meta.is_pure_xor && include_xor) || (!con.meta.is_pure_xor && include_xor_and)
end

"""
    eliminate_pivot_from_rows!(model, piv_row_idx, piv_col_idx1, piv_col_idx2, include_xor, include_xor_and)

Eliminate one stored pivot from all compatible rows of `model`.

# Returns
- The mutated `model`.

# Side Effects
- XORs the pivot row into other selected rows that contain the pivot.
"""
function eliminate_pivot_from_rows!(
    model::ParityModel,
    piv_row_idx::Int,
    piv_col_idx1::Int,
    piv_col_idx2::Union{Int, Nothing},
    include_xor::Bool,
    include_xor_and::Bool,
)
    piv_con = ensure_updated!(model.cons[piv_row_idx])

    for (i, con) in enumerate(model.cons)
        model.infeasible && break
        i == piv_row_idx && continue
        is_selected_row_type(con, include_xor, include_xor_and) || continue
        constraint_nnz(con) == 0 && continue

        if piv_col_idx2 === nothing
            con.par[piv_col_idx1] && xor_con!(con, piv_con)
        else
            con.conj !== nothing && con.conj[piv_col_idx1, piv_col_idx2] && xor_con!(con, piv_con)
        end
        ensure_updated!(con)
        if constraint_nnz(con) == 0 && con.rhs
            model.infeasible = true
        end
    end

    return model
end

"""
    substitute_parity_pivots!(model)

Eliminate stored pure-parity pivots from parity terms in other rows.

# Returns
- The mutated `model`.
"""
function substitute_parity_pivots!(model::ParityModel)
    for (piv_row_idx, pivot) in enumerate(model.pivots)
        model.infeasible && break
        pivot === nothing && continue

        piv_col_idx1, piv_col_idx2 = pivot
        piv_col_idx2 === nothing || continue

        piv_con = ensure_updated!(model.cons[piv_row_idx])
        piv_is_pure_xor = piv_con.meta.is_pure_xor

        for (row_idx, con) in enumerate(model.cons)
            model.infeasible && break
            row_idx == piv_row_idx && continue

            ensure_updated!(con)
            constraint_nnz(con) == 0 && continue
            con.par[piv_col_idx1] || continue

            row_pivot = model.pivots[row_idx]
            if row_pivot === nothing
                xor_con!(con, piv_con)
                continue
            end

            if con.meta.is_pure_xor == piv_is_pure_xor
                xor_con!(con, piv_con)
                ensure_updated!(con)
                _revalidate_pivot!(model, row_idx)
                if constraint_nnz(con) == 0 && con.rhs
                    model.infeasible = true
                end
            else
                xor_con!(con, piv_con)
            end
        end
    end

    return model
end

"""
    substitute_pivots_in_conjunctive_terms!(model)

Rewrite conjunction terms that reference stored pure-parity pivots.

# Returns
- The mutated `model`.

# Side Effects
- Mutates affected rows and revalidates any pivots invalidated by the rewrite.
"""
function substitute_pivots_in_conjunctive_terms!(model::ParityModel)
    changed = falses(length(model.cons))

    for (piv_row_idx, pivot) in enumerate(model.pivots)
        pivot === nothing && continue

        piv_col_idx1, piv_col_idx2 = pivot
        piv_col_idx2 === nothing || continue

        piv_con = ensure_updated!(model.cons[piv_row_idx])
        @assert piv_con.meta.is_pure_xor
        @assert piv_con.par[piv_col_idx1]

        subst_mask = copy(piv_con.par)
        subst_mask[piv_col_idx1] = false

        for (row_idx, con) in enumerate(model.cons)
            row_idx == piv_row_idx && continue

            ensure_updated!(con)
            constraint_nnz(con) == 0 && continue
            con.conj === nothing && continue
            any(@view con.conj[:, piv_col_idx1]) || continue

            substitute_var_in_conjunctive_terms!(con, piv_col_idx1, subst_mask, piv_con.rhs)
            changed[row_idx] = true
        end
    end

    for row_idx in eachindex(model.cons)
        changed[row_idx] || continue
        _revalidate_pivot!(model, row_idx)
    end

    return model
end

"""
    _constraint_contains_var(con, var_idx)

Check whether `con` contains `var_idx` in parity or conjunction support.
"""
function _constraint_contains_var(con::XorConstraint, var_idx::Int)
    con.par[var_idx] && return true
    con.conj === nothing && return false
    return any(@view con.conj[:, var_idx])
end

"""
    _fix_var_rows!(changed, model, vid, val)

Apply the fixing `vid = val` to every row of `model` containing `vid`.
"""
function _fix_var_rows!(changed::BitVector, model::ParityModel, vid::VarId, val::Bool)
    vid_idx = get(model.var_id_to_pos, vid, 0)
    vid_idx == 0 && return model

    for (i, con) in enumerate(model.cons)
        _constraint_contains_var(con, vid_idx) || continue
        fix_var!(con, vid_idx, val)
        changed[i] = true
    end

    return model
end

"""
    _substitute_var_rows!(changed, model, vid, substid, neg)

Apply the substitution `vid <- substid ⊻ neg` to every row containing `vid`.
"""
function _substitute_var_rows!(
    changed::BitVector,
    model::ParityModel,
    vid::VarId,
    substid::VarId,
    neg::Bool,
)
    if vid == substid
        @assert !neg
        return model
    end

    vid_idx = get(model.var_id_to_pos, vid, 0)
    vid_idx == 0 && return model

    subst_idx = get(model.var_id_to_pos, substid, 0)
    subst_idx == 0 && return model

    for (i, con) in enumerate(model.cons)
        _constraint_contains_var(con, vid_idx) || continue
        substitute_var!(con, vid_idx, subst_idx, neg)
        changed[i] = true
    end

    return model
end

"""
    _is_valid_pivot(con, pivot)

Check whether `pivot` is still active in `con`.
"""
function _is_valid_pivot(con::XorConstraint, pivot::PivotIndex)
    piv_col_idx1, piv_col_idx2 = pivot
    if piv_col_idx2 === nothing
        return con.par[piv_col_idx1]
    end

    return con.conj !== nothing && con.conj[piv_col_idx1, piv_col_idx2]
end

"""
    _revalidate_pivot!(model, row_idx)

Drop the stored pivot for `row_idx` if it is no longer valid.
"""
function _revalidate_pivot!(model::ParityModel, row_idx::Int)
    pivot = model.pivots[row_idx]
    pivot === nothing && return model

    con = ensure_updated!(model.cons[row_idx])
    _is_valid_pivot(con, pivot) || (model.pivots[row_idx] = nothing)

    return model
end

"""
    _has_constraints_requiring_propagation(model)

Check whether any row in `model` still needs propagation.
"""
function _has_constraints_requiring_propagation(model::ParityModel)
    return any(con.meta.requires_prop for con in model.cons)
end

_assignment_lit(vid::VarId, val::Bool) = VarLit(vid, !val)

function _add_tripartite_implications!(
    manager::PropagationManager,
    idx_to_vid::Vector{VarId},
    action::_TripartiteImplicationAction,
)
    x_vid = idx_to_vid[action.x_idx]
    y_vid = idx_to_vid[action.y_idx]

    add_implication!(
        manager,
        _assignment_lit(x_vid, !action.r1),
        _assignment_lit(y_vid, action.r2),
    )
    add_implication!(
        manager,
        _assignment_lit(y_vid, !action.r2),
        _assignment_lit(x_vid, action.r1),
    )

    return manager
end

"""
    _insert_tripartite_rewrite!(model, manager, row_idx, action)

Replace one row of `model` by the XOR rows encoded in `action`.

# Returns
- The mutated `model`.

# Side Effects
- Deletes the rewritten row, may queue fixings in `manager`, and inserts new
  rows and pivot slots.
"""
function _insert_tripartite_rewrite!(
    model::ParityModel,
    manager::PropagationManager,
    row_idx::Int,
    action::_TripartiteRewriteAction,
)
    deleteat!(model.cons, row_idx)
    deleteat!(model.pivots, row_idx)

    new_cons = XorConstraint[]
    for (support, rhs) in (
        (action.support1, action.rhs1),
        (action.support2, action.rhs2),
    )
        nnz = count(support)
        @assert nnz > 0

        if nnz == 1
            vid = model.pos_to_var_id[findfirst(support)]
            fix_var!(manager, vid, rhs)
        else
            push!(new_cons, XorConstraint(copy(support), rhs))
        end
    end

    for (offset, con) in enumerate(new_cons)
        insert!(model.cons, row_idx + offset - 1, con)
        insert!(model.pivots, row_idx + offset - 1, nothing)
    end

    return model
end

"""
    fix_var!(model, vid, val)

Apply the fixing `vid = val` to every row of `model`.

# Returns
- The mutated `model`.
"""
function fix_var!(model::ParityModel, vid::VarId, val::Bool)
    changed = falses(length(model.cons))
    return _fix_var_rows!(changed, model, vid, val)
end

"""
    substitute_var!(model, vid, substid, neg)

Apply the substitution `vid <- substid ⊻ neg` to every row of `model`.

# Returns
- The mutated `model`.
"""
function substitute_var!(model::ParityModel, vid::VarId, substid::VarId, neg::Bool)
    changed = falses(length(model.cons))
    return _substitute_var_rows!(changed, model, vid, substid, neg)
end

function _register_parity_rows!(model::ParityModel, manager::PropagationManager, parity_strategy)
    use_full_propagation = _parity_uses_full_propagation(parity_strategy)
    i = 1
    while i <= length(model.cons)
        con = ensure_updated!(model.cons[i])
        if con.meta.requires_prop && use_full_propagation && !con.meta.is_pure_xor && constraint_nnz(con) > 1
            action = _tripartite_action(con)
            if action isa _TripartiteImplicationAction
                _add_tripartite_implications!(manager, model.pos_to_var_id, action)
                con.meta.requires_prop = false
            elseif action isa _TripartiteRewriteAction
                _insert_tripartite_rewrite!(model, manager, i, action)
                continue  # Process the replacement at this same index.
            end
        end
        con.meta.requires_prop && register_implications!(manager, con, model.pos_to_var_id; parity_strategy)
        i += 1
    end
    return model
end

"""
    propagate!(model, manager)

Propagate parity implications and local rewrites until a fixpoint.

Process every row marked for propagation, register implications in `manager`,
apply queued fixings and substitutions back to `model`, and repeat until no row
requires propagation or `model` becomes infeasible.

# Arguments
- `model`: Parity system mutated in place.
- `manager`: Propagation manager reused across passes.

# Returns
- The mutated `model`.

# Side Effects
- Mutates `model` and `manager`.
- May set `model.infeasible = true`.
"""
function propagate!(
    model::ParityModel,
    manager::PropagationManager;
    parity_strategy = DEFAULT_PRESOLVE_PARITY_STRATEGY,
)
    propagate!(ParityBlocks([model]), manager; parity_strategy)
    model.infeasible |= manager.infeasible
    return model
end

# Project each signed equivalence class onto the columns present in this block.
# The global representative can belong solely to an inequality. Bind both signs
# to one local column so substitutions never need a column from another block.
function _apply_block_relations!(changed, model, manager)
    local_reps = Dict{Int, VarLit}()
    for vid in model.pos_to_var_id
        value = fixed_value(manager, vid)
        if value !== nothing
            _fix_var_rows!(changed, model, vid, value)
            continue
        end
        pos = repr!(manager, manager.lit_to_pos[VarLit(vid, false)])
        target = manager.pos_to_lit[pos]
        if !haskey(model.var_id_to_pos, target.vid)
            if !haskey(local_reps, pos)
                neg = repr!(manager, manager.lit_to_pos[VarLit(vid, true)])
                local_reps[pos] = VarLit(vid, false)
                local_reps[neg] = VarLit(vid, true)
            end
            target = local_reps[pos]
        end
        vid == target.vid || _substitute_var_rows!(changed, model, vid, target.vid, target.neg)
    end
end

"""Register row deductions across all blocks before draining the shared manager's queues."""
function propagate!(
    blocks::ParityBlocks,
    manager::PropagationManager;
    parity_strategy = DEFAULT_PRESOLVE_PARITY_STRATEGY,
)
    parity_strategy = _normalize_parity_strategy(parity_strategy)
    models = blocks.models
    while !manager.infeasible && !any(model -> model.infeasible, models) &&
            (manager.graph_dirty || any(_has_constraints_requiring_propagation, models) ||
             !isempty(manager.pending_fixings) || !isempty(manager.pending_substitutions))
        empty!(manager.seen_fixings)
        empty!(manager.seen_substitutions)
        for model in models
            _register_parity_rows!(model, manager, parity_strategy)
        end

        update!(manager)
        manager.infeasible && break
        changed = [falses(length(model.cons)) for model in models]

        while true
            fixing = pop_fixing!(manager)
            fixing === nothing && break
            vid, val = fixing
            block = get(blocks.owner, vid, 0)
            block == 0 || _fix_var_rows!(changed[block], models[block], vid, val)
        end

        empty!(manager.pending_substitutions)
        has_relations = manager.nreps < length(manager.parent_pos) || any(!=(UNDEF), manager.lit_labels)
        for (model, changed_rows) in zip(models, changed)
            if has_relations
                _apply_block_relations!(changed_rows, model, manager)
            end
            for i in eachindex(changed_rows)
                changed_rows[i] && _revalidate_pivot!(model, i)
            end
            cleanup!(model)
        end
    end
    return blocks
end

"""
    get_pivot_row_idx(model, include_xor, include_xor_and)

Select the nonempty unpivoted row with minimum support among the requested row
types.

# Returns
- The chosen row index, or `nothing` when no matching row exists.
"""
function get_pivot_row_idx(model::ParityModel, include_xor::Bool, include_xor_and::Bool)
    piv_row_idx = 0
    min_nnz = typemax(Int)

    for (i, con) in enumerate(model.cons)
        model.pivots[i] !== nothing && continue
        is_selected_row_type(con, include_xor, include_xor_and) || continue

        nnz = constraint_nnz(con)
        nnz == 0 && continue

        if nnz < min_nnz
            piv_row_idx = i
            min_nnz = nnz
        end
    end

    piv_row_idx == 0 && return nothing
    return piv_row_idx
end

"""
    get_pivot_column_index(con)

Select the pivot column for `con`.

Choose a conjunction term when `con` is XOR-AND; otherwise choose the first
active parity term.

# Returns
- A `PivotIndex`.
"""
function get_pivot_column_index(con::XorConstraint)
    ensure_updated!(con)

    if con.meta.is_pure_xor
        piv_idx = findfirst(con.par)
        @assert piv_idx !== nothing
        return piv_idx, nothing
    end

    @assert con.conj !== nothing
    conj_idx = findfirst(con.conj)
    @assert conj_idx !== nothing
    return conj_idx.I
end

"""
    gauss_jordan!(model, pivot_xor, pivot_xor_and, eliminate_xor, eliminate_xor_and)

Run the configurable Gauss-Jordan elimination pass on `model`.

# Returns
- The mutated `model`.
"""
function gauss_jordan!(
    model::ParityModel,
    pivot_xor::Bool,
    pivot_xor_and::Bool,
    eliminate_xor::Bool,
    eliminate_xor_and::Bool,
)
    while !model.infeasible
        piv_row_idx = get_pivot_row_idx(model, pivot_xor, pivot_xor_and)
        piv_row_idx === nothing && break

        piv_con = ensure_updated!(model.cons[piv_row_idx])
        piv_col_idx1, piv_col_idx2 = get_pivot_column_index(piv_con)
        model.pivots[piv_row_idx] = (piv_col_idx1, piv_col_idx2)

        eliminate_pivot_from_rows!(
            model,
            piv_row_idx,
            piv_col_idx1,
            piv_col_idx2,
            eliminate_xor,
            eliminate_xor_and,
        )
    end

    return model
end

"""
    gauss_jordan_xor!(model)

Run Gauss-Jordan elimination using only pure-XOR pivots and targets.
"""
gauss_jordan_xor!(model::ParityModel) = gauss_jordan!(model, true, false, true, false)

"""
    gauss_jordan_xor_and!(model)

Run Gauss-Jordan elimination using only XOR-AND pivots and targets.
"""
gauss_jordan_xor_and!(model::ParityModel) = gauss_jordan!(model, false, true, false, true)
