const _BOSPHORUS_EXECUTABLE = normpath(joinpath(@__DIR__, "..", "..", "ext", "bosphorus"))

"""File-backed parity session. Symbols name individual low bits, not mutable QP variables."""
mutable struct BosphorusBackend <: ParityBackend
    directory::String
    executable::String
    symbols::Dict{VarId, Int}
    next_symbol::Int
    pending::Set{String}
    infeasible::Bool
end

function _with_parity_backend(action, name, active; executable = _BOSPHORUS_EXECUTABLE)
    if !active || name === :native
        return action(PropagationManager(VarId[]))
    end
    return mktempdir() do directory
        action(BosphorusBackend(directory, executable, Dict{VarId, Int}(), 0, Set{String}(), false))
    end
end

function _bit_symbol!(backend, vid)
    return get!(backend.symbols, vid) do
        symbol = backend.next_symbol
        backend.next_symbol += 1
        symbol
    end
end

_anf_var(symbol) = "x($symbol)"
_anf_unit(symbol, value) = _anf_var(symbol) * (value ? " + 1" : "")

function _record_removed_bit!(backend::BosphorusBackend, vid, odd)
    symbol = pop!(backend.symbols, vid, nothing)
    isnothing(symbol) || push!(backend.pending, _anf_unit(symbol, odd))
end

function _flip_parity_literals!(backend::BosphorusBackend, vid)
    old = pop!(backend.symbols, vid, nothing)
    isnothing(old) && return
    fresh = _bit_symbol!(backend, vid)
    push!(backend.pending, "$(_anf_var(old)) + $(_anf_var(fresh)) + 1")
end

function _forbid_literals!(backend::BosphorusBackend, first::VarLit, second::VarLit = first)
    left = _bit_symbol!(backend, first.vid)
    right = _bit_symbol!(backend, second.vid)
    if left == right
        first == second && push!(backend.pending, _anf_unit(left, first.neg))
        return
    end
    terms = ["$(_anf_var(left))*$(_anf_var(right))"]
    first.neg && push!(terms, _anf_var(right))
    second.neg && push!(terms, _anf_var(left))
    first.neg && second.neg && push!(terms, "1")
    push!(backend.pending, join(terms, " + "))
end

function _add_anf_row!(backend, builder)
    term(vid) = _anf_var(_bit_symbol!(backend, vid))
    terms = String[term(vid) for (vid, active) in builder.par if active]
    for ((left, right), active) in builder.conj
        active && push!(terms, "$(term(left))*$(term(right))")
    end
    builder.rhs && push!(terms, "1")
    isempty(terms) || push!(backend.pending, join(terms, " + "))
end

_invalid_anf(line) = error("Malformed Bosphorus ANF output: $(repr(line))")

function _parse_anf_symbol(token, nsymbols)
    matched = match(r"^x\(([0-9]+)\)$", token)
    isnothing(matched) && _invalid_anf(token)
    symbol = tryparse(Int, only(matched.captures))
    (isnothing(symbol) || symbol >= nsymbols) && _invalid_anf(token)
    return symbol
end

"""Read Bosphorus's ANF sections, retaining equations but not variable declarations or comments."""
function _read_bosphorus_output(path, nsymbols)
    equations = Set{String}()
    fixed = Dict{Int, Bool}()
    equivalents = Dict{Int, VarLit}()
    section = :residual
    unsat = nothing
    for raw in eachline(path)
        line = strip(raw)
        isempty(line) && continue
        isnothing(unsat) || _invalid_anf(line)
        if startswith(line, "c")
            if line == "c Fixed values" && section === :residual
                section = :fixed
            elseif line == "c Equivalences" && section === :fixed
                section = :equivalent
            elseif startswith(line, "c UNSAT")
                section === :equivalent || _invalid_anf(line)
                line in ("c UNSAT : true", "c UNSAT : false") || _invalid_anf(line)
                unsat = endswith(line, "true")
            end
            continue
        elseif occursin(',', line)
            section === :residual || _invalid_anf(line)
            foreach(token -> _parse_anf_symbol(strip(token), nsymbols), eachsplit(line, ','))
            continue
        end

        push!(equations, line)
        line in ("0", "1") && continue
        terms = strip.(split(line, '+'))
        if section === :residual
            for term in terms
                term == "1" && continue
                foreach(token -> _parse_anf_symbol(strip(token), nsymbols), eachsplit(term, '*'))
            end
        else
            neg = last(terms) == "1"
            neg && pop!(terms)
            if section === :fixed && length(terms) == 1
                fixed[_parse_anf_symbol(only(terms), nsymbols)] = neg
            elseif section === :equivalent && length(terms) == 2
                alias, representative = (_parse_anf_symbol(term, nsymbols) for term in terms)
                equivalents[alias] = VarLit(representative, neg)
            else
                _invalid_anf(line)
            end
        end
    end
    isnothing(unsat) && error("Incomplete Bosphorus ANF output: missing final UNSAT status")
    return (; equations, fixed, equivalents, infeasible = unsat || "1" in equations)
end

"""Retire consumed low bits, leaving their equations intact. Quotients acquire new
symbols on demand; a pattern helper takes the symbol of its class representative."""
function _apply_bosphorus_facts!(backend, facts, model, postsolver)
    groups = Dict{Int, Vector{VarLit}}()
    changed = false
    for (vid, symbol) in sort!(collect(backend.symbols); by = first)
        representative = get(facts.equivalents, symbol, VarLit(symbol, false))
        value = get(facts.fixed, representative.vid, nothing)
        if !isnothing(value)
            if _rewrite_fixed_bit!(model, vid, xor(value, representative.neg), postsolver)
                delete!(backend.symbols, vid)
                changed = true
            end
        else
            push!(get!(Vector{VarLit}, groups, representative.vid), VarLit(vid, representative.neg))
        end
    end
    for representative in sort!(collect(keys(groups)))
        members = groups[representative]
        length(members) >= 2 || continue
        helper = _rewrite_parity_pattern!(model, members, postsolver)
        isnothing(helper) && continue
        foreach(member -> delete!(backend.symbols, member.vid), members)
        backend.symbols[helper] = representative
        changed = true
    end
    return changed
end

function _run_parity_backend!(backend::BosphorusBackend, model, postsolver, strategy)
    _seed_binary_implications!(backend, model)
    backend.infeasible && push!(backend.pending, "1")
    foreach(builder -> _add_anf_row!(backend, builder), _parity_builders(model, strategy))
    input = joinpath(backend.directory, "phase.anf")
    output = joinpath(backend.directory, "simplified.anf")
    checkpoint = joinpath(backend.directory, "checkpoint.anf")
    isfile(checkpoint) && union!(backend.pending, eachline(checkpoint))
    open(input, "w") do io
        foreach(row -> println(io, row), sort!(collect(backend.pending)))
    end
    empty!(backend.pending)
    rm(output; force = true)
    executable = backend.executable
    isfile(executable) || error("Bosphorus executable not found: $executable")
    command = Cmd(`$executable --verb 0 --anfread $input --anfwrite $output`; dir = backend.directory)
    run(pipeline(command; stdout = devnull))
    isfile(output) || error("Bosphorus did not write its simplified ANF")
    facts = _read_bosphorus_output(output, backend.next_symbol)
    if facts.infeasible
        model.infeasible = true
        return false
    end
    open(checkpoint, "w") do io
        foreach(row -> println(io, row), facts.equations)
    end
    return _apply_bosphorus_facts!(backend, facts, model, postsolver)
end
