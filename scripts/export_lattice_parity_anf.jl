#!/usr/bin/env julia

if abspath(PROGRAM_FILE) == @__FILE__
    import Pkg
    Pkg.activate(joinpath(@__DIR__, ".."); io = devnull)
end

module LatticeParityANF

using JuMP: backend
import QIPresolve as QIP
import QIPresolve.PresolvingCore as PC
using QIPresolve.InstanceGeneration: generate_laman_instance
using QIPresolve.ModelIO: save_moi

"""Assign contiguous, zero-based ANF names in ascending QP variable-id order."""
function anf_names(parity::PC.ParityModel)
    names = Vector{String}(undef, length(parity.pos_to_var_id))
    for (index, pos) in enumerate(sortperm(parity.pos_to_var_id))
        names[pos] = "x($(index - 1))"
    end
    return names
end

"""
Write a parity system in Bosphorus ANF syntax: one GF(2) polynomial per line,
implicitly equal to zero. Export the RHS as a constant and each symmetric
conjunction once. Omit tautologies; preserve contradictions as `1`.
ANF variables are the low bits of the *presolved* QP variables.
"""
function write_anf(io::IO, parity::PC.ParityModel; model_description = "integer embedding model")
    names = anf_names(parity)
    println(io, "c Remaining mod-2 and applicable mod-4 equations after full parity presolving")
    println(io, "c Each polynomial equals zero over GF(2); + is XOR and * is AND")
    println(io, "c This is a parity relaxation of the presolved $model_description")
    for pos in sortperm(parity.pos_to_var_id)
        println(io, "c $(names[pos]) = x$(parity.pos_to_var_id[pos]) mod 2 in presolved.lp")
    end

    equations = 0
    quadratic_equations = 0
    for con in parity.cons
        terms = String[names[pos] for pos in eachindex(con.par) if con.par[pos]]
        has_product = false
        if con.conj !== nothing
            for i in eachindex(con.par), j in (i + 1):length(con.par)
                con.conj[i, j] || continue
                push!(terms, "$(names[i])*$(names[j])")
                has_product = true
            end
        end
        con.rhs && push!(terms, "1")
        isempty(terms) && continue
        println(io, join(terms, " + "))
        equations += 1
        quadratic_equations += has_product
    end
    if parity.infeasible
        println(io, "1")
        equations += 1
    end
    return (; variables = length(names), equations, quadratic_equations)
end

function write_variable_map(io::IO, parity::PC.ParityModel, model::PC.QPModel)
    println(io, "anf_variable,presolved_variable,lower_bound,upper_bound")
    names = anf_names(parity)
    for pos in sortperm(parity.pos_to_var_id)
        vid = parity.pos_to_var_id[pos]
        var = model.vars[vid]
        println(io, "$(names[pos]),x$vid,$(var.lb),$(var.ub)")
    end
end

function generate_and_export(;
        n::Int = 51,
        R::Int = 50,
        seed::Int = 1,
        num_anchors::Int = 0,
        output_dir::AbstractString = joinpath("results", "lattice_parity_anf"),
    )
    # seed=0 requests a nondeterministic RNG in the generator.
    seed >= 1 || throw(ArgumentError("seed must be positive for a reproducible instance"))
    jump_model, _, _ = generate_laman_instance(n; R, seed, num_anchors, alpha = 0.0)
    model = QIP.build_model(QIP.from_moi(backend(jump_model)))
    before_variables = length(model.vars)
    before_constraints = length(model.cons)
    postsolver = PC.ParityPostsolver(keys(model.vars))

    output_dir = abspath(output_dir)
    mkpath(output_dir)
    # Use core variable names consistently in both LP files.
    save_moi(QIP.build_moi_model(model), joinpath(output_dir, "original.lp"))
    result = PC.parity_presolve!(model, postsolver; parity_strategy = :full)
    model.infeasible && error("Generated feasible instance became infeasible in parity presolving")
    save_moi(QIP.build_moi_model(model), joinpath(output_dir, "presolved.lp"))

    # Extract the current low-bit system after all quotient/bit-pattern rewrites.
    # Fixed low bits and consumed patterns are already encoded in the rewritten QP.
    parity = PC.build_parity_model(model; parity_strategy = :full)
    anf_path = joinpath(output_dir, "parity.anf")
    stats = open(io -> write_anf(io, parity), anf_path, "w")
    open(joinpath(output_dir, "variables.csv"), "w") do io
        write_variable_map(io, parity, model)
    end
    open(joinpath(output_dir, "run_info.txt"), "w") do io
        println(io, "generator = generate_laman_instance")
        println(io, "n = $n")
        println(io, "edges = $(2n - 3)")
        println(io, "R = $R")
        println(io, "seed = $seed")
        println(io, "num_anchors = $num_anchors")
        println(io, "alpha = 0.0")
        println(io, "parity_strategy = full (mod-2 and applicable mod-4, including pattern rewrites)")
        println(io, "phases_run = $(result.phases_run)")
        println(io, "qp_variables_before = $before_variables")
        println(io, "qp_variables_after = $(length(model.vars))")
        println(io, "qp_constraints_before = $before_constraints")
        println(io, "qp_constraints_after = $(length(model.cons))")
        println(io, "anf_variables = $(stats.variables)")
        println(io, "anf_equations = $(stats.equations)")
        println(io, "anf_quadratic_equations = $(stats.quadratic_equations)")
        println(io, "julia_version = $VERSION")
        println(io, "With zero anchors the generator fixes the graph center at the origin.")
        println(io, "ANF variables denote presolved QP variables modulo 2; see variables.csv.")
        println(io, "The ANF encodes necessary parity conditions, not the full integer model.")
    end
    println("Wrote $anf_path ($(stats.variables) variables, $(stats.equations) equations, $(stats.quadratic_equations) quadratic)")
    return (; anf_path, stats, model, parity, postsolver, result)
end

function main(args::Vector{String})
    if any(arg -> arg in ("-h", "--help"), args)
        println("Usage: julia --project=. scripts/export_lattice_parity_anf.jl [options]")
        println("  --n 51               Number of vertices (50 free with zero anchors)")
        println("  --R 50               Sampling box [-R,R]^2")
        println("  --seed 1             Positive deterministic instance seed")
        println("  --num-anchors 0      Fixed-coordinate anchors")
        println("  --output-dir path    Default: results/lattice_parity_anf")
        return nothing
    end
    options = Dict{Symbol, Any}()
    index = 1
    while index <= length(args)
        option = args[index]
        option in ("--n", "--R", "--seed", "--num-anchors", "--output-dir") ||
            error("Unknown option: $option")
        index < length(args) || error("Missing value for $option")
        key = Symbol(replace(option[3:end], "-" => "_"))
        value = args[index + 1]
        options[key] = key == :output_dir ? value : parse(Int, value)
        index += 2
    end
    return generate_and_export(; options...)
end

end # module LatticeParityANF

if abspath(PROGRAM_FILE) == @__FILE__
    LatticeParityANF.main(ARGS)
end
