#!/usr/bin/env julia

if abspath(PROGRAM_FILE) == @__FILE__
    import Pkg
    Pkg.activate(joinpath(@__DIR__, ".."); io = devnull)
end

module RandomQIPParityANF

using JuMP: backend
using TOML
import QIPresolve as QIP
import QIPresolve.PresolvingCore as PC
using QIPresolve.InstanceGeneration: generate_random_qip_model
using QIPresolve.ModelIO: save_moi

include("export_lattice_parity_anf.jl")

const GENERATOR_OPTIONS = (
    p_con_eq = 1.0,
    var_threshold_lb = -10,
    var_threshold_ub = 10,
    p_var_is_candidate = 0.08,
    p_var_bilin = 0.4,
    p_var_diag = 0.5,
    p_var_lin = 0.5,
    coeff_lb = -50,
    coeff_ub = 50,
    force_diag_even = false,
    force_lin_even = false,
    force_bilin_even = false,
    force_feasibility = true,
    constraint_slack_range = collect(-10:10),
)

function export_system(path, parity)
    return open(path, "w") do io
        LatticeParityANF.write_anf(io, parity; model_description = "integer quadratic model")
    end
end

function generate_and_export(;
        nvars::Int = 100,
        ncons::Int = 100,
        seed::Int = 42,
        output_dir::AbstractString = joinpath("results", "random_qip_parity_anf"),
    )
    seed > 0 || throw(ArgumentError("seed must be positive for a reproducible instance"))
    jump_model, reference = generate_random_qip_model(nvars, ncons; GENERATOR_OPTIONS..., seed)
    model = QIP.build_model(QIP.from_moi(backend(jump_model)))
    @assert all(con.lhs <= PC.eval_full(con.qe, reference) <= con.rhs for con in model.cons)
    @assert all(var.lb <= reference[vid] <= var.ub for (vid, var) in model.vars)

    output_dir = abspath(output_dir)
    mkpath(output_dir)
    save_moi(QIP.build_moi_model(model), joinpath(output_dir, "original.lp"))
    open(joinpath(output_dir, "planted_solution.csv"), "w") do io
        println(io, "original_variable,value")
        for (vid, value) in enumerate(reference)
            println(io, "x$vid,$value")
        end
    end

    before_variables, before_constraints = length(model.vars), length(model.cons)
    postsolver = PC.ParityPostsolver(keys(model.vars))
    result = PC.parity_presolve!(model, postsolver; parity_strategy = :full)
    model.infeasible && error("Parity presolve rejected a planted feasible instance")
    again = PC.parity_presolve!(deepcopy(model); parity_strategy = :full)
    @assert !again.changed && !again.infeasible "Full parity presolving has not converged"
    save_moi(QIP.build_moi_model(model), joinpath(output_dir, "presolved.lp"))

    parity = PC.build_parity_model(model; parity_strategy = :full)
    export_stats = export_system(joinpath(output_dir, "parity.anf"), parity)
    open(joinpath(output_dir, "variables.csv"), "w") do io
        LatticeParityANF.write_variable_map(io, parity, model)
    end

    # Keep the same columns and names while reducing the parity rows themselves.
    reduced = deepcopy(parity)
    manager = PC.PropagationManager(reduced.pos_to_var_id)
    PC._seed_binary_implications!(manager, model)
    @assert PC._reduce_parity_blocks!(PC.ParityBlocks([reduced]), manager, :full)
    extra_fixes = count(vid -> PC.fixed_value(manager, vid) !== nothing, reduced.pos_to_var_id)
    extra_equivs = (length(manager.parent_pos) - manager.nreps) ÷ 2
    @assert extra_fixes == 0 && extra_equivs == 0 "Residual QIP parity reductions remain"
    reduced_stats = export_system(joinpath(output_dir, "qip_reduced_parity.anf"), reduced)

    config = Dict{String, Any}(string(k) => v for (k, v) in pairs(GENERATOR_OPTIONS))
    merge!(config, Dict(
        "generator" => "generate_random_qip_model",
        "nvars" => nvars, "ncons" => ncons, "seed" => seed,
        "parity_strategy" => "full", "phases_run" => result.phases_run,
        "repeat_parity_changed" => again.changed,
        "qp_variables_before" => before_variables,
        "qp_variables_after" => length(model.vars),
        "qp_constraints_before" => before_constraints,
        "qp_constraints_after" => length(model.cons),
        "anf_variables" => reduced_stats.variables,
        "exported_equations" => export_stats.equations,
        "reduced_equations" => reduced_stats.equations,
        "reduced_quadratic_equations" => reduced_stats.quadratic_equations,
        "julia_version" => string(VERSION),
    ))
    open(joinpath(output_dir, "run_info.toml"), "w") do io
        TOML.print(io, config; sorted = true)
    end
    println("Random QIP: $nvars variables, $ncons equalities, seed=$seed")
    println("Parity phases: $(result.phases_run); another full parity pass changed model: $(again.changed)")
    println("Remaining integer model: $(length(model.vars)) variables, $(length(model.cons)) constraints")
    println("Internally reduced parity: $reduced_stats")
    println("Output directory: $output_dir")
    return (; model, parity, reduced, postsolver, result, export_stats, reduced_stats)
end

function main(args)
    if any(arg -> arg in ("-h", "--help"), args)
        println("Usage: julia --project=. scripts/export_random_qip_parity_anf.jl [nvars=100] [ncons=100] [seed=42] [output_dir=results/random_qip_parity_anf]")
        return nothing
    end
    length(args) <= 4 || error("Expected at most four positional arguments")
    return generate_and_export(
        nvars = length(args) >= 1 ? parse(Int, args[1]) : 100,
        ncons = length(args) >= 2 ? parse(Int, args[2]) : 100,
        seed = length(args) >= 3 ? parse(Int, args[3]) : 42,
        output_dir = length(args) >= 4 ? args[4] : joinpath("results", "random_qip_parity_anf"),
    )
end

end # module RandomQIPParityANF

if abspath(PROGRAM_FILE) == @__FILE__
    RandomQIPParityANF.main(ARGS)
end
