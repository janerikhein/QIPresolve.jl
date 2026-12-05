using Test
import QIPresolve.PresolvingCore as PC

function bosphorus_model(bounds, constraints = PC.Constraint[]; objective = PC.lin_expr(Tuple{Float64, Int}[]))
    variables = Dict(id => PC.IntVar(lo, hi) for (id, (lo, hi)) in enumerate(bounds))
    return PC.QPModel(variables, constraints, objective, :min)
end

function bosphorus_quadratic(terms, lo, hi)
    return PC.Constraint(1, PC.QuadExpr(terms, Tuple{Float64, Int}[]), Float64(lo), Float64(hi))
end

@testset "parity backend selection" begin
    @test PC.ParityModel <: PC.ParityBackend
    @test PC.BosphorusBackend <: PC.ParityBackend
    model = bosphorus_model([(0, 4)])
    @test_throws ArgumentError PC.presolve!(model; parity_backend = :unknown)
    @test !PC.presolve!(model; parity_backend = :unknown, enable_parity = false).model.infeasible
    @test PC.parity_presolve!(model; parity_backend = "Bosphorus", max_parity_phases = 0).phases_run == 0
end

@testset "Bosphorus subprocess protocol and session lifetime" begin
    mktempdir() do directory
        if !Sys.isunix()
            @test_skip "subprocess fixture requires a POSIX shell"
            return
        end
        square() = bosphorus_model([(0, 4)], [bosphorus_quadratic([(1.0, 1, 1)], 4, 4)])
        script = joinpath(directory, "test simplifier")
        log = joinpath(directory, "calls")
        write(script, raw"""#!/bin/sh
log="$(dirname "$0")/calls"
printf '%s\n' "$4" >> "$log"
count=$(wc -l < "$log")
cat "$4" > "$6"
echo 'c Fixed values' >> "$6"
case "$count" in
    1) echo 'x(0)' >> "$6";;
    2) grep -Fxq 'x(0)' "$4" && grep -Fxq 'x(1) + 1' "$4" || exit 1
       echo 'x(1) + 1' >> "$6";;
esac
printf 'c Equivalences\nc UNSAT : false\n' >> "$6"
""")
        chmod(script, 0o700)
        result = PC._with_parity_backend(:bosphorus, true; executable = script) do backend
            model = square()
            post = PC.ParityPostsolver(keys(model.vars))
            result = PC.parity_presolve!(model, backend, post)
            @test isempty(model.vars)
            @test PC.postsolve(post, Dict{Int, Float64}()) == Dict(1 => 2)
            result
        end
        calls = readlines(log)
        @test length(calls) == result.phases_run == 3
        @test !isdir(dirname(only(unique(calls))))

        for (body, exception) in (("exit 7", ProcessFailedException), ("exit 0", ErrorException),
                ("echo bad > \"\$6\"", ErrorException), ("echo 'x(0)' > \"\$6\"", ErrorException))
            write(script, "#!/bin/sh\n$body\n")
            model = square()
            workspace = Ref("")
            @test_throws exception PC._with_parity_backend(:bosphorus, true; executable = script) do backend
                workspace[] = backend.directory
                PC.parity_presolve!(model, backend)
            end
            @test !model.infeasible && !isdir(workspace[])
        end
        @test_throws ErrorException PC._with_parity_backend(:bosphorus, true; executable = joinpath(directory, "absent")) do backend
            PC.parity_presolve!(square(), backend)
        end
    end
end

@testset "Bosphorus integration" begin
    if !isfile(PC._BOSPHORUS_EXECUTABLE)
        @test_skip "user-provided ext/bosphorus is not installed"
    else
        for strategy in (:mod2_basic, :mod4_basic, :full)
            model = bosphorus_model(fill((0, 2), 2), [bosphorus_quadratic([(2.0, 1, 2)], 2, 2)])
            result = PC.presolve!(model; parity_backend = :bosphorus, parity_strategy = strategy, enable_residue = false)
            @test !model.infeasible
            if strategy === :mod2_basic
                @test length(model.vars) == 2
            else
                @test isempty(model.vars)
                @test PC.postsolve(result.postsolver, Dict{Int, Float64}()) == Dict(1 => 1, 2 => 1)
            end
        end

        for budget in 0:2
            model = bosphorus_model(fill((0, 2), 2), [bosphorus_quadratic([(2.0, 1, 2)], 1, 2)])
            PC.presolve!(model; parity_backend = :bosphorus, max_parity_phases = budget,
                residue_strategy = :powers_of_two, residue_threshold = 2)
            @test !model.infeasible && isempty(model.vars) == (budget == 2)
        end

        rows = [PC.Constraint(index, PC.lin_expr([(ax, 1), (ay, 2)]), lo, hi)
            for (index, (ax, ay, lo, hi)) in enumerate(((3., -2., -Inf, 1.), (-2., 3., -Inf, 1.),
                (2., 1., -Inf, 2.), (1., 1., 1., Inf)))]
        @test PC.presolve!(bosphorus_model(fill((0, 1), 2), rows);
            parity_backend = :bosphorus, enable_residue = false).model.infeasible

        for rhs in (4., 5.)
            eq = PC.Constraint(1, PC.lin_expr([(1., 1), (1., 2)]), rhs, rhs)
            objective = PC.QuadExpr([(2., 1, 2)], [(3., 1), (-1., 2)])
            model = bosphorus_model([(0, 5), (1, 6)], [eq]; objective = deepcopy(objective))
            result = PC.presolve!(model; parity_backend = :bosphorus, enable_residue = false)
            @test !model.infeasible && model._max_var_id > 2
            recovered = Set{Tuple{Int, Int}}()
            ids = collect(keys(model.vars))
            for values in Iterators.product((Int(model.vars[id].lb):Int(model.vars[id].ub) for id in ids)...)
                point = zeros(model._max_var_id)
                point[ids] .= values
                all(con -> con.lhs <= PC.eval_full(con.qe, point) <= con.rhs, model.cons) || continue
                original = PC.postsolve(result.postsolver, Dict(zip(ids, values)))
                pair = (original[1], original[2])
                push!(recovered, pair)
                @test PC.eval_full(objective, collect(pair)) == PC.eval_full(model.obj_expr, point)
            end
            @test recovered == Set((left, right) for left in 0:5 for right in 1:6 if left + right == rhs)
        end

        PC._with_parity_backend(:bosphorus, true) do backend
            equality = PC.Constraint(1, PC.lin_expr([(1., 1), (1., 2)]), 5., 5.)
            model = bosphorus_model([(0, 5), (0, 5), (0, 1)], [equality])
            post = PC.ParityPostsolver(keys(model.vars))
            PC._forbid_literals!(backend, PC.VarLit(1, false), PC.VarLit(3, true))
            @test PC.parity_presolve_phase!(model, backend, post)
            bit = only(post.var_data[1].bits)
            @test bit.kind in (PC.BINVAR, PC.NEGATED_BINVAR)
            helper_value = Float64(bit.kind == PC.BINVAR)
            model.vars[bit.ref_var_id] = PC.IntVar(helper_value, helper_value)
            @test PC.parity_presolve_phase!(model, backend, post)
            @test !model.infeasible && !haskey(model.vars, 3)
            @test only(post.var_data[3].bits).kind == PC.FIXED1
        end

        PC._with_parity_backend(:bosphorus, true) do backend
            model = bosphorus_model(fill((0, 1), 3))
            post = PC.ParityPostsolver(keys(model.vars))
            PC._forbid_literals!(backend, PC.VarLit(1, false), PC.VarLit(2, true))
            @test !PC.parity_presolve_phase!(model, backend, post)
            model.vars[1] = PC.IntVar(3, 4)
            @test PC.parity_presolve_phase!(model, backend, post)
            model.vars[1] = PC.IntVar(0, 0)
            @test PC.parity_presolve_phase!(model, backend, post)
            @test !model.infeasible && Set(keys(model.vars)) == Set([3])
            @test PC.postsolve(post, Dict(3 => 0)) == Dict(1 => 3, 2 => 1, 3 => 0)
        end
    end
end
