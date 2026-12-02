module DiscretizeModelScriptTests

using Test
import MathOptInterface as MOI
include(joinpath(@__DIR__, "..", "scripts", "discretize_model.jl"))
using .DiscretizeModel: main

const LP = """
Maximize
 obj: 1.25 + 0.125 x + 2 k + [ 2 x^2 + 6 x * b ]/2
Subject To
 q: 0.1 x + k + [ x^2 + 2 x * b ] <= 0.7
 span_lb: 6 x + 12 k >= -3
 span_ub: 6 x + 12 k <= 7
Bounds
 -0.64 <= x <= 1.26
 -2 <= k <= 2
General
 k
Binary
 b
End
"""

const MPS = """
NAME          MIXED
OBJSENSE
 MAX
ROWS
 N OBJ
 L q
 L span
COLUMNS
 x OBJ 0.125 q 1E-1
 x span 6
 k OBJ 2 q 1
 k span 12
 b OBJ 0
RHS
 rhs OBJ -1.25 q 0.7
 rhs span 7
RANGES
 rng span 10
BOUNDS
 LO bound x -0.64
 UP bound x 1.26
 LI bound k -2
 UI bound k 2
 BV bound b
QUADOBJ
 x x 2
 x b 3
QCMATRIX q
 x x 1
 x b 1
 b x 1
ENDATA
"""

function read_lp(path)
    m = MOI.FileFormats.LP.Model()
    MOI.read_from_file(m, path)
    return m
end

function verify_grid(path, d)
    m = read_lp(path)
    x, k, b = [MOI.get(m, MOI.VariableIndex, s) for s in ("x", "k", "b")]
    @test MOI.get(m, MOI.ObjectiveSense()) == MOI.MAX_SENSE
    @test MOI.get(m, MOI.NumberOfVariables()) == 3
    for v in (x, k)
        @test MOI.is_valid(m, MOI.ConstraintIndex{MOI.VariableIndex,MOI.Integer}(v.value))
    end
    @test MOI.is_valid(m, MOI.ConstraintIndex{MOI.VariableIndex,MOI.ZeroOne}(b.value))
    lo, hi = cld(-64d, 100), fld(126d, 100)
    @test MOI.Utilities.get_bounds(m, Float64, x) == (lo, hi)
    @test MOI.Utilities.get_bounds(m, Float64, k) == (-2, 2)
    rows = [(MOI.get(m, MOI.ConstraintFunction(), ci), MOI.get(m, MOI.ConstraintSet(), ci))
        for (F, S) in MOI.get(m, MOI.ListOfConstraintTypesPresent()) if F != MOI.VariableIndex
        for ci in MOI.get(m, MOI.ListOfConstraintIndices{F,S}())]
    @test length(rows) == 3
    for (f, s) in rows
        @test isinteger(MOI.constant(s))
        poly = convert(MOI.ScalarQuadraticFunction{Float64}, f)
        @test all(t -> isinteger(t.coefficient), poly.affine_terms)
        @test all(t -> isinteger(t.coefficient / (t.variable_1 == t.variable_2 ? 2 : 1)), poly.quadratic_terms)
    end
    F = MOI.get(m, MOI.ObjectiveFunctionType())
    objective = MOI.get(m, MOI.ObjectiveFunction{F}())
    for z in lo:hi, i in -2:2, flag in 0:1
        original = z // d
        point = Dict(x => z, k => i, b => flag)
        value(f) = MOI.Utilities.eval_variables(v -> point[v], m, f)
        @test value(objective) ≈ 5//4 + original/8 + 2i + original^2 + 3original*flag
        feasible = original/10 + i + original^2 + 2original*flag <= 7//10 &&
            -3 <= 6original + 12i <= 7
        @test feasible == all(rows) do (f, s)
            s isa MOI.LessThan ? value(f) <= s.upper : value(f) >= s.lower
        end
    end
end

@testset "LP and MPS discretization" begin
    mktempdir() do dir
        for (ext, source) in (("lp", LP), ("MPS", MPS))
            input = joinpath(dir, "mixed.case.$ext")
            write(input, source)
            for d in (1, 4, 10)
                scale = 10d^2
                path = main([input, string(d), string(scale)])
                @test path == joinpath(dir, "mixed.case_$d.lp")
                @test readline(path) == "\\ Original instance: mixed.case.$ext, discretization factor: $d, scaling factor: $scale"
                objective = readlines(path)[3]
                @test occursin("x^2", objective) && endswith(objective, " + 1.25")
                verify_grid(path, d)
            end
            @test read(input, String) == source
        end
        input = joinpath(dir, "keyword.mps")
        write(input, replace(MPS, r"\bk\b" => "General"))
        m = read_lp(main([input, "1", "10"]))
        v = MOI.get(m, MOI.VariableIndex, "_General")
        @test MOI.is_valid(m, MOI.ConstraintIndex{MOI.VariableIndex,MOI.Integer}(v.value))
    end
end

function fixture(path, rows; objective = "x", bounds = "x free")
    write(path, "Minimize\n obj: $objective\nSubject To\n$rows\nBounds\n$bounds\nEnd\n")
    return path
end

@testset "Exact coefficients, row GCD, and discard" begin
    mktempdir() do dir
        input = joinpath(dir, "exact.lp")
        # Combine duplicate terms, move row constants, and tighten a negative bound.
        fixture(input, " tight: 0.1 x + 0.2 x + 0.5 >= -0.2\n square: [ 0.2 x^2 ] <= 1.1")
        output = main([input, "1", "10"])
        @test occursin("tight: 1 x >= -2", read(output, String))
        @test occursin("square: [ 1 x^2 ] <= 5", read(output, String))
        @test occursin("x free", read(output, String))
        # A decimal scale and integers outside the exactly representable Float64 range.
        fixture(input, " big: 18014398509481986 x + 2 y <= 8")
        @test main([input, "1", "0.5"]) == output
        @test occursin("9007199254740993 x", read(output, String))
        saved = read(output)
        for (row, fraction) in (
            (" bad: 0.10000000000000000000001 x <= 1", "10000000000000000000001//10000000000000000000000"),
            (" bad: x <= 0.33", "33//10"),
            (" bad: [ 0.05 x^2 ] <= 1", "1//2"),
        )
            fixture(input, row)
            err = try
                main([input, "1", "10"])
                nothing
            catch e
                e
            end
            @test err isa ErrorException
            @test occursin("bad", sprint(showerror, err))
            @test occursin(fraction, sprint(showerror, err))
            @test read(output) == saved
        end
        fixture(input, " c: 3 x >= 0"; objective = "x + 1e-40")
        recurring = read(main([input, "3", "1"]), String)
        @test occursin("0." * "3"^34 * " x", recurring)
        @test occursin("0." * "0"^39 * "1", recurring)

        fixture(input, " ok: x >= 0")
        @test_throws ErrorException main([input, "4", "1"])
        @test !isfile(joinpath(dir, "exact_4.lp"))
        for (grid, scale) in (("0", "1"), ("1.5", "1"), ("2", "0"), ("2", "-1"), ("2", "NaN"))
            @test_throws ArgumentError main([input, grid, scale])
        end
        write(input, "Minimize\n obj: x\nSubject To\nSOS\n choices: S1:: x:1 y:2\nEnd\n")
        @test_throws ErrorException main([input, "1", "1"])
        @test read(output) == saved
    end
end

@testset "An empty grid produces an infeasible LP" begin
    mktempdir() do dir
        input = joinpath(dir, "empty.lp")
        for (rows, bounds) in ((" tautology: 0 = 0", "x = 0.1"),
                                (" impossible: 8 x = 1", "x free"),
                                (" impossible: x - x <= -1", "x free"))
            fixture(input, rows; bounds)
            m = read_lp(main([input, "4", "1"]))
            x = MOI.get(m, MOI.VariableIndex, "x")
            for (S, bound) in ((MOI.LessThan{Float64}, 0), (MOI.GreaterThan{Float64}, 1))
                ci = only(MOI.get(m, MOI.ListOfConstraintIndices{MOI.ScalarAffineFunction{Float64},S}()))
                @test MOI.constant(MOI.get(m, MOI.ConstraintSet(), ci)) == bound
                @test convert(MOI.VariableIndex, MOI.get(m, MOI.ConstraintFunction(), ci)) == x
            end
        end
    end
end

@testset "Round normalized coefficients and bounds before scaling" begin
    mktempdir() do dir
        input = joinpath(dir, "noisy.lp")
        # Coefficients from row e2 of inst.lp, with both signs of the smaller term.
        fixture(input, " e2: 0.009259259259 x3 - 0.01851851852 x4 - 0.009259259259 x5 = 0";
                objective = "x3", bounds = "x3 free")
        output = main([input, "10", "1000000", "6"])
        @test endswith(readline(output), ", precision: 6")
        @test occursin("1 x3 - 2 x4 - 1 x5 = 0", read(output, String))
        main([input, "10", "10000000000", "10"])
        @test occursin("5000000000 x3 - 10000000001 x4 - 5000000000 x5 = 0", read(output, String))

        # After grid substitution, the square is the smallest term (0.05).
        fixture(input, " mixed: 0.19 x + 0.12 x + z - z + 0.5 + [ -0.2 x^2 + 0.5 x * y ] <= 0.661")
        mixed = read(main([input, "2", "10", "0"]), String)
        @test occursin("3 x + [ -1 x^2 + 2 x * y ] <= 3", mixed)

        fixture(input, " noisy_rhs: 2 x + 0.5 = 2.5000000001\n ties: x - 2.5 y + 3.5 z >= -2.5")
        output = main([input, "1", "100", "0"])
        saved = read(output, String)
        @test occursin("noisy_rhs: 1 x = 1", saved)
        @test occursin("ties: 1 x - 2 y + 4 z >= -2", saved)
        for row in (" bad: x + 1.25 y <= 2", " bad: x <= 1.25")
            fixture(input, row)
            @test_throws "scaled row 'bad' contains fractional value 25//2" main([input, "1", "10", "2"])
            @test read(output, String) == saved
        end
        for invalid in ("-1", "1.5")
            @test_throws ArgumentError main([input, "1", "10", invalid])
        end

        # Cancellation leaves a constant constraint, even when its bound is noisy.
        fixture(input, " ok: x - x <= 0.001\n impossible: x - x >= 0.001")
        constants = read(main([input, "1", "1", "0"]), String)
        @test !occursin("ok:", constants)
        @test occursin("impossible_lb: 1 x >= 1", constants)
        @test occursin("impossible_ub: 1 x <= 0", constants)

        # Round both bounds of an MPS ranged row, and verify the grid and objective.
        input = joinpath(dir, "mixed.mps")
        write(input, MPS)
        verify_grid(main([input, "10", "1000000", "6"]), 10)
    end
end

end # module
