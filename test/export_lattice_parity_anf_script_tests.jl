using Test
import QIPresolve.PresolvingCore as PC

include(joinpath(@__DIR__, "..", "scripts", "export_lattice_parity_anf.jl"))

function anf_test_polynomial_value(line, bits)
    value = false
    for term in split(line, '+')
        product = true
        for factor in split(strip(term), '*')
            factor = strip(factor)
            factor == "1" && continue
            matched = match(r"^x\((\d+)\)$", factor)
            matched === nothing && error("Invalid ANF factor: $factor")
            product &= bits[parse(Int, matched[1]) + 1]
        end
        value ⊻= product
    end
    return value
end

anf_test_equations(text) = filter(line -> !isempty(line) && !startswith(line, "c"), split(text, '\n'))

@testset "Bosphorus export preserves parity equations and variable ordering" begin
    # Deliberately unsorted ids; conjunction storage is symmetric.
    conjunction = falses(3, 3)
    conjunction[1, 3] = conjunction[3, 1] = true
    rows = [
        PC.XorConstraint(BitVector([true, true, false]), true),
        PC.XorConstraint(BitVector([false, true, true]), conjunction, false),
        PC.XorConstraint(falses(3), false),
    ]
    parity = PC.ParityModel(Dict(30 => 1, 10 => 2, 20 => 3), [30, 10, 20], rows)
    io = IOBuffer()
    stats = LatticeParityANF.write_anf(io, parity)
    lines = anf_test_equations(String(take!(io)))
    @test stats == (variables = 3, equations = 2, quadratic_equations = 1)

    # Independently evaluate the serialized equations for every Boolean assignment.
    for assignment in 0:7
        bits = [Bool((assignment >> shift) & 1) for shift in 0:2] # ids 10,20,30
        @test anf_test_polynomial_value(lines[1], bits) == (bits[3] ⊻ bits[1] ⊻ true)
        @test anf_test_polynomial_value(lines[2], bits) ==
              (bits[1] ⊻ bits[2] ⊻ (bits[3] & bits[2]))
    end
end

@testset "Bosphorus export retains constant contradictions" begin
    parity = PC.ParityModel(Dict{PC.VarId, Int}(), Int[], [PC.XorConstraint(falses(0), true)])
    io = IOBuffer()
    @test LatticeParityANF.write_anf(io, parity).equations == 1
    @test anf_test_equations(String(take!(io))) == ["1"]

    empty!(parity.cons)
    parity.infeasible = true
    @test LatticeParityANF.write_anf(io, parity).equations == 1
    @test anf_test_equations(String(take!(io))) == ["1"]

    parity.infeasible = false
    @test LatticeParityANF.write_anf(io, parity).equations == 0
    @test isempty(anf_test_equations(String(take!(io))))
end

@testset "Lattice ANF export runs full presolving before extraction" begin
    mktempdir() do dir
        result = LatticeParityANF.generate_and_export(n = 6, seed = 51000, output_dir = dir)
        @test !result.model.infeasible
        @test result.result.phases_run >= 1
        @test !PC.parity_presolve!(deepcopy(result.model); parity_strategy = :full).changed
        @test isfile(joinpath(dir, "original.lp"))
        @test isfile(joinpath(dir, "presolved.lp"))
        @test length(anf_test_equations(read(result.anf_path, String))) == result.stats.equations
        @test length(readlines(joinpath(dir, "variables.csv"))) == result.stats.variables + 1
        @test occursin("seed = 51000", read(joinpath(dir, "run_info.txt"), String))
    end
end
