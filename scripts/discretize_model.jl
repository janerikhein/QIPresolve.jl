#!/usr/bin/env julia

if abspath(PROGRAM_FILE) == @__FILE__
    pushfirst!(LOAD_PATH, normpath(joinpath(@__DIR__, "..")))
end

module DiscretizeModel

import MathOptInterface as MOI
import MathOptInterface.FileFormats as FF

const USAGE = """
Usage: julia scripts/discretize_model.jl MODEL.{lp,mps} GRID_FACTOR COEFFICIENT_SCALE [PRECISION]

Replace each continuous variable x by z/GRID_FACTOR for integer z.
Keep existing integer and binary variables in their original units.
Both factors must be positive. GRID_FACTOR must be an integer.
With PRECISION, divide each grid-substituted row by its smallest absolute
nonzero polynomial coefficient. Round its coefficients and shifted finite
bounds to PRECISION decimal places (nearest, ties to even) before scaling.
PRECISION must be a nonnegative integer. Omit it for exact scaling.
Scale each row, check its coefficients and bounds for integrality, then divide
by the coefficient GCD and round its bounds inward. On success, write
MODEL_GRID_FACTOR.lp beside the input. A fractional scaled row exits with status 1.
Quadratic MPS rows use MathOptInterface's default (Gurobi QCMATRIX) convention.
"""

# A coefficient type for MOI's LP and MPS readers. Parsing the source tokens
# directly keeps decisions such as 0.1 * 10 == 1 exact, even for long decimals.
struct Exact <: Real
    value::Rational{BigInt}
end

function Base.tryparse(::Type{Exact}, token::AbstractString)
    m = match(r"^([+-]?)([0-9]*)(?:\.([0-9]*))?(?:[eE]([+-]?[0-9]+))?\z", token)
    isnothing(m) && return nothing
    sign, whole, trailing, exponent = m.captures
    fraction = something(trailing, "")
    digits = whole * fraction
    isempty(digits) && return nothing
    mantissa = parse(BigInt, sign * digits)
    power = parse(Int, something(exponent, "0")) - length(fraction)
    return Exact(mantissa * (big(10) // 1)^power)
end

function Base.parse(::Type{Exact}, token::AbstractString)
    result = tryparse(Exact, token)
    isnothing(result) && throw(ArgumentError("Invalid decimal: $token"))
    return result
end

Base.promote_rule(::Type{Exact}, ::Type{T}) where {T<:Integer} = Exact
Base.:+(x::Exact, y::Exact) = Exact(x.value + y.value)
Base.:-(x::Exact, y::Exact) = Exact(x.value - y.value)
Base.:-(x::Exact) = Exact(-x.value)
Base.:*(x::Exact, y::Exact) = Exact(x.value * y.value)
Base.:/(x::Exact, y::Exact) = Exact(x.value / y.value)
Base.:(==)(x::Exact, y::Exact) = x.value == y.value
Base.:<(x::Exact, y::Exact) = x.value < y.value
Base.:<=(x::Exact, y::Exact) = x.value <= y.value
Base.hash(x::Exact, h::UInt) = hash(x.value, h)
Base.isfinite(x::Exact) = isfinite(x.value)
Base.typemin(::Type{Exact}) = Exact(typemin(Rational{BigInt}))
Base.typemax(::Type{Exact}) = Exact(typemax(Rational{BigInt}))

# MOI's LP reader supplies the implicit nonnegative bound as a Float64 zero.
function MOI.add_constraint(model::FF.LP.Model{Exact}, x::MOI.VariableIndex, s::MOI.GreaterThan{Float64})
    return MOI.add_constraint(model, x, MOI.GreaterThan(Exact(s.lower)))
end

function FF.LP._print_shortest(io::IO, x::Exact)
    r = x.value
    den = denominator(r)
    isone(den) && return print(io, numerator(r))

    twos = trailing_zeros(den)
    rest = den >> twos
    fives = 0
    while iszero(rem(rest, 5))
        rest ÷= 5
        fives += 1
    end
    places = max(twos, fives)
    if !isone(rest)
        # A recurring decimal can only occur in the objective. Round once,
        # using integer arithmetic, to 34 significant decimal digits.
        exponent = ndigits(numerator(r)) - ndigits(den)
        exponent -= abs(r) < (big(10) // 1)^exponent
        places = 33 - exponent
    end
    scaled = round(BigInt, abs(r) * (big(10) // 1)^places)
    r < 0 && print(io, '-')
    if places <= 0
        print(io, scaled * big(10)^(-places))
    else
        digits = lpad(string(scaled), places + 1, '0')
        print(io, digits[1:end-places], '.', digits[end-places+1:end])
    end
    return
end

const RowSet = Union{MOI.EqualTo{Exact}, MOI.GreaterThan{Exact}, MOI.LessThan{Exact}, MOI.Interval{Exact}}
const Quadratic = MOI.ScalarQuadraticFunction{Exact}
const Var = MOI.VariableIndex

# An MPS column called "general", for example, becomes an LP section header
# when the writer lists it on its own line in the integer declarations.
const LP_KEYWORDS = Set(split("""
    min minimize minimise minimum max maximize maximise maximum st st. s.t.
    subject such that to bound bounds free inf infinity general generals gen
    integer integers int bin binary binaries semi semis semi-continuous sos end
    """))
lp_name(name) = lowercase(name) in LP_KEYWORDS ? "_" * name : name

# SCIP's LP reader requires the exponent next to the variable and accepts an
# objective offset at the end of the expression. MOI normally writes "x ^ 2"
# and puts the offset first. Use the syntax accepted by both readers.
function FF.LP._write_function(io::IO, model::FF.LP.Model{Exact}, f::Quadratic,
                               names::Dict{Var,String}; print_half::Bool = true)
    affine = MOI.ScalarAffineFunction(f.affine_terms, zero(Exact))
    FF.LP._write_function(io, model, affine, names)
    has_terms = !isempty(f.affine_terms)
    if !isempty(f.quadratic_terms)
        print(io, has_terms ? " + [ " : "[ ")
        for (i, t) in enumerate(f.quadratic_terms)
            square = t.variable_1 == t.variable_2
            coefficient = square ? t.coefficient / 2 : t.coefficient
            print_half && (coefficient *= 2)
            if i > 1
                print(io, coefficient < 0 ? " - " : " + ")
                coefficient = abs(coefficient)
            end
            FF.LP._print_shortest(io, coefficient)
            print(io, " ", names[t.variable_1])
            print(io, square ? "^2" : " * " * names[t.variable_2])
        end
        print(io, print_half ? " ]/2" : " ]")
        has_terms = true
    end
    if !has_terms
        FF.LP._print_shortest(io, f.constant)
    elseif !iszero(f.constant)
        print(io, f.constant < 0 ? " - " : " + ")
        FF.LP._print_shortest(io, abs(f.constant))
    end
    return
end

row_bounds(s::MOI.EqualTo) = (s.value, s.value)
row_bounds(s::MOI.Interval) = (s.lower, s.upper)
row_bounds(s::MOI.GreaterThan) = (s.lower, typemax(Exact))
row_bounds(s::MOI.LessThan) = (typemin(Exact), s.upper)

function named_row!(model, name, func, set)
    ci = MOI.add_constraint(model, func, set)
    MOI.set(model, MOI.ConstraintName(), ci, lp_name(name))
    return
end

function add_contradiction!(model, name)
    # A pair of rows also works in LP readers that forbid constant-only rows.
    vars = MOI.get(model, MOI.ListOfVariableIndices())
    x = if isempty(vars)
        first(MOI.add_constrained_variable(model, MOI.Integer()))
    else
        first(vars)
    end
    f = convert(MOI.ScalarAffineFunction{Exact}, x)
    named_row!(model, name * "_lb", f, MOI.GreaterThan(Exact(1)))
    named_row!(model, name * "_ub", f, MOI.LessThan(Exact(0)))
end

function copy_variables!(output, input, grid)
    mapping = Dict{Var,Tuple{Var,BigInt}}()
    empty_domain = false
    for x in MOI.get(input, MOI.ListOfVariableIndices())
        binary = MOI.is_valid(input, MOI.ConstraintIndex{Var,MOI.ZeroOne}(x.value))
        integer = MOI.is_valid(input, MOI.ConstraintIndex{Var,MOI.Integer}(x.value))
        factor = binary || integer ? big(1) : grid
        z, _ = MOI.add_constrained_variable(output, binary ? MOI.ZeroOne() : MOI.Integer())
        mapping[x] = (z, factor)
        MOI.set(output, MOI.VariableName(), z, lp_name(MOI.get(input, MOI.VariableName(), x)))
        lb, ub = MOI.Utilities.get_bounds(input, Exact, x)
        lower = ceil(lb.value * factor)
        upper = floor(ub.value * factor)
        if binary
            lower, upper = max(lower, 0), min(upper, 1)
        end
        if lower > upper || lower == Inf || upper == -Inf
            empty_domain = true
        else
            isfinite(lower) && MOI.add_constraint(output, z, MOI.GreaterThan(Exact(lower)))
            isfinite(upper) && MOI.add_constraint(output, z, MOI.LessThan(Exact(upper)))
        end
    end
    empty_domain && add_contradiction!(output, "empty_grid_domain")
    return mapping
end

function substitute(func, mapping)
    f = convert(Quadratic, func)
    transformed = zero(Quadratic)
    transformed.constant = f.constant
    for t in f.affine_terms
        z, factor = mapping[t.variable]
        push!(transformed.affine_terms, MOI.ScalarAffineTerm(t.coefficient / factor, z))
    end
    for t in f.quadratic_terms
        z, dz = mapping[t.variable_1]
        w, dw = mapping[t.variable_2]
        coefficient = t.coefficient / (dz * dw)
        push!(transformed.quadratic_terms, MOI.ScalarQuadraticTerm(coefficient, z, w))
    end
    MOI.Utilities.canonicalize!(transformed)
    return transformed
end

function require_integer(value, row)
    isinteger(value) || error("Discarded instance: scaled row '$row' contains fractional value $value")
    return numerator(value)
end

# MOI stores twice the polynomial coefficient of a square.
moi_multiplier(t::MOI.ScalarQuadraticTerm) = t.variable_1 == t.variable_2 ? 2 : 1
polynomial_coefficient(t::MOI.ScalarAffineTerm) = t.coefficient.value
polynomial_coefficient(t::MOI.ScalarQuadraticTerm) = t.coefficient.value / moi_multiplier(t)

function round_normalized_row!(f, lb, ub, decimal_factor)
    # Canonicalization in substitute has combined duplicates and removed zeros.
    terms = Iterators.flatten((f.affine_terms, f.quadratic_terms))
    smallest = minimum(t -> abs(polynomial_coefficient(t)), terms)
    rounded(x) = round(BigInt, x * decimal_factor / smallest) // decimal_factor

    map!(f.affine_terms, f.affine_terms) do t
        MOI.ScalarAffineTerm(Exact(rounded(polynomial_coefficient(t))), t.variable)
    end
    map!(f.quadratic_terms, f.quadratic_terms) do t
        coefficient = moi_multiplier(t) * rounded(polynomial_coefficient(t))
        MOI.ScalarQuadraticTerm(Exact(coefficient), t.variable_1, t.variable_2)
    end
    return (isfinite(lb) ? rounded(lb) : lb, isfinite(ub) ? rounded(ub) : ub)
end

function copy_row!(output, input, ci, mapping, scale, decimal_factor)
    name = MOI.get(input, MOI.ConstraintName(), ci)
    isempty(name) && (name = "row_$(ci.value)")
    f = substitute(MOI.get(input, MOI.ConstraintFunction(), ci), mapping)
    lower, upper = row_bounds(MOI.get(input, MOI.ConstraintSet(), ci))
    lb = (lower - f.constant).value
    ub = (upper - f.constant).value
    f.constant = zero(Exact)
    if !isnothing(decimal_factor)
        if isempty(f.affine_terms) && isempty(f.quadratic_terms)
            lb <= 0 <= ub || add_contradiction!(output, name)
            return
        end
        lb, ub = round_normalized_row!(f, lb, ub, decimal_factor)
    end
    lb *= scale.value
    ub *= scale.value
    for bound in (lb, ub)
        isfinite(bound) && require_integer(bound, name)
    end
    isone(scale) || (f = MOI.Utilities.operate!(*, Exact, f, scale))
    divisor = big(0)
    for t in Iterators.flatten((f.affine_terms, f.quadratic_terms))
        divisor = gcd(divisor, require_integer(polynomial_coefficient(t), name))
    end
    if iszero(divisor)
        lb <= 0 <= ub || add_contradiction!(output, name)
        return
    end
    lb, ub = ceil(lb / divisor), floor(ub / divisor)
    if lb > ub || lb == Inf || ub == -Inf
        add_contradiction!(output, name)
        return
    end
    divisor > 1 && (f = MOI.Utilities.operate!(/, Exact, f, Exact(divisor)))
    if lb == ub
        named_row!(output, name, f, MOI.EqualTo(Exact(lb)))
    else
        ranged = isfinite(lb) && isfinite(ub)
        isfinite(lb) && named_row!(output, ranged ? name * "_lb" : name, f, MOI.GreaterThan(Exact(lb)))
        isfinite(ub) && named_row!(output, ranged ? name * "_ub" : name, f, MOI.LessThan(Exact(ub)))
    end
    return
end

function discretize(input, grid, scale, precision::Union{Nothing,Integer} = nothing)
    if !isnothing(precision) && precision < 0
        throw(ArgumentError("Precision must be a nonnegative integer"))
    end
    decimal_factor = isnothing(precision) ? nothing : big(10)^precision
    output = FF.LP.Model(coefficient_type = Exact)
    mapping = copy_variables!(output, input, grid)
    F = MOI.get(input, MOI.ObjectiveFunctionType())
    objective = substitute(MOI.get(input, MOI.ObjectiveFunction{F}()), mapping)
    MOI.set(output, MOI.ObjectiveSense(), MOI.get(input, MOI.ObjectiveSense()))
    MOI.set(output, MOI.ObjectiveFunction{Quadratic}(), objective)
    for (F, S) in MOI.get(input, MOI.ListOfConstraintTypesPresent())
        if F == Var && (S <: RowSet || S == MOI.Integer || S == MOI.ZeroOne)
            continue
        end
        (F <: Union{MOI.ScalarAffineFunction{Exact},Quadratic} && S <: RowSet) ||
            error("Unsupported constraint type: $F in $S")
        for ci in MOI.get(input, MOI.ListOfConstraintIndices{F,S}())
            copy_row!(output, input, ci, mapping, scale, decimal_factor)
        end
    end
    return output
end

function main(args)
    if args in (["--help"], ["-h"])
        print(USAGE)
        return
    end
    length(args) in (3, 4) || throw(ArgumentError(USAGE))
    path, grid_text, scale_text = args
    stem, ext = splitext(path)
    format = get(Dict(".lp" => FF.FORMAT_LP, ".mps" => FF.FORMAT_MPS), lowercase(ext), nothing)
    isnothing(format) && throw(ArgumentError("Expected an .lp or .mps input file: $path"))
    grid = tryparse(BigInt, grid_text)
    (isnothing(grid) || grid <= 0) && throw(ArgumentError("Grid factor must be a positive integer"))
    scale = parse(Exact, scale_text)
    scale > 0 || throw(ArgumentError("Coefficient scale must be positive"))
    precision = length(args) == 4 ? parse(Int, args[4]) : nothing
    input = FF.Model(; format, coefficient_type = Exact)
    MOI.read_from_file(input, path)
    output = discretize(input, grid, scale, precision)

    destination = "$(stem)_$(grid).lp"
    mktemp(dirname(abspath(destination))) do tmp, io
        filename = escape_string(basename(path))
        print(io, "\\ Original instance: $filename, discretization factor: $grid, scaling factor: $scale_text")
        !isnothing(precision) && print(io, ", precision: $precision")
        println(io)
        write(io, output)
        close(io)
        Base.Filesystem.rename(tmp, destination)
    end
    println(destination)
    return destination
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    try
        DiscretizeModel.main(ARGS)
    catch err
        err isa InterruptException && rethrow()
        println(stderr, sprint(showerror, err))
        exit(1)
    end
end
