using CanonicalMoments, ModelingToolkit
using OUQBase
using DiscreteMeasures: ProductDiscreteMeasure, expectation, support
using Symbolics: Symbolics, ≲, ≳

include(joinpath(@__DIR__, "..", "..", "Problems", "all_problems.jl"))

name = "Flood full independent"
ouq_sys = probability_canonical_moments_problems[name]
ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())

objective_f = ouq_prob.debug_info[:objective_f]
obj_val = objective_f(
    [
        0.1
        0.1
        0.1
        0.2
        0.2
        0.2
        0.3
        0.3
        0.3
        0.4
        0.4
        0.4
    ],
    [],
)

@test isapprox(obj_val, 0.6897, atol = 0.01)

@testset "Canonical moments probability predicate" begin
    @variables x y z
    for (expr, at_boundary) in (
            (x ≳ 0.5, true), (x ≲ 0.5, true), (x > 0.5, false),
            (x < 0.5, false), (x ~ 0.5, true),
        )
        condition = Symbolics.value(OUQBase.boolean_probability_event(expr))
        predicate = OUQBase.canonical_moments_probability_predicate(condition, [x])
        @test predicate(0.5) === at_boundary
        for point in (prevfloat(0.5), 0.5, nextfloat(0.5), -0.0, NaN)
            @test predicate(point) === Symbolics.evaluate(condition, Dict(x => point))
        end
    end

    for (condition, vars, points) in (
            (Symbolics.value(x + y + z >= 0.5), [x, y, z], ([1.0e20, 0.5, -1.0e20], [1.0, 0.5, -1.0])),
            (x^2 ~ 0.25, [x], (-0.5, 0.5)),
            (sin(x) < 0.0, [x], (-0.5, 0.5)),
        )
        predicate = OUQBase.canonical_moments_probability_predicate(condition, vars)
        for point in points
            @test predicate(point) === Symbolics.evaluate(condition, Dict(vars .=> point))
        end
    end
    @test OUQBase.canonical_moments_probability_predicate(true, [])(()) === true
    invalid = Symbolics.value(x^0.5 > 0)
    @test_throws DomainError OUQBase.canonical_moments_probability_predicate(invalid, [x])(-1.0)
end

struct CountingPower <: Real
    value::Float64
    calls::Base.RefValue{Int}
end

Base.hash(x::CountingPower, h::UInt) = hash(x.value, hash(objectid(x.calls), h))
Base.isequal(x::CountingPower, y::CountingPower) = isequal(x.value, y.value) && x.calls === y.calls

function Base.:^(x::CountingPower, y::CountingPower)
    x.calls[] += 1
    return CountingPower(x.value^y.value, x.calls)
end

Base.:<(x::Float64, y::CountingPower) = x < y.value

@testset "Stenger probability oracle with shared call nodes" begin
    vars = @random_variables begin
        Independent(Q, bounds = (0.0, 1.0))
    end
    expr = Q
    for _ in 1:12
        expr = expr^expr
    end
    condition = Symbolics.value(expr > 0.95)
    predicate = OUQBase.canonical_moments_probability_predicate(condition, [Q])
    point = 0.75
    calls = Ref(0)
    @test predicate(CountingPower(point, calls)) === Symbolics.evaluate(condition, Dict(Q => point))
    @test calls[] == 12

    aset = AdmissibleSet(vars, [𝔼(Q) ~ 0.4])
    sys = OUQSystem(;
        objective = ℙ(condition), admissible_set = aset,
        reduction_alg = StengerCanonicalMoments(), parameters = Num[],
    )
    prob = OUQProblem(sys, OptimizationModel(), Oracle())
    candidate = prob.optim_model.u0
    law = DiscreteMeasureTransform1(only(values(raw_moments_map(sys))))(candidate)
    expected = expectation(point -> Symbolics.evaluate(condition, Dict(Q => point)), law)
    @test prob.optim_model.f(candidate, ()) === expected
end

@testset "Stenger probability oracle parameter substitution" begin
    vars = @random_variables begin
        Independent(Q, bounds = (0.0, 1.0))
        Independent(R, bounds = (0.0, 1.0))
    end
    @parameters threshold = 0.5
    aset = AdmissibleSet(vars, [𝔼(Q) ~ 0.4, 𝔼(R) ~ 0.45])
    sys = OUQSystem(;
        objective = ℙ(2Q + R ≳ threshold), admissible_set = aset,
        reduction_alg = StengerCanonicalMoments(), parameters = [threshold],
    )
    default = OUQProblem(sys, OptimizationModel(), Oracle())
    candidate = default.optim_model.u0
    transforms = map(DiscreteMeasureTransform1, values(raw_moments_map(sys)))
    joint = ProductDiscreteMeasure(
        [f(row) for (f, row) in zip(transforms, eachrow(transpose(reshape(candidate, 2, 2))))],
    )
    boundary = let (q, r) = first(support(joint))
        2q + r
    end
    for cutoff in (nothing, prevfloat(boundary), boundary, nextfloat(boundary))
        problem = if isnothing(cutoff)
            default
        else
            OUQProblem(sys, OptimizationModel(), Oracle(); parammap = Dict(threshold => cutoff))
        end
        condition = problem.debug_info[:obj_expression]
        legacy = expectation(joint) do point
            Symbolics.evaluate(condition, Dict([Q, R] .=> point))
        end
        numeric = expectation(point -> 2point[1] + point[2] >= something(cutoff, 0.5), joint)
        @test problem.debug_info[:objective_f](candidate, ()) === legacy === numeric
    end
end
