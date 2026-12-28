using OUQBase
using Symbolics
using Test

vars = @random_variables begin
    Independent(q, bounds = (0.0, 4.0))
end
aset = AdmissibleSet(vars, [𝔼(q) ~ 1.5])
sys = OUQSystem(;
    objective = 𝔼(q^2), admissible_set = aset,
    reduction_alg = StengerCanonicalMoments(;
        support_alg = PolyRootsSupportAlg(),
        weight_alg = PolyWeightAlg(),
    ),
    parameters = [],
)
p2 = first(only(values(p_free_map(sys))))

for pin in (0.25, 1.5)
    prob = OUQProblem(sys, OptimizationModel(), Symbolic(); constraints = [p2 ~ pin]).optim_model
    @test prob.lb[1] == 0.0
    @test prob.ub[1] == 1.0
    @test prob.lcons == prob.ucons == [0.0]
    u = copy(prob.u0)
    u[1] = pin
    @test only(prob.f.cons(u, prob.p)) == 0.0
    if pin == 0.25
        @test prob.f(u, prob.p) ≈ 3.1875
    else
        u[1] = prob.ub[1]
        @test only(prob.f.cons(u, prob.p)) != 0.0
    end
end
