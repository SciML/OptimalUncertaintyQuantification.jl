using SciMLTesting, OUQBase, JET, Test
using OUQBase: Symbolics

# CanonicalMoments algorithms reexported so OUQBase users need not depend on
# CanonicalMoments directly; documented at CanonicalMoments.
const CANONICAL_MOMENTS_REEXPORTS = (
    :EigvalSupportAlg,
    :EigvecWeightAlg,
    :PolyRootsSupportAlg,
    :PolyWeightAlg,
)

run_qa(
    OUQBase;
    explicit_imports = true,
    ei_kwargs = (;
        # Explicit imports of names that are non-public in the upstream majors OUQBase
        # actually resolves (public declarations landed in later majors that [compat]
        # excludes).
        #   :BasicSymbolic/:Operator/:term - SymbolicUtils
        #   :value                         - Symbolics
        all_explicit_imports_are_public = (;
            ignore = (:BasicSymbolic, :Operator, :term, :value),
        ),
        # Non-public qualified accesses into upstream packages; still non-public in the
        # resolved upstream majors:
        #   :BasicSymbolic/:isbinop/:promote_symtype - SymbolicUtils
        #   :evaluate                                - Symbolics
        #   :NoAD/:NullParameters                    - SciMLBase
        # getdefault is accessed via its owner ModelingToolkitBase (public there).
        # Inequality leq/geq discrimination uses public ≲/≳ constructors' relational_op.
        all_qualified_accesses_are_public = (;
            ignore = (
                :BasicSymbolic, :NoAD, :NullParameters, :evaluate,
                :isbinop, :promote_symtype,
            ),
        ),
    ),
    reexports_allow = CANONICAL_MOMENTS_REEXPORTS,
)

function check_numeric_predicate(predicate::F, point) where {F}
    JET.@test_opt target_modules = (OUQBase,) predicate(point)
    @test predicate(point) === true
    return @test (@allocated predicate(point)) == 0
end

@testset "Canonical moments numeric predicate inference" begin
    @random_variables begin
        Independent(Q, bounds = (0.0, 1.0))
        Independent(R, bounds = (0.0, 1.0))
    end
    event = Symbolics.value(Q + R >= 0.5)
    predicate = OUQBase.canonical_moments_probability_predicate(event, [Q, R])
    check_numeric_predicate(predicate, [0.3, 0.2])
end
