# Compares values that don't depend on the H¹ basis with the reference in
# test/data/invariants-reference.toml. The fixtures, the computed values and the
# generator for the reference are in test/invariants/.

using Test
using TOML
using CyclingSignatures

include("invariants/fixtures.jl")
include("invariants/invariants.jl")

const REFERENCE = TOML.parsefile(joinpath(TEST_DATA_DIR, "invariants-reference.toml"))

# Births of loops that close exactly are rounding noise (about 1e-16), hence the
# absolute tolerance.
const BIRTH_RTOL = 1e-10
const BIRTH_ATOL = 1e-12

births_match(a, b) = length(a) == length(b) && all(isapprox.(a, b; rtol=BIRTH_RTOL, atol=BIRTH_ATOL))

@testset "invariant values" begin
    fixtures = invariant_fixtures()

    @testset "reference file" begin
        @test sort(filter(!=("meta"), collect(keys(REFERENCE)))) == sort([f.name for f in fixtures])
        @test REFERENCE["meta"]["fields"] == collect(field_key.(INVARIANT_FIELDS))
        @test REFERENCE["meta"]["backend"] == "DistanceMatrix"
    end

    for fixture in fixtures
        @testset "$(fixture.name)" begin
            expected = REFERENCE[fixture.name]

            # Fixture still matches the reference and is not on a knife edge.
            @test expected["segments"] == [[a, b] for (a, b) in fixture.segments]
            @test expected["r_max"] == r_max(fixture)
            @test check_fixture(fixture) isa NamedTuple

            for (key, value) in complex_invariants(fixture)
                @test (key => value) == (key => expected[key])
            end

            for field in INVARIANT_FIELDS
                @testset "$(field_key(field))" begin
                    computed = field_invariants(fixture, field)
                    reference = expected[field_key(field)]

                    # Each mismatch lists the segment(s), the computed and the reference value.
                    birth_mismatches = [
                        (segment, b, e) for (segment, b, e) in
                        zip(fixture.segments, computed["births"], reference["births"]) if !births_match(b, e)
                    ]
                    @test isempty(birth_mismatches)

                    R = computed["pairwise_ranks"]
                    R_ref = reference["pairwise_ranks"]
                    @test length(R) == length(R_ref)
                    rank_mismatches = [
                        (fixture.segments[i], fixture.segments[j], R[i][j], R_ref[i][j]) for
                        i in eachindex(R, R_ref) for j in eachindex(R[i]) if j >= i && R[i][j] != R_ref[i][j]
                    ]
                    @test isempty(rank_mismatches)
                end
            end
        end
    end
end
