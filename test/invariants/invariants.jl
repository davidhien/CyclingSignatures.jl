# Values of a fixture that don't depend on the chosen H¹ basis of the
# comparison space. Requires fixtures.jl.
#
# A cycling matrix A changes to T·A when the basis changes by an invertible T,
# so its entries can't be recorded. These values survive the change:
# - β₁ and the size of the comparison space's complex;
# - birth vectors, the radii where the rank of the signature grows;
# - pairwise ranks R[i, j] = rank([Aᵢ Aⱼ]) = dim(Vᵢ + Vⱼ), where Vᵢ is the
#   column space of Aᵢ. R[i, i] is the dimension of signature i,
#   Vᵢ ⊆ Vⱼ iff R[i, j] == R[j, j], and dim(Vᵢ ∩ Vⱼ) = R[i, i] + R[j, j] - R[i, j].
#
# Over FF{p} this needs T to be invertible mod p, i.e. an integer basis change
# must be unimodular.

using CyclingSignatures

const INVARIANT_FIELDS = (FF{2}, FF{3}, FF{43})
const INVARIANT_BACKEND = Val(:DistanceMatrix)

field_key(::Type{FF{p}}) where {p} = "FF$p"

"""
    rank_ff(M)

Rank of a matrix over a prime field `FF{p}`.
"""
rank_ff(M) = size(colspace_normal_form(M), 2)

"""
    complex_invariants(fixture)

β₁ and the number of vertices (boxes), edges and triangles of the comparison
space's complex.
"""
function complex_invariants(fixture::InvariantFixture)
    cplx = get_comparison_space(fixture.trajectory_space).carrier.cplx
    return Dict{String,Any}(
        "betti_1" => betti_1(fixture.trajectory_space),
        "n_vertices" => length(cplx.cells[0]),
        "n_edges" => length(cplx.cells[1]),
        "n_triangles" => length(cplx.cells[2]),
    )
end

"""
    fixture_signatures(fixture, field)

Cycling signatures of all segments of the fixture, at radius `r_max(fixture)`.
"""
function fixture_signatures(fixture::InvariantFixture, field)
    return [
        cycling_signature(INVARIANT_BACKEND, fixture.trajectory_space, segment, r_max(fixture); field)
        for segment in fixture.segments
    ]
end

"""
    pairwise_ranks(signatures)

The matrix `R[i, j] = rank([Aᵢ Aⱼ])` of the signatures' cycling matrices.
"""
function pairwise_ranks(signatures)
    matrices = cycling_matrix.(signatures)
    n = length(matrices)
    R = zeros(Int, n, n)
    for j in 1:n, i in 1:j
        R[i, j] = R[j, i] = rank_ff(hcat(matrices[i], matrices[j]))
    end
    return R
end

"""
    field_invariants(fixture, field)

Birth vectors (one per segment) and pairwise ranks of the fixture's signatures
over `field`. The pairwise ranks are returned as a vector of rows.
"""
function field_invariants(fixture::InvariantFixture, field)
    signatures = fixture_signatures(fixture, field)
    R = pairwise_ranks(signatures)
    return Dict{String,Any}(
        "births" => [collect(Float64, birth_vector(s)) for s in signatures],
        "pairwise_ranks" => collect.(eachrow(R)),
    )
end

"""
    fixture_invariants(fixture)

All recorded values of a fixture: its segments, the complex invariants, and the
field invariants for every field in `INVARIANT_FIELDS`, keyed by `"FF<p>"`.
"""
function fixture_invariants(fixture::InvariantFixture)
    values = complex_invariants(fixture)
    values["r_max"] = Float64(r_max(fixture))
    values["segments"] = [[a, b] for (a, b) in fixture.segments]
    for field in INVARIANT_FIELDS
        values[field_key(field)] = field_invariants(fixture, field)
    end
    return values
end
