const LSQR_TOL = 1e-11

struct H1
    # The columns of D0 (and the entries of circular coordinates) follow the
    # vertex order of the complex that D0 and D1 come from.
    generatorMatrix::SparseMatrixCSC{Int,Int} # of first cohomology, columns are generators
    D0::SparseMatrixCSC{Int,Int} # first COboundary matrix
    D1::SparseMatrixCSC{Int,Int} # second COboundary matrix
end

"""
    H1(D0, D1)

First cohomology of the complex with coboundary matrices `D0` and `D1`, with an
integer basis computed by `firstCohomology`.
"""
H1(D0::SparseMatrixCSC{Int,Int}, D1::SparseMatrixCSC{Int,Int}) = H1(firstCohomology(D0, D1), D0, D1)

function betti_1(h::H1)
    return size(h.generatorMatrix,2)
end

function coboundaryMatrix(h::H1, i)
    if i == 0
        return h.D0
    elseif i == 1
        return h.D1
    end
    error("Not defined")
end

function generatorMatrix(h::H1)
    return h.generatorMatrix
end

"""
    norms(h::H1, A=I; LSQR_ATOL=LSQR_TOL, LSQR_RTOL=LSQR_TOL)

ℓ2 norms of the harmonic representatives of the generators `h.generatorMatrix * A`,
as a 1×β₁ matrix.
"""
norms(h::H1, A=I; kwargs...) = mapslices(norm, harmonicCocycles(h, A; kwargs...), dims=1)

"""
    harmonicCocycles(h::H1, A=I; LSQR_ATOL=LSQR_TOL, LSQR_RTOL=LSQR_TOL)

Real cocycles cohomologous to the generators `h.generatorMatrix * A` that are
orthogonal to the image of `h.D0` (up to the least-squares tolerance), as columns.
"""
function harmonicCocycles(h::H1, A=I; LSQR_ATOL = LSQR_TOL, LSQR_RTOL = LSQR_TOL)
    liftMatrix = liftOfCircleValuedFunction(h, A; LSQR_ATOL, LSQR_RTOL)
    return h.D0 * liftMatrix' + h.generatorMatrix * A
end

"""
    circularCoordinates(h::H1, A=I; LSQR_ATOL=LSQR_TOL, LSQR_RTOL=LSQR_TOL)

Circle-valued functions on the vertices, one per generator of
`h.generatorMatrix * A`. Row `i` of the result holds the values in [0, 1) of the
function for generator `i`, in the vertex order of `h.D0`. The matrix `A`
changes the basis of the generators; the default keeps the stored basis.
"""
function circularCoordinates(h::H1, A=I; LSQR_ATOL = LSQR_TOL, LSQR_RTOL = LSQR_TOL)
    coord = liftOfCircleValuedFunction(h, A; LSQR_ATOL, LSQR_RTOL)
    return mod.(coord, 1)
end

"""
    liftOfCircleValuedFunction(h::H1, A=I; LSQR_ATOL=LSQR_TOL, LSQR_RTOL=LSQR_TOL)

Real-valued lifts of the circular coordinates: row `i` holds the least-squares
solution `f` of `h.D0 * f = -c` for the generator `c` of `h.generatorMatrix * A`
with index `i`, in the vertex order of `h.D0`. This is useful for example to
compute the norm of a generator.
"""
function liftOfCircleValuedFunction(h::H1, A=I; LSQR_ATOL = LSQR_TOL, LSQR_RTOL = LSQR_TOL)
    # TODO: rename
    B = h.generatorMatrix * A # contains generators in columns
    coordinates = zeros(size(B, 2), size(h.D0, 2))
    for i in axes(B, 2)
        # values are not forced into [0, 1)
        coordinates[i, :] = lsqr(h.D0, -Vector(B[:, i]), atol = LSQR_ATOL, btol = LSQR_RTOL)
    end
    return coordinates
end

"""
    signedS1Distance(a, b)

Signed length of the shortest step from `a` to `b` on the circle ℝ/ℤ, in
[-1/2, 1/2].
"""
signedS1Distance(a, b) = (d = b - a; d - round(d))

"""
    liftCoordinates(coordinates, t_indices)

Lifts every row of `coordinates` (circular coordinates on the vertices, as
returned by `circularCoordinates`) along the sequence of vertices `t_indices`.
Row `i` of the result is `liftCoordinate(coordinates[i, t_indices])`.
"""
function liftCoordinates(coordinates, t_indices)
    return mapslices(c -> liftCoordinate(c[t_indices]), coordinates, dims=2)
end

"""
    liftCoordinate(values)

Lifts a sequence of circle values (in ℝ/ℤ) to a real-valued path starting at 0,
taking the shortest step on the circle between consecutive values.
"""
function liftCoordinate(values)
    steps = signedS1Distance.(values[1:end-1], values[2:end])
    return cumsum([0.0; steps])
end
