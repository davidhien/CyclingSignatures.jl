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
    norms(h::H1, A=I)

ℓ2 norms of the harmonic representatives of the generators `h.generatorMatrix * A`,
as a 1×β₁ matrix.
"""
norms(h::H1, A=I) = mapslices(norm, harmonicCocycles(h, A), dims=1)

"""
    harmonicCocycles(h::H1, A=I)

Real cocycles cohomologous to the generators `h.generatorMatrix * A` that are
orthogonal to the image of `h.D0`, as columns.
"""
function harmonicCocycles(h::H1, A=I)
    liftMatrix = liftOfCircleValuedFunction(h, A)
    return h.D0 * liftMatrix' + h.generatorMatrix * A
end

"""
    circularCoordinates(h::H1, A=I)

Circle-valued functions on the vertices, one per generator of
`h.generatorMatrix * A`. Row `i` of the result holds the values in [0, 1) of the
function for generator `i`, in the vertex order of `h.D0`. The matrix `A`
changes the basis of the generators; the default keeps the stored basis.
"""
function circularCoordinates(h::H1, A=I)
    coord = liftOfCircleValuedFunction(h, A)
    return mod.(coord, 1)
end

"""
    liftOfCircleValuedFunction(h::H1, A=I)

Real-valued lifts of the circular coordinates: row `i` holds the minimum-norm
least-squares solution `f` of `h.D0 * f = -c` for the generator `c` of
`h.generatorMatrix * A` with index `i`, in the vertex order of `h.D0`. This is
useful for example to compute the norm of a generator.

All generators are solved with one factorization. The least-squares solutions
solve the normal equations `L * f = -h.D0' * c` with the graph Laplacian
`L = h.D0' * h.D0`, which is singular only by the constants on each connected
component. Fixing one vertex per component makes the rest positive definite, and
subtracting each component's mean afterwards gives the minimum-norm solution.
"""
function liftOfCircleValuedFunction(h::H1, A=I)
    # TODO: rename
    D0 = h.D0
    B = h.generatorMatrix * A # contains generators in columns
    n, β1 = size(D0, 2), size(B, 2)
    F = zeros(n, β1) # values are not forced into [0, 1)

    components = vertexComponents(D0)
    free = setdiff(1:n, first.(components)) # one fixed vertex per component
    if β1 > 0 && !isempty(free)
        L = Float64.(transpose(D0) * D0)
        rhs = -Matrix(transpose(D0) * B)
        F[free, :] = cholesky(Symmetric(L[free, free])) \ rhs[free, :]
    end
    for c in components
        F[c, :] .-= sum(F[c, :], dims=1) ./ length(c)
    end
    return permutedims(F)
end

"""
    vertexComponents(D0)

Connected components of the graph with coboundary matrix `D0` (rows are edges,
columns are vertices), as sorted vectors of vertex indices.
"""
function vertexComponents(D0)
    n = size(D0, 2)
    sets = IntDisjointSets(n)
    edges = sparse(transpose(D0)) # column e holds the two vertices of edge e
    for e in axes(edges, 2)
        vertices = rowvals(edges)[nzrange(edges, e)]
        length(vertices) == 2 && union!(sets, vertices[1], vertices[2])
    end
    groups = Dict{Int,Vector{Int}}()
    for v in 1:n
        push!(get!(groups, find_root!(sets, v), Int[]), v)
    end
    return sort!(collect(values(groups)), by=first)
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
