using Test
using CyclingSignatures
using CyclingSignatures: induced_one_chain, annotate_chain
using CyclingSignatures.ATTools: H1, coboundaryMatrix, circularCoordinates, liftCoordinate
using CyclingSignatures.ATTools: liftOfCircleValuedFunction, vertexComponents
using LinearAlgebra: norm
@isdefined(test_dimension_profile) || include("test-util.jl")

"""
Circular coordinates of the comparison space covering `points`, lifted along
the trajectory. Returns the net winding of each coordinate over the trajectory,
the coordinates themselves, and the trajectory's integer cycling vector.
"""
function windings_and_cycling_vector(points, boxsize)
    carrier = cubical_vr_comparison_space_via_cover(points, boxsize).carrier
    h = H1(coboundaryMatrix(carrier.cplx, 0), coboundaryMatrix(carrier.cplx, 1))
    @test carrier.h1 == transpose(h.generatorMatrix)   # same basis as the carrier

    coords = circularCoordinates(h)
    boxes = [round.(Int, p ./ boxsize) for p in eachcol(points)]
    vertices = [searchsortedfirst(eachcol(carrier.pts), b) for b in boxes]
    windings = map(axes(coords, 1)) do i
        lifted = liftCoordinate(coords[i, vertices])
        return lifted[end] - lifted[1]
    end
    cycling_vector = annotate_chain(carrier, induced_one_chain(carrier, copy(boxes)))
    return windings, coords, cycling_vector
end

@testset "circular coordinates" begin
    @testset "circle traversed 3 times" begin
        windings, coords, cycling_vector = windings_and_cycling_vector(circle_time_series(40, 3), 0.2)
        @test all(c -> 0 <= c < 1, coords)
        @test windings ≈ [3]
        @test windings ≈ cycling_vector
    end

    @testset "lift is the minimum-norm least-squares solution" begin
        two_circles = hcat(circle_time_series(40, 1), circle_time_series(40, 1) .+ [5, 0])
        for (points, n_components) in ((double_circle_time_series(40, [0, 1]), 1), (two_circles, 2))
            carrier = cubical_vr_comparison_space_via_cover(points, 0.2).carrier
            h = H1(coboundaryMatrix(carrier.cplx, 0), coboundaryMatrix(carrier.cplx, 1))
            components = vertexComponents(h.D0)
            @test length(components) == n_components

            F = liftOfCircleValuedFunction(h)
            residual = h.D0 * transpose(F) + h.generatorMatrix
            # least squares: the residual is orthogonal to the image of D0
            @test norm(transpose(h.D0) * residual) < 1e-10
            # minimum norm: zero mean on every component
            @test all(c -> norm(sum(F[:, c], dims=2)) < 1e-10, components)
        end
    end

    @testset "figure-8 traversed left, left, right" begin
        # coordinate i winds as often as cocycle i evaluates on the loop
        windings, _, cycling_vector = windings_and_cycling_vector(double_circle_time_series(40, [0, 0, 1]), 0.2)
        @test length(windings) == 2
        @test windings ≈ cycling_vector
    end
end
