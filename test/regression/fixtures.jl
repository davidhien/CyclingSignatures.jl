# Fixtures for the regression tests that don't depend on the H¹ basis.
#
# Everything is defined here instead of in `test-util.jl`, so that changing the
# shared test helpers can never change the recorded reference values.

using CyclingSignatures
using LinearAlgebra: norm, normalize

const REGRESSION_DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))
const LORENZ_CSV = joinpath(REGRESSION_DATA_DIR, "lorenz.csv")

"""
    RegressionFixture(name, trajectory_space, segments)

A trajectory space together with the segments `(first_sample, last_sample)`
whose cycling signatures are recorded. The filtration threshold is the
trajectory space's `flt_max_heuristic`.
"""
struct RegressionFixture
    name::String
    trajectory_space::TrajectorySpace
    segments::Vector{Tuple{Int,Int}}
end

r_max(fixture::RegressionFixture) = fixture.trajectory_space.flt_max_heuristic
n_samples(fixture::RegressionFixture) = length(time_domain(get_trajectory(fixture.trajectory_space)))

# ------------------------------------------------------------------------------
# Curves
# ------------------------------------------------------------------------------

"""
    circle_curve(subdivision, turns)

Points and ℓ2-unit tangents of the unit circle, traversed `turns` times
counterclockwise with `subdivision` samples per turn. The last sample equals
the first one.
"""
function circle_curve(subdivision, turns)
    angles = [2π * k / subdivision for k in 0:(subdivision * turns)]
    points = [cos.(angles)'; sin.(angles)']
    tangents = [-sin.(angles)'; cos.(angles)']
    return points, tangents
end

"""
    figure8_curve(subdivision, lobes)

Points and ℓ2-unit tangents of a figure-8 made of two unit circles centered at
(-1, 0) and (1, 0) that touch at the origin. `lobes` lists the lobes in the
order they are traversed: `0` is the left lobe (counterclockwise), `1` the right
lobe (clockwise). Both lobes leave the origin with tangent (0, 1), so the
tangent is continuous where they meet. The last sample is the origin.
"""
function figure8_curve(subdivision, lobes)
    angles = [2π * k / subdivision for k in 0:(subdivision - 1)]
    left_points = [(cos.(angles) .- 1)'; sin.(angles)']
    left_tangents = [-sin.(angles)'; cos.(angles)']
    right_points = [(1 .- cos.(angles))'; sin.(angles)']
    right_tangents = [sin.(angles)'; cos.(angles)']

    points = zeros(2, 0)
    tangents = zeros(2, 0)
    for lobe in lobes
        if lobe == 0
            points = hcat(points, left_points)
            tangents = hcat(tangents, left_tangents)
        elseif lobe == 1
            points = hcat(points, right_points)
            tangents = hcat(tangents, right_tangents)
        else
            throw(ArgumentError("lobes must contain only 0 and 1"))
        end
    end
    return hcat(points, [0.0, 0.0]), hcat(tangents, [0.0, 1.0])
end

# Classic Lorenz system with σ = 10, ρ = 28, β = 8/3.
lorenz_vector_field(u) = [10 * (u[2] - u[1]), u[1] * (28 - u[3]) - u[2], u[1] * u[2] - 8 / 3 * u[3]]

"""
    read_points_csv(path)

Reads a CSV file with a header row and one point per row. Returns the points as
columns of a matrix.
"""
function read_points_csv(path)
    lines = filter(!isempty, readlines(path))
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end]]
    return reduce(hcat, rows)
end

"""
    write_points_csv(path, points, header)

Writes the columns of `points` as rows of a CSV file. Julia prints floats with
the shortest representation that parses back to the same value, so
`read_points_csv` recovers `points` exactly.
"""
function write_points_csv(path, points, header)
    open(path, "w") do io
        println(io, join(header, ','))
        for p in eachcol(points)
            println(io, join(string.(p), ','))
        end
    end
end

"""
    lorenz_curve()

Points of the stored Lorenz trajectory (`test/data/lorenz.csv`) and the
ℓ2-normalized vector field at those points.
"""
function lorenz_curve()
    points = read_points_csv(LORENZ_CSV)
    tangents = reduce(hcat, [normalize(lorenz_vector_field(p)) for p in eachcol(points)])
    return points, tangents
end

# ------------------------------------------------------------------------------
# Fixtures
# ------------------------------------------------------------------------------

const CIRCLE_SUBDIVISION = 40
const FIGURE8_LOBES = [0, 1, 0, 0, 1, 1]
const CURVE_BOXSIZE = 0.2
const CURVE_SB_RADIUS = 2

const LORENZ_BOXSIZE = 3.0
const LORENZ_SB_RADIUS = 2

function circle_segments()
    n = CIRCLE_SUBDIVISION
    prefixes = [(1, i) for i in [4:4:(2n); 2n + 1]]
    short_windows = [(k, k + n - 5) for k in 1:10:(n + 1)]   # just short of one turn
    turn_windows = [(k, k + n) for k in 1:10:(n + 1)]        # exactly one turn
    return [prefixes; short_windows; turn_windows]
end

function figure8_segments()
    n = CIRCLE_SUBDIVISION
    m = length(FIGURE8_LOBES)
    prefixes = [(1, i) for i in [10:10:(m * n); m * n + 1]]
    single_lobes = [((k - 1) * n + 1, k * n + 1) for k in 1:m]
    double_lobes = [((k - 1) * n + 1, (k + 1) * n + 1) for k in 1:(m - 1)]
    return [prefixes; single_lobes; double_lobes]
end

function lorenz_segments(n)
    windows = [(s, s + len - 1) for len in (100, 300, 600) for s in 1:100:(n - len + 1)]
    return [windows; (1, n)]
end

function regression_fixtures()
    circle_x, circle_tx = circle_curve(CIRCLE_SUBDIVISION, 2)
    figure8_x, figure8_tx = figure8_curve(CIRCLE_SUBDIVISION, FIGURE8_LOBES)
    lorenz_x, lorenz_tx = lorenz_curve()

    return [
        RegressionFixture(
            "circle",
            trajectory_space_from_trajectory(circle_x, CURVE_BOXSIZE),
            circle_segments(),
        ),
        RegressionFixture(
            "figure8",
            trajectory_space_from_trajectory(figure8_x, CURVE_BOXSIZE),
            figure8_segments(),
        ),
        RegressionFixture(
            "lorenz",
            trajectory_space_from_trajectory(lorenz_x, LORENZ_BOXSIZE),
            lorenz_segments(size(lorenz_x, 2)),
        ),
        RegressionFixture(
            "utb_circle",
            utb_trajectory_space_from_trajectory(circle_x, circle_tx, CURVE_BOXSIZE, CURVE_SB_RADIUS),
            circle_segments(),
        ),
        RegressionFixture(
            "utb_figure8",
            utb_trajectory_space_from_trajectory(figure8_x, figure8_tx, CURVE_BOXSIZE, CURVE_SB_RADIUS),
            figure8_segments(),
        ),
        RegressionFixture(
            "utb_lorenz",
            utb_trajectory_space_from_trajectory(lorenz_x, lorenz_tx, LORENZ_BOXSIZE, LORENZ_SB_RADIUS),
            lorenz_segments(size(lorenz_x, 2)),
        ),
    ]
end

# ------------------------------------------------------------------------------
# Robustness checks
#
# A fixture must not sit on a knife edge, where a harmless numerical change
# (e.g. `x * (1 / boxsize)` instead of `x / boxsize`) flips a result.
# ------------------------------------------------------------------------------

# Distance of `x` to the nearest rounding boundary k + 1/2.
distance_to_half_integer(x) = abs(abs(x - round(x)) - 0.5)

"""
    quantization_margin(fixture)

Smallest distance, in box units, of a quantized sample coordinate to a box
boundary. In the unit tangent bundle this includes the coordinates of the
ℓ∞-normalized tangent scaled by `sb_radius`.
"""
function quantization_margin(fixture::RegressionFixture)
    points = get_trajectory(fixture.trajectory_space).trajectory
    comparison_space = get_comparison_space(fixture.trajectory_space)
    boxsize = comparison_space.boxsize

    if comparison_space isa CubicalComparisonSpace
        return minimum(distance_to_half_integer, points ./ boxsize)
    end

    d = div(size(points, 1), 2)
    sb_radius = comparison_space.sb_radius
    space_margin = minimum(distance_to_half_integer, points[1:d, :] ./ boxsize)
    sphere_margin = minimum(eachcol(points[(d + 1):end, :])) do v
        minimum(distance_to_half_integer, normalize(v, Inf) * sb_radius)
    end
    return min(space_margin, sphere_margin)
end

"""
    threshold_margin(fixture)

Smallest distance between `r_max` and the distance of any two samples.
"""
function threshold_margin(fixture::RegressionFixture)
    points = get_trajectory(fixture.trajectory_space).trajectory
    metric = get_metric(fixture.trajectory_space)
    r = r_max(fixture)
    n = size(points, 2)
    margin = Inf
    for j in 2:n, i in 1:(j - 1)
        margin = min(margin, abs(metric(view(points, :, i), view(points, :, j)) - r))
    end
    return margin
end

"""
    max_step_ratio(fixture)

Largest distance between consecutive samples, divided by `r_max`. The default
`DistanceMatrix` backend needs this to be below 1 (curve hypothesis).
"""
function max_step_ratio(fixture::RegressionFixture)
    points = get_trajectory(fixture.trajectory_space).trajectory
    metric = get_metric(fixture.trajectory_space)
    steps = (metric(view(points, :, i), view(points, :, i + 1)) for i in 1:(size(points, 2) - 1))
    return maximum(steps) / r_max(fixture)
end

const QUANTIZATION_MARGIN = 1e-6
const THRESHOLD_MARGIN = 1e-8

"""
    check_fixture(fixture)

Throws an error if the fixture violates the curve hypothesis, sits within the
required margins of a quantization boundary or of `r_max`, or has a segment
outside its samples.
"""
function check_fixture(fixture::RegressionFixture)
    n = n_samples(fixture)
    for (a, b) in fixture.segments
        1 <= a <= b <= n || error("$(fixture.name): segment ($a, $b) is outside 1:$n")
    end
    ratio = max_step_ratio(fixture)
    ratio < 1 || error("$(fixture.name): curve hypothesis violated (max step / r_max = $ratio)")
    q = quantization_margin(fixture)
    q > QUANTIZATION_MARGIN || error("$(fixture.name): a sample is within $q of a box boundary")
    t = threshold_margin(fixture)
    t > THRESHOLD_MARGIN || error("$(fixture.name): a pairwise distance is within $t of r_max")
    return (; max_step_ratio=ratio, quantization_margin=q, threshold_margin=t)
end
