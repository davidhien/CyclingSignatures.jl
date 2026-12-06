# Shared test fixtures. Test files include this as
#     @isdefined(test_dimension_profile) || include("test-util.jl")
# so that it is loaded once even when several test files run in the same module
# (e.g. in one REPL session), and so that the linter does not report the
# includes from the separate @safetestset modules as duplicates.

function circle_time_series(subdivision, turns)
    a = LinRange(0, 2*π*turns, subdivision*turns + 1)
    return [cos.(a)'; sin.(a)']
end

function double_circle_time_series(subdivision, bits)
    a = zeros(2,0)
    template = circle_time_series(subdivision, 1)[:,1:end-1]
    l = template .+ [-1,0]
    r =  [-1,1] .*template .+ [1,0]
    for b in bits
        if b == 0
            a = hcat(a, l)
        elseif b == 1
            a = hcat(a, r)
        end
    end
    #note: l[:,1] == r[:,1]
    return [a l[:,1]]
end

# Unit tangents of `circle_time_series(subdivision, turns)`.
function circle_tangents(subdivision, turns)
    a = LinRange(0, 2*π*turns, subdivision*turns + 1)
    return [-sin.(a)'; cos.(a)']
end

# Unit tangents of `double_circle_time_series(subdivision, bits)`: the left lobe
# runs counterclockwise, the right lobe clockwise, both leave the origin upwards.
function double_circle_tangents(subdivision, bits)
    a = LinRange(0, 2*π, subdivision + 1)[1:end-1]
    l = [-sin.(a)'; cos.(a)']
    r = [sin.(a)'; cos.(a)']
    t = zeros(2, 0)
    for b in bits
        if b == 0
            t = hcat(t, l)
        elseif b == 1
            t = hcat(t, r)
        end
    end
    return [t [0.0, 1.0]]
end

function trajectory_space_for_points(points, boxsize, metric; flt_max_heuristic=nothing)
    comp_space = cubical_vr_comparison_space_via_cover(points, boxsize)
    traj = RefinedEquidistantTrajectory(points)
    if flt_max_heuristic === nothing
        return TrajectorySpace(traj, comp_space, metric)
    end
    return TrajectorySpace(traj, comp_space, metric, flt_max_heuristic)
end

function circle_trajectory_space(subdivision, turns; boxsize=0.2, metric=euclidean, flt_max_heuristic=nothing)
    points = circle_time_series(subdivision, turns)
    return trajectory_space_for_points(points, boxsize, metric; flt_max_heuristic), points
end

function figure8_trajectory_space(subdivision, bits; boxsize=0.2, metric=euclidean, flt_max_heuristic=nothing)
    points = double_circle_time_series(subdivision, bits)
    return trajectory_space_for_points(points, boxsize, metric; flt_max_heuristic), points
end

# The points returned with the UTB trajectory spaces stack the curve points on
# top of their unit tangents.
function utb_trajectory_space_for_points(points, tangents, boxsize, sb_radius)
    trajectory_space = utb_trajectory_space_from_trajectory(points, tangents, boxsize, sb_radius)
    return trajectory_space, [points; tangents]
end

function utb_circle_trajectory_space(subdivision, turns; boxsize=0.2, sb_radius=1)
    points = circle_time_series(subdivision, turns)
    tangents = circle_tangents(subdivision, turns)
    return utb_trajectory_space_for_points(points, tangents, boxsize, sb_radius)
end

function utb_figure8_trajectory_space(subdivision, bits; boxsize=0.2, sb_radius=1)
    points = double_circle_time_series(subdivision, bits)
    tangents = double_circle_tangents(subdivision, bits)
    return utb_trajectory_space_for_points(points, tangents, boxsize, sb_radius)
end

function test_dimension_profile(alg, trajectory_space, r_max, ranges)
    for (range, expected_dimension) in ranges
        for i in range
            sig = cycling_signature(alg, trajectory_space, (1, i), r_max)
            @test dimension(sig) == expected_dimension
        end
    end
end
