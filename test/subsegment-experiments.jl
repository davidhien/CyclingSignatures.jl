using CyclingSignatures
using StepFunctions
using Test
using LinearAlgebra
using Random
using CyclingSignatures: sample_segment_starts


@isdefined(test_dimension_profile) || include("test-util.jl")

const WARMUP_PROBE_RANGES = UnitRange{Int}[]

function CyclingSignatures.cycling_signature(::Val{:WarmupProbe}, trajectory_space::TrajectorySpace, range, r_max=nothing; field=FF{2})
    push!(WARMUP_PROBE_RANGES, first(range):last(range))
    return CyclingSignature(zeros(field, 0, 0), Float64[])
end

function synthetic_cycspace_distribution_result()
    F = FF{2}
    e1 = reshape(F.([1, 0]), 2, 1)
    e2 = reshape(F.([0, 1]), 2, 1)
    zero_sig = CyclingSignature(zeros(F, 2, 0), Float64[])

    signatures = [
        CyclingSignature[CyclingSignature(e1, [0.2]), CyclingSignature(e2, [0.3])],
        CyclingSignature[CyclingSignature(e1, [0.1]), CyclingSignature(e1, [0.6])],
        CyclingSignature[CyclingSignature(e1, [0.4]), zero_sig],
    ]

    return RandomSubsegmentResult(
        nothing,
        [10, 20, 20],
        2,
        [[1, 2], [1, 2], [1, 2]],
        1.0,
        signatures,
    )
end

@testset "test helper methods" begin
    @testset "sample_segment_starts" begin
    rng1 = MersenneTwister(1234)
    rng2 = MersenneTwister(1234)

    # test
    s1 = sample_segment_starts(100, 10, 10, rng1)
    @test length(s1) == 10
    @test all(s1 .>= 1) && all(s1 .<= 91)

    # test that same exp gives same result
    s2 = sample_segment_starts(100, 10, 10, rng2)
    @test s1 == s2
    end

    @testset "experiment segment starts" begin
        circle_data = mapslices(v -> normalize(v, Inf), circle_time_series(20, 2), dims=2)
        traj_space = trajectory_space_from_trajectory(circle_data, 0.5)
        exp = RandomSubsegmentExperiment(traj_space, [10, 20], 3, 1234)

        starts = sample_segment_starts(exp)
        @test starts == sample_segment_starts(exp)

        result = run_experiment(exp; segment_starts = starts, progress = false)
        @test result.segment_starts == starts

        bad_shape = [starts[1]]
        @test_throws ArgumentError run_experiment(exp; segment_starts = bad_shape, progress = false)

        bad_length = [starts[1][1:2], starts[2]]
        @test_throws ArgumentError run_experiment(exp; segment_starts = bad_length, progress = false)

        bad_range = deepcopy(starts)
        bad_range[2][1] = size(circle_data, 2)
        @test_throws ArgumentError run_experiment(exp; segment_starts = bad_range, progress = false)
    end

    @testset "timed experiments" begin
        circle_data = mapslices(v -> normalize(v, Inf), circle_time_series(20, 1), dims=2)
        traj_space = trajectory_space_from_trajectory(circle_data, 0.5)
        exp = RandomSubsegmentExperiment(traj_space, [10], 1, 1234)
        starts = sample_segment_starts(exp)

        timed = run_timed_experiment(exp; segment_starts = starts, progress = false)
        plain = run_experiment(exp; segment_starts = starts, progress = false)

        @test timed.result.segment_starts == starts
        @test length(timed.result.signatures) == length(plain.signatures)
        @test length(timed.result.signatures[1]) == length(plain.signatures[1])
        @test length(timed.elapsed_ns) == 1
        @test length(timed.elapsed_ns[1]) == 1
        @test timed.elapsed_ns[1][1] > 0
        @test only(summarize_timings(timed)).n_runs == 1

        paired = run_paired_timed_experiments(
            exp,
            (Val(:DistanceMatrix), Val(:DistanceMatrixOld));
            progress = false,
        )
        @test paired[:DistanceMatrix].result.segment_starts ==
              paired[:DistanceMatrixOld].result.segment_starts
    end

    @testset "timed experiment warmup modes" begin
        circle_data = mapslices(v -> normalize(v, Inf), circle_time_series(20, 1), dims=2)
        traj_space = trajectory_space_from_trajectory(circle_data, 0.5)
        segment_lengths = [3, 5, 7]
        exp = RandomSubsegmentExperiment(traj_space, segment_lengths, 2, 1234)
        starts = [[1, 2], [3, 4], [5, 6]]

        empty!(WARMUP_PROBE_RANGES)
        run_timed_experiment(
            exp;
            alg = Val(:WarmupProbe),
            segment_starts = starts,
            progress = false,
            warmup = :all_lengths,
        )
        expected_warmups = [1:3, 3:7, 5:11]
        @test WARMUP_PROBE_RANGES[1:length(segment_lengths)] == expected_warmups
        @test length(WARMUP_PROBE_RANGES) == length(segment_lengths) + length(segment_lengths) * exp.n_runs

        empty!(WARMUP_PROBE_RANGES)
        run_timed_experiment(
            exp;
            alg = Val(:WarmupProbe),
            segment_starts = starts,
            progress = false,
            warmup = :none,
        )
        expected_timed = [1:3, 2:4, 3:7, 4:8, 5:11, 6:12]
        @test WARMUP_PROBE_RANGES == expected_timed
    end

    @testset "signature agreement" begin
        F = FF{47}
        e1 = reshape(F.([1, 0]), 2, 1)
        e2 = reshape(F.([0, 1]), 2, 1)
        e12 = F.([1 0; 0 1])

        sig = CyclingSignature(e12, [0.2, 0.4])
        identical = compare_signatures(sig, sig)
        @test identical.dimension_match
        @test identical.birth_vector_match
        @test identical.cycling_space_match

        rank_mismatch = compare_signatures(sig, CyclingSignature(e1, [0.2]))
        @test !rank_mismatch.dimension_match

        birth_mismatch = compare_signatures(sig, CyclingSignature(e12, [0.2, 0.5]))
        @test !birth_mismatch.birth_vector_match
        @test birth_mismatch.max_birth_discrepancy ≈ 0.1

        space_mismatch = compare_signatures(
            CyclingSignature(e1, [0.2]),
            CyclingSignature(e2, [0.2]),
        )
        @test !space_mismatch.cycling_space_match

        result_left = RandomSubsegmentResult(
            nothing,
            [10],
            1,
            [[1]],
            1.0,
            [CyclingSignature[CyclingSignature(e1, [0.2])]],
        )
        result_right = RandomSubsegmentResult(
            nothing,
            [10],
            1,
            [[1]],
            1.0,
            [CyclingSignature[CyclingSignature(e2, [0.2])]],
        )
        comparison = compare_experiment_results(result_left, result_right)
        summary = only(summarize_agreement(comparison))
        @test summary.n_runs == 1
        @test summary.cycling_space_mismatches == 1
    end

    @testset "cycspace_inclusion_matrix" begin
        F = FF{47}

        # Zero subspace (0-dimensional): 3×0 matrix
        U0 = F.(reshape(Int[], 3, 0))

        # Vectors in R^3 over FF{47}:
        e1 = F.([1, 0, 0])
        e2 = F.([0, 1, 0])
        e12 = F.([1, 1, 0])

        # Subspaces with differing column counts
        U1 = hcat(e1)                # 3×1 : span{e1}
        U2 = hcat(e1, e2)            # 3×2 : span{e1, e2}
        U3 = hcat(e12, e1)           # 3×2 : span{e1 + e2, e1} = U2
        U4 = hcat(e12)               # 3×1 : span{e1 + e2}

        # V and W purposely built with mixed shapes
        V = [U0, U1, U4]
        W = [U0, U1, U2, U3, U4]

        # Inclusion analysis:
        #
        # U0 ⊆ everything
        #
        # U1 ⊆ U1, U2, U3 but not U4
        #
        # U4 = span{e1 + e2}
        #   ⊆ U2 and U3 (since they span {e1,e2})
        #   not included in U1
        #   included in U4
        #
        expected = F.([
            1 1 1 1 1;   # U0 included everywhere
            0 1 1 1 0;   # U1
            0 0 1 1 1    # U4
        ])

        incl_mat = cycspace_inclusion_matrix(V, W)
        @test incl_mat == expected
    end
end

@testset "experiment pipeline" begin
    # ten turns around the circle
    circle_data = mapslices(v -> normalize(v, Inf), circle_time_series(20, 10), dims=2)
    boxsize = 0.5
    # test cubical_vr_comparison_space_via_cover
    traj_space = trajectory_space_from_trajectory(circle_data, boxsize)

    # test both constructors
    segment_lengths = [10, 20, 30]
    n_runs = 5
    seed = 1234

    # constructor without seed
    test_exp = RandomSubsegmentExperiment(traj_space, segment_lengths, n_runs)
    @test get_trajectory_space(test_exp) === traj_space
    @test get_segment_lengths(test_exp) === segment_lengths
    @test get_n_experiments(test_exp) == n_runs

    # constructor with seed
    exp = RandomSubsegmentExperiment(traj_space, segment_lengths, n_runs, seed)
    @test get_trajectory_space(exp) === traj_space
    @test get_segment_lengths(exp) === segment_lengths
    @test get_n_experiments(exp) == n_runs
    @test exp.seed == seed

    # test run experiment
    # need to test: resample_segment_start, threshold and that seed is applied correctly
    result = run_experiment(exp::RandomSubsegmentExperiment;
        field=FF{2},
        alg=Val(:DistanceMatrix),
        threshold=nothing,
        resample_segment_start=true,
        progress=false,
        parallel_inner=false)

    @test result.trajectory_space === traj_space
    @test result.segment_lengths == segment_lengths
    @test result.n_runs == n_runs
    @test length(result.segment_starts) == length(segment_lengths)
    @test all(length.(result.segment_starts) .== n_runs)
    @test result.flt_threshold === boxsize # this is the default heuristic

    # test that running again with same seed gives same result
    result2 = run_experiment(exp::RandomSubsegmentExperiment;
        field=FF{2},
        alg=Val(:DistanceMatrix),
        threshold=nothing,
        resample_segment_start=true,
        progress=false,
        parallel_inner=false)

    @test result.segment_starts == result2.segment_starts
end


@testset "test analysis methods" begin
    # ten turns around the circle
    circle_data = mapslices(v -> normalize(v, Inf), circle_time_series(20, 10), dims=2)
    boxsize = 0.5
    # test cubical_vr_comparison_space_via_cover
    traj_space = trajectory_space_from_trajectory(circle_data, boxsize)

    # test both constructors
    segment_lengths = [10, 20, 30] # TODO: include length 19 here
    n_runs = 5
    seed = 1234

    # constructor without seed
    test_exp = RandomSubsegmentExperiment(traj_space, segment_lengths, n_runs)
    result = run_experiment(test_exp; progress=false, parallel_inner=false)

    r_dist_0 = rank_distribution(result, 0)
    @test r_dist_0[1] == StepFunction([0], 0, [5])
    @test r_dist_0[2](0) == 5 && r_dist_0[2](0.7) == 0
    @test r_dist_0[3](0) == 5 && r_dist_0[2](0.4) == 0

    # test rank distribution
    r_dist_1 = rank_distribution(result, 1)
    @test r_dist_1[1] == StepFunction(Int[], 0, [])
    @test r_dist_1[2](0) == 0 && r_dist_1[2](0.7) == 5
    @test r_dist_1[3](0) == 0 && r_dist_1[2](0.4) == 5

    # test cycspace intervals
    cs_intervals = cycspace_intervals(result, [1][:,:])
    @test isempty(cs_intervals[1])  # no rank 1 cycles for length 10 segments
    @test length(cs_intervals[2]) == 5  # all length 20
    @test all(==(Inf), last.(cs_intervals[2]))
    @test length(cs_intervals[3]) == 5  # all length 30
    @test all(==(Inf), last.(cs_intervals[3]))

    # cycspace_distribution
    cs_dist = cycspace_distribution(result, [1][:,:])
    @test cs_dist[1] == StepFunction(Int[], 0, [])
    @test cs_dist[2](0) == 0 && cs_dist[2](0.7) == 5
    @test cs_dist[3](0) == 0 && cs_dist[3](0.4) == 5

    # cycspace_total_distribution and cycspace_total_distributions
    cs_total = CyclingSignatures.cycspace_total_distribution(result, [1][:,:])
    @test cs_total(0) == 0
    @test cs_total(0.7) == 10

    sig_total, fs_total = CyclingSignatures.cycspace_total_distributions(result, 1; n_subspaces = 1)
    @test length(sig_total) == 1
    @test length(fs_total) == 1
    @test fs_total[1](0.7) == 10

    sig_rf, fs_rf = CyclingSignatures.cycspace_radius_frequency_functions(result, 1; max_n_sig = 1)
    @test length(sig_rf) == 1
    @test length(fs_rf) == 1
    @test fs_rf[1](0.7) == 10

    sig_len, M_len = CyclingSignatures.cycspace_length_interval_countmatrix(result, 1; n_subspaces = 1)
    @test length(sig_len) == 1
    @test size(M_len) == (1, 3)
    @test M_len[1, 1] == 0
    @test M_len[1, 2] == 5
    @test M_len[1, 3] == 5

    sig_len_f, M_len_f = CyclingSignatures.cycspace_length_interval_countmatrix(
        result,
        1;
        n_subspaces = 1,
        filter_shorter_than = 0.2,
        filter_shorter_r_max = 0.8,
    )
    @test length(sig_len_f) == 1
    @test size(M_len_f) == (1, 3)
    @test M_len_f == [0 5 5]

    # cycspace_radius_distribution and cycspace_timespan_distribution

    # signature_time_spans
    spans = signature_time_spans(result, [1][:,:])
    @test isempty(spans[1])
    @test spans[2] == [start:start + segment_lengths[2] - 1 for start in result.segment_starts[2]]
    @test spans[3] == [start:start + segment_lengths[3] - 1 for start in result.segment_starts[3]]

    # signature_segments
    traj = get_trajectory(result.trajectory_space)
    sig_segments = signature_segments(result, [1][:,:])
    @test isempty(sig_segments[1])
    @test length(sig_segments[2]) == length(spans[2])
    @test length(sig_segments[3]) == length(spans[3])
    @test sig_segments[2] == [evaluate_interval(traj, first(span), last(span)) for span in spans[2]]
    @test sig_segments[3] == [evaluate_interval(traj, first(span), last(span)) for span in spans[3]]

    # cycspace_segments
    segs = cycspace_segments(result, [1][:,:])
    @test isempty(segs[1])  # no rank 1 cycles for length 10 segments
    @test length(segs[2]) == 5
    @test all(length.(segs[2]) .== 20)
    @test length(segs[3]) == 5  # all length 20
    @test all(length.(segs[3]) .== 30)

    # cycspace_segments_at_r
    segs_r = cycspace_segments_at_r(result, [1][:,:], 0.5)
    @test isempty(segs_r[1])  # no rank 1 cycles for length 10 segments
    @test length(segs[2]) == 5
    @test all(length.(segs[2]) .== 20)
end

@testset "cycspace distribution heatmap data" begin
    result = synthetic_cycspace_distribution_result()
    F = FF{2}
    V = reshape(F.([1, 0]), 2, 1)

    segment_spans, radii, Z = CyclingSignatures._cycspace_distribution_heatmap_data(
        result,
        V;
        r_max = 1.0,
        radius_bins = 4,
    )

    @test segment_spans == [10, 20]
    @test radii ≈ [0.125, 0.375, 0.625, 0.875]
    @test Z == [
        0 1
        1 1
        1 3
        1 3
    ]

    default_spans, default_radii, default_Z = CyclingSignatures._cycspace_distribution_heatmap_data(
        result,
        V,
    )

    @test default_spans == [10, 20]
    @test default_radii ≈ [0.25, 0.75]
    @test default_Z == [
        1 1
        1 3
    ]
end

@testset "cycspace level intervals" begin
    f = StepFunction([0.2, 0.5, 0.7, 1.0], 0.0, [1.0, 0.0, 2.0, 0.0])
    g = StepFunction([0.3], 0.0, [1.0])

    geq_intervals = cycspace_level_intervals([f], 1.0; relation = :geq, r_max = 1.2)
    @test geq_intervals == [[(0.2, 0.5), (0.7, 1.0)]]

    leq_intervals = cycspace_level_intervals([f], 0.5; relation = :leq, r_max = 1.2)
    @test leq_intervals == [[(0.0, 0.2), (0.5, 0.7), (1.0, 1.2)]]

    clipped = cycspace_level_intervals([f], 1.0; relation = :geq, r_min = 0.25, r_max = 0.85)
    @test clipped == [[(0.25, 0.5), (0.7, 0.85)]]

    none = cycspace_level_intervals([f], 3.0; relation = :geq, r_max = 1.2)
    @test none == [Tuple{Float64,Float64}[]]

    many = cycspace_level_intervals([f, g], 1.0; relation = :geq, r_max = 1.0)
    @test length(many) == 2
    @test many[2] == [(0.3, 1.0)]

    @test_throws ArgumentError cycspace_level_intervals([f], 1.0; relation = :strict, r_max = 1.0)

    result = synthetic_cycspace_distribution_result()
    F = FF{2}
    V = reshape(F.([1, 0]), 2, 1)
    delegated = cycspace_level_intervals(result, V, 2.0; relation = :geq)
    manual = cycspace_level_intervals(
        cycspace_distribution(result, V),
        2.0;
        relation = :geq,
        r_max = result.flt_threshold,
    )
    @test delegated == manual
    @test delegated == [Tuple{Float64,Float64}[], [(0.6, 1.0)], Tuple{Float64,Float64}[]]
end
