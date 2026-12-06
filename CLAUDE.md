# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

CyclingSignatures.jl identifies and classifies oscillatory dynamics in multivariate time series using algebraic topology (Bauer, Hien, Junge, Mischaikow, *J. Comput. Dyn.* 12(4), 2025, doi:10.3934/jcd.2025007).

## Commands

`StepFunctions.jl` is an unregistered dependency (no `[sources]` entry, since `julia = "1.9"` is supported). In a fresh environment add it first, as CI does:

```julia
using Pkg; Pkg.add(url="https://github.com/davidhien/StepFunctions.jl")
```

- Full test suite (~2.5 min, includes Plots/Makie/Ripserer extensions):
  `julia --project=. -e 'using Pkg; Pkg.test()'`
- Selected test files: pass their names (the file names in `test/` without `.jl`, listed in `TEST_FILES` in `test/runtests.jl`) as test arguments. Without arguments everything runs, as in CI:
  `julia --project=. -e 'using Pkg; Pkg.test(test_args=["ff", "circular-coordinates"])'`
- Interactive work: test deps (Ripserer, Plots, StatsPlots, Makie, OrdinaryDiffEqTsit5, SafeTestsets, TOML) live in `[extras]`/`[targets]`, so use TestEnv.jl (not installed in the global env by default) in a REPL that stays open, ideally with Revise, and re-`include` a test file after each change:
  `julia --project=. -e 'using TestEnv; TestEnv.activate(); include("test/cycling-signature.jl")'`
- Docs (Documenter; `docs/src/getting-started.md` contains `@example` blocks that run a Lorenz example):
  `julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.add(url="https://github.com/davidhien/StepFunctions.jl"); Pkg.instantiate(); include("docs/make.jl")'`

CI (`.github/workflows/CI.yml`) runs on PRs, pushes to `main`, and tags, over Julia `lts`, `1`, `pre`, plus a docs build and doctests. Work happens on feature branches off `main`, merged via PR. CompatHelper and Dependabot open the dependency PRs.

## Architecture

Pipeline (see `docs/src/index.md`): cover the time series with cubes to get a comparison space `Y` and compute `H_1(Y)`; for a segment, compute persistent `H_1` of the thickened segment; map its essential cycles into `H_1(Y)`. The image is the **cycling signature**.

Core types and how they connect:

- **`TrajectorySpace`** (`src/cycling-signature.jl`) bundles a trajectory, a comparison space, a metric and `flt_max_heuristic` (default filtration threshold). It is built by `trajectory_space_from_trajectory(x, boxsize)` (plain ℝⁿ) or `utb_trajectory_space_from_trajectory(x, tx, boxsize, sb_radius)` (unit tangent bundle: points stacked with unit tangent vectors, using `DynamicDistance`).
- **Trajectories** (`src/trajectory.jl`): interface `AbstractSampleableTrajectory` (`evaluate_interval`, `time_domain`). `RefinedEquidistantTrajectory` stores a column-per-point matrix plus `t_vec`, mapping sample indices to ranges of refined points. Segment ranges in the API index *samples*, not refined points.
- **Comparison spaces** (`src/comparison-space.jl`) form two layers of interfaces:
  - `AbstractCubicalAcyclicCarrier` (`induced_one_chain`, `annotate_chain`, `betti_1`). `CubicalVRCarrier` is the implementation: the ℓ∞ VR nerve of integer box centers, built with `ATTools.vr_incremental`, with an `H^1` basis from `ATTools.firstCohomology`. `CubicalCarrier` is an unused stub.
  - `AbstractComparisonSpace` / `AbstractCubicalComparisonSpace` (`map_cycle`, `edge_boxes`). `CubicalComparisonSpace` covers ℝⁿ. `SBCubicalComparisonSpace` covers the sphere bundle, where `edge_boxes` splits edges at the points where the ℓ∞-max component of the tangent switches (`projection_max_switches`).
- **Barcode backends** dispatch on `Val`: `trajectory_barcode(alg::Val, points, metric, flt_threshold, field)` returns `TrajectoryBar`s (birth, death, simplex list, coefficients). `Val(:DistanceMatrix)` (default, `src/distance-matrix-persistence.jl`) relies on a curve hypothesis and builds only essential bars from components of the thresholded distance matrix. `Val(:Ripserer)`, `Val(:RipsererNoThreshold)` and `Val(:RipsererManualReconstruct)` live in `ext/RipsererExt.jl`. `cycling_signature(alg, ts, range, r_max; field)` maps the infinite bars through `map_cycle`, sorts them by birth and drops dependent columns (`basic_reduction!` in `src/lin-alg-util.jl`).
- **`CyclingSignature`**: a cycling matrix (columns in `H_1(Y)` coordinates) plus a birth vector. `dimension(cs, r)` and `cycling_matrix(cs; r)` give the signature at filtration radius `r`. Compare subspaces with `colspace_normal_form`.
- **Coefficients**: `FF{p}` (`src/ff.jl`) is a prime field `<: Integer`. `DEFAULT_FIELD = FF{2}`.
- **Experiments** (`src/subsegment-experiments.jl`, the largest file): `RandomSubsegmentExperiment(ts, segment_lengths, n_runs, seed)` → `run_experiment` → `RandomSubsegmentResult` (signatures indexed `[length][run]`), plus timed/paired variants for comparing backends and many analysis functions (`rank_distribution`, `cycspace_*`). These feed the plotting functions.
- **Plotting**: `src/plotting-interface.jl` declares stubs that error unless an extension is loaded. `ext/PlotsPltExt.jl` (needs Plots + StatsPlots) and `ext/MakiePltExt.jl` implement the same functions. Known issue: both define methods with identical signatures, so loading both overwrites one (the "Method definition overwritten" warnings in tests). Non-mutating functions return `Plots.Plot` or `Makie.Figure` respectively.
- **`ATTools`** (`src/H1Cohomology/`, submodule `using`-ed by the main module): cell/simplicial complexes, boundary matrices, `H1`/first-cohomology computations and circular coordinates, with camelCase names (older code style). `Cubical.jl` (cubes and cubical sets, groundwork for cubical homology) is included but not exported.
- **`src/sample-tools.jl`**: resampling/refinement helpers (`interpolate_to_distance`, `resample_to_distance`, `resample_to_consistent`) that make consecutive points close enough for the curve hypothesis. camelCase aliases (`interpolateToDistance`, …) remain for compatibility.

## Tests

- `test/runtests.jl` wraps each file in `@safetestset`. Shared fixtures (circle/figure-8 trajectory spaces) are in `test/test-util.jl`, which test files `include`.
- `test/H1Cohomology/H1Test.jl` tests the `ATTools` internals (it includes the helpers `ZMatrixAlgebra.jl` and `H1LinealMeschulam.jl` from the same folder).
- These files are **not** run by `runtests.jl`: `test/inclusion-map.jl`, `test/testfile.jl` (expects local JLD2 data) and `test/implementation-benchmarks/`.
- `*.jld2` files are tracked via Git LFS (`.gitattributes`).
