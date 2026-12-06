using Test, SafeTestsets
using CyclingSignatures

# Test files in test/, without the .jl extension. Each runs in its own module.
const TEST_FILES = [
    "ff",
    "distance-matrix-persistence",
    "lin-alg-util",
    "dynamic-distance",
    "comparison-space",
    "trajectory",
    "cycling-signature",
    "ripserer-extension",
    "sample-tools",
    "subsegment-experiments",
    "plotting-interface",
    "circular-coordinates",
    "H1Cohomology/H1Test",
    "invariants",
]

# Run only some files by passing their names, e.g.
#   julia --project=. -e 'using Pkg; Pkg.test(test_args=["ff", "invariants"])'
# Without arguments, all files run.
const SELECTED_FILES = isempty(ARGS) ? TEST_FILES : ARGS
let unknown = setdiff(SELECTED_FILES, TEST_FILES)
    isempty(unknown) || error("Unknown test files: $(join(unknown, ", ")). Available: $(join(TEST_FILES, ", "))")
end

@testset "Test" begin
    for name in SELECTED_FILES
        path = joinpath(@__DIR__, name * ".jl")
        @eval @safetestset $name begin include($path) end
    end
end
