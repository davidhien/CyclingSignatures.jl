# Writes test/data/lorenz.csv, the Lorenz trajectory used by the regression tests.
#
# Run once by hand. The CSV is committed, so that updates to the ODE solver
# can't change the fixture:
#
#   julia --project=. -e 'using TestEnv; TestEnv.activate(); include("test/regression/make-lorenz-data.jl")'

using OrdinaryDiffEqTsit5

include("fixtures.jl")

const LORENZ_U0 = [1.0, 1.0, 1.0]
const LORENZ_TRANSIENT = 20.0   # time discarded before sampling starts
const LORENZ_DT = 0.01
const LORENZ_N_SAMPLES = 1200

function make_lorenz_points()
    t_end = LORENZ_TRANSIENT + (LORENZ_N_SAMPLES - 1) * LORENZ_DT
    problem = ODEProblem((u, _, _) -> lorenz_vector_field(u), LORENZ_U0, (0.0, t_end))
    saveat = LORENZ_TRANSIENT .+ LORENZ_DT .* (0:(LORENZ_N_SAMPLES - 1))
    solution = solve(problem, Tsit5(); abstol=1e-10, reltol=1e-10, saveat)
    points = reduce(hcat, solution.u)
    size(points, 2) == LORENZ_N_SAMPLES || error("expected $LORENZ_N_SAMPLES samples, got $(size(points, 2))")
    return points
end

points = make_lorenz_points()
mkpath(REGRESSION_DATA_DIR)
write_points_csv(LORENZ_CSV, points, ("x", "y", "z"))
read_points_csv(LORENZ_CSV) == points || error("CSV does not round-trip")
println("wrote ", LORENZ_CSV)
