# The runner fields of the paper's runs, in one place, so that every script scoring a
# run's plans rebuilds that run's field exactly. A record's fingerprint stores the field
# by name and, for a struct, field by field, so a script that rebuilt it differently
# would be refused on its first call.
#
#     include("populations.jl"); POP = population_sampler("paced0.031:eqpop")
#
#   eqpop         each runner's speed drawn from the published finish-time distribution
#                 of the 2015 São Silvestre de Lisboa, with one slope coefficient used
#                 uphill and downhill.
#
#   calibrated33  the bootstrap field of the paper's calibration section: speeds as above,
#                 and the uphill and downhill coefficients drawn conditionally on the
#                 speed from the per-runner fits of data/runners/splits_33_runners.csv
#                 (13 measured runners M01..M12 and T13, and 20 constructed, S01..S20).
#                 The fits are taken in the sorted order of the runner codes, which the
#                 bootstrap depends on; the codes keep the order of the original file.
#
#   centred33     the calibrated field of the paper since 2026-12-04. As calibrated33, with
#                 three differences: the per-runner fits are the model the paper states
#                 (`fit_runners(...; spec = :centred)`: climb, descent and race fraction as
#                 deviations from their race means, no lag of the response); outside the
#                 speeds of the 33 runners the conditional mean of a coefficient is held
#                 at its value at the nearest end (`clamp_speed`); and a downhill
#                 coefficient that is not negative is redrawn, as the uphill one always
#                 was (`truncate_downhill`). calibrated33 stays as the field of the
#                 records made before that date.
#
#   pacedS:FIELD  either field with the pacing types, drift scale σ_δ = S, drawn after
#                 the runners from the same stream: `paced0.031:eqpop` and
#                 `paced0.031:centred33` are the two fields of the paper.

using UrbanRaceWaves, Random

eqpop(rng, n) = (p = sample_population(rng, n); p.slope_down_lin .= p.slope_up_lin; p)

struct CalibratedField
    fits::Vector{RunnerFit}
end

(c::CalibratedField)(rng, n) = bootstrap_population(rng, c.fits, n)

const SPLITS33 = joinpath(@__DIR__, "..", "..", "data", "runners", "splits_33_runners.csv")

calibrated_field(path = SPLITS33) = CalibratedField(fit_runners(load_splits(path); spec = :joint))

# The field of `centred33`. The two rules are fields of the struct so that a record's
# fingerprint states them.
struct CentredField
    fits::Vector{RunnerFit}
    clamp_speed::Bool
    truncate_downhill::Bool
end

(c::CentredField)(rng, n) = bootstrap_population(rng, c.fits, n; clamp_speed = c.clamp_speed,
                                                 truncate_downhill = c.truncate_downhill)

centred_field(path = SPLITS33) =
    CentredField(fit_runners(load_splits(path); spec = :centred), true, true)

function population_sampler(kind::AbstractString)
    startswith(kind, "paced:") && return PacedField(population_sampler(kind[7:end]), published_pacing())
    ps = match(r"^paced([0-9.]+):(.+)$", kind)
    ps === nothing || return PacedField(population_sampler(ps[2]),
                                        published_pacing(sigma = parse(Float64, ps[1])))
    kind == "eqpop"        && return eqpop
    kind == "calibrated33" && return calibrated_field()
    kind == "centred33"    && return centred_field()
    error("population must be eqpop, calibrated33, centred33, or paced[S]:FIELD, got $kind")
end
