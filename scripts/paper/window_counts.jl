#!/usr/bin/env julia
#
# Item 9 of the authors' note of 2 November 2026: what the crossing criterion
# finds, seed by seed, in the calibrated runner field on the two courses run at
# m = 0. For the reported plan and its comparator (row 1 of the course's published
# table, as printed), on seeds 1:8, under the final model:
#
# - B_max beyond the start zone and where it falls, and the largest ratio inside
#   the zone;
# - the candidate locations (every 2 m) at which some window ever reached the hard
#   level, and the mild level, beyond the zone and inside it. These are what the
#   note calls the windows beyond each level: a location counts once however many
#   of its windows exceed;
# - whether any bottleneck is found at all, a hard exceedance beyond the zone.
#
#     julia --project=. scripts/paper/window_counts.jl COURSE WHICH
#
#   COURSE  silvestre (design 3) | variable (design 2)
#   WHICH   plan | row1
#
# The races are re-simulated, so each seed's terms are also checked against the
# journal the programme wrote for that plan or row: the comparison is the
# programme's own evaluation, bit for bit, or the script stops.

using UrbanRaceWaves, Printf, Random, Dates

length(ARGS) == 2 || error("usage: window_counts.jl silvestre|variable plan|row1")
const CRS, WHICH = ARGS
CRS in ("silvestre", "variable") || error("course must be silvestre or variable, got $CRS")
WHICH in ("plan", "row1") || error("which must be plan or row1, got $WHICH")

include("law.jl")
include("options.jl")
include("populations.jl")

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const LAWARG = "enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=0,kernel_reach=5.5,kernel_taper=2.5"   # version 11.14
const KIND, LAWKW = law_spec(LAWARG)
const XSPEC, SPEC, OPTTAG = run_options(["zone=500", "obj=1114", "hmean=1"])
const POP = population_sampler("paced0.031:calibrated33")
const SEEDS = 1:8
m      = law_model(KIND, LAWKW)
cfg    = SimConfig(endtime = 12_000.0, sample_every = 4.0)
N      = 10_000
course = CRS == "silvestre" ? silvestre_course() : variable_course()
const TABLE = CRS == "silvestre" ? 8 : 6
const TAG = "enriched_$(CRS)_p00$(law_tag(LAWKW))_paced0.031_calibrated33$(OPTTAG)"
# The reported plan (scripts/r2_numbers.jl): the 300 s chain on the São Silvestre course, the closed one on the pinch course.
const CHAIN = joinpath(SIMS, "journal_$(TAG)_chain_$(CRS == "silvestre" ? "row2" : "row1")_s20260928.tsv")
const ROWJ = joinpath(SIMS, "journal_score_r2_rows_$(CRS == "silvestre" ? "" : "variable_")calibrated_row_1.tsv")

floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))
# journal lines keyed by seed, for one configuration: the FINAL key of a chain, or
# the only configuration of a row's journal
function entries(path; final::Bool)
    key = nothing
    rows = Dict{Tuple{Int,String,String},Dict{Int,Vector{SubString{String}}}}()
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        k = (parse(Int, f[1]), String(f[2]), String(f[3]))
        get!(rows, k, Dict{Int,Vector{SubString{String}}}())[parse(Int, f[4])] = f
        final && f[17] == "FINAL" && (key = k)
    end
    final || (length(rows) == 1 || error("$path holds $(length(rows)) configurations"); key = only(keys(rows)))
    key === nothing && error("no FINAL entry in $path")
    return key, rows[key]
end

if WHICH == "plan"
    key, J = entries(CHAIN; final = true)
    wc = WaveConfig(key[1], floats(key[2]), floats(key[3]))
    runkw = (population = POP, mixing = 0.0)
else
    key, J = entries(ROWJ; final = false)
    p = only(filter(c -> c.row == 1, published_configs(TABLE)))
    wc = p.wave
    runkw = (population = POP, mixing = 0.0, mixture = scale_mixture(p.mixture, wave_sizes(p.wave, N)))
end

const LOG = joinpath(SIMS, "window_counts_$(CRS)_$(WHICH).txt")
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))
say("="^96)
say("window counts: calibrated field, $(course.name), $WHICH = $wc, started $(now())")
say(describe_options(XSPEC, SPEC))
say("="^96)
ref = objective_reference(m, cfg, course, N, XSPEC, SPEC; seed = 1, population = POP, mixing = 0.0)
say(@sprintf("reference (K=1): T_lost %.2f s, T_span %.1f s", ref.T_lost, ref.T_span))
say("seed   B_max  at (m)  in zone | hard: beyond, zone | mild: beyond, zone | bottleneck | journal")
x0 = XSPEC.x_start
for s in SEEDS
    r = UrbanRaceWaves._evaluate_race(m, cfg, course, N, wc, SPEC, ref, XSPEC; seed = s, runkw...)
    t = r.terms; f = r.crossings
    # bit-identity with the programme's journal: the ten terms, B_max's location and
    # the zone's maximum, printed shortest-round-trip, so text equality is bit equality
    e = J[s]
    same = all(string.((t.lost, t.span, t.safety, t.waves, t.proximity, t.J, t.T_lost,
                        t.T_span, t.Bmax, t.x_Bmax, t.Bmax_zone)) .==
               e[[5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]])
    same || error("seed $s does not reproduce the journal entry of $(WHICH == "plan" ? CHAIN : ROWJ)")
    inzone(peak) = count(k -> f.centres[k] < x0 && peak[k] ≥ 1.0, eachindex(peak))
    hb = length(congested(f; level = :hard)); mb = length(congested(f; level = :mild))
    hz = inzone(f.peak_hard); mz = inzone(f.peak_mild)
    say(@sprintf("%4d  %6.3f  %6.0f   %6.3f | %5d %5d       | %5d %5d       | %-10s | identical",
                 s, t.Bmax, t.x_Bmax, t.Bmax_zone, hb, hz, mb, mz, hb > 0 ? "yes" : "no"))
end
say(@sprintf("candidates every %.0f m: %d beyond the zone, %d inside it; finished %s",
             XSPEC.spacing, count(≥(x0), CrossingField(m, course, XSPEC).centres),
             count(<(x0), CrossingField(m, course, XSPEC).centres), now()))
