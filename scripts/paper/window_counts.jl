#!/usr/bin/env julia
#
# What the crossing criterion finds, seed by seed, in the calibrated runner field on the
# two courses run at m = 0. For the reported plan and its comparator (row 1 of the
# course's table in the first paper, as printed), on seeds 1:8, under the paper's model:
#
# - B_max beyond the start zone and where it falls, and the largest ratio inside
#   the zone;
# - the candidate locations (every 2 m) at which some window ever reached the hard
#   level, and the mild level, beyond the zone and inside it: a location counts once
#   however many of its windows exceed;
# - whether any bottleneck is found at all, a hard exceedance beyond the zone.
#
#     julia --project=. scripts/paper/window_counts.jl COURSE WHICH [FIELD] [plan=wc:K/q/g planj=FILE]
#
#   COURSE  silvestre | variable (the pinch course)
#   WHICH   plan | row1 | selected
#           selected takes the plan from plan=, with planj= the record of records/ that
#           holds it on seeds 1:8: the plan reported by the protocol of 4 December 2026
#           (scripts/paper/selection_numbers.jl), which need not be the best chain's
#   FIELD   centred33     the calibrated field of the paper (default)
#           calibrated33  the field of the runs before the refit of 4 December 2026,
#                         whose records are kept as superseded
#
# WHICH = plan is the best chain's: of the scenario's chains, the one whose returned plan
# (its FINAL entries) has the lowest mean J on seeds 1:8. The races are simulated again, so
# each seed's terms are also checked against the record written for that plan or row:
# the comparison is the run's own evaluation, bit for bit, or the script stops.
#
# Output: records/window_counts_<COURSE>_<WHICH>.txt (with the suffix _calibrated33 for
# the superseded field). DRYRUN=1 prints the plan and the files, and touches nothing.

using UrbanRaceWaves, Printf, Random, Statistics, Dates

const POSARGS = [a for a in ARGS if !startswith(a, "plan=") && !startswith(a, "planj=")]
const PLANARG  = (o = findfirst(startswith("plan="), ARGS);  o === nothing ? nothing : ARGS[o][6:end])
const PLANJARG = (o = findfirst(startswith("planj="), ARGS); o === nothing ? nothing : ARGS[o][7:end])
length(POSARGS) in (2, 3) || error("usage: window_counts.jl silvestre|variable plan|row1|selected [centred33|calibrated33] [plan=wc:K/q/g planj=FILE]")
const CRS, WHICH = POSARGS[1], POSARGS[2]
const FIELD = length(POSARGS) == 3 ? POSARGS[3] : "centred33"
CRS in ("silvestre", "variable") || error("course must be silvestre or variable, got $CRS")
WHICH in ("plan", "row1", "selected") || error("which must be plan, row1 or selected, got $WHICH")
(WHICH == "selected") == (PLANARG !== nothing && PLANJARG !== nothing) || error("selected goes with plan= and planj=, and only it")
FIELD in ("centred33", "calibrated33") || error("field must be centred33 or calibrated33, got $FIELD")

include("law.jl")
include("options.jl")
include("populations.jl")

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const LAWARG = "enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=0,kernel_reach=5.5,kernel_taper=2.5"   # the paper's law
const KIND, LAWKW = law_spec(LAWARG)
const XSPEC, SPEC, OPTTAG = run_options(["zone=500", "obj=1114", "hmean=1"])
const POP = population_sampler("paced0.031:$FIELD")
const SEEDS = 1:8
m      = law_model(KIND, LAWKW)
cfg    = SimConfig(endtime = 12_000.0, sample_every = 4.0)
N      = 10_000
course = CRS == "silvestre" ? silvestre_course() : variable_course()
const TABLE = CRS == "silvestre" ? 8 : 6
const TAG = "enriched_$(CRS)_p00$(law_tag(LAWKW))_paced0.031_$(FIELD)$(OPTTAG)"
const ROWTAG = FIELD == "centred33" ? "centred" : "calibrated"
const ROWJ = joinpath(SIMS, "journal_score_r2_rows_$(CRS == "silvestre" ? "" : "variable_")$(ROWTAG)_row_1.tsv")

floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))
# journal lines keyed by seed, for one configuration: the FINAL key of a chain, or
# the only configuration of a row's journal
function entries(path; final::Bool, want = nothing)
    key = want
    rows = Dict{Tuple{Int,String,String},Dict{Int,Vector{SubString{String}}}}()
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        k = (parse(Int, f[1]), String(f[2]), String(f[3]))
        get!(rows, k, Dict{Int,Vector{SubString{String}}}())[parse(Int, f[4])] = f
        final && f[17] == "FINAL" && (key = k)
    end
    want === nothing || haskey(rows, want) || error("$path does not hold the plan given")
    (final || want !== nothing) || (length(rows) == 1 || error("$path holds $(length(rows)) configurations"); key = only(keys(rows)))
    key === nothing && return nothing
    return key, rows[key]
end

# The reported plan: the best, on seeds 1:8, of the plans the scenario's chains returned.
function reported_plan()
    re = Regex("^journal_" * replace(TAG, "." => "\\.") * "_chain_([A-Za-z0-9]+)_s([0-9]+)\\.tsv\$")
    best = nothing
    for f in sort(readdir(SIMS))
        match(re, f) === nothing && continue
        e = entries(joinpath(SIMS, f); final = true)
        e === nothing && continue                      # a chain still running
        key, J = e
        all(s -> haskey(J, s), SEEDS) || continue
        μ = mean(parse(Float64, J[s][10]) for s in SEEDS)
        (best === nothing || μ < best[1]) && (best = (μ, joinpath(SIMS, f), key, J))
    end
    best === nothing && error("no finished chain journal matches $re")
    return best[2], best[3], best[4]
end

if WHICH == "plan"
    SRC, key, J = reported_plan()
    wc = WaveConfig(key[1], floats(key[2]), floats(key[3]))
    runkw = (population = POP, mixing = 0.0)
elseif WHICH == "selected"
    startswith(PLANARG, "wc:") || error("plan= takes a wc:K/q/g argument, got $PLANARG")
    a = split(PLANARG[4:end], '/'; keepempty = true)
    length(a) == 3 || error("plan= takes a wc:K/q/g argument, got $PLANARG")
    SRC = joinpath(SIMS, PLANJARG)
    isfile(SRC) || error("no record at $SRC")
    key, J = entries(SRC; final = false, want = (parse(Int, a[1]), String(a[2]), String(a[3])))
    all(s -> haskey(J, s), SEEDS) || error("$PLANJARG does not hold the plan on seeds 1:8")
    wc = WaveConfig(key[1], floats(key[2]), floats(key[3]))
    runkw = (population = POP, mixing = 0.0)
else
    SRC = ROWJ
    isfile(ROWJ) || error("no record at $ROWJ")
    key, J = entries(ROWJ; final = false)
    p = only(filter(c -> c.row == 1, published_configs(TABLE)))
    wc = p.wave
    runkw = (population = POP, mixing = 0.0, mixture = scale_mixture(p.mixture, wave_sizes(p.wave, N)))
end

const LOG = joinpath(SIMS, "window_counts_$(CRS)_$(WHICH)$(FIELD == "centred33" ? "" : "_" * FIELD).txt")
if get(ENV, "DRYRUN", "") == "1"
    println("window counts: field $FIELD, $(course.name), $WHICH = $wc\n  from $(basename(SRC))\n  log  $(basename(LOG))")
    exit(0)
end
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))
say("="^96)
say("window counts: calibrated field ($FIELD), $(course.name), $WHICH = $wc, started $(now())")
say("  from $(basename(SRC))")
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
    same || error("seed $s does not reproduce the record $(basename(SRC))")
    inzone(peak) = count(k -> f.centres[k] < x0 && peak[k] ≥ 1.0, eachindex(peak))
    hb = length(congested(f; level = :hard)); mb = length(congested(f; level = :mild))
    hz = inzone(f.peak_hard); mz = inzone(f.peak_mild)
    say(@sprintf("%4d  %6.3f  %6.0f   %6.3f | %5d %5d       | %5d %5d       | %-10s | identical",
                 s, t.Bmax, t.x_Bmax, t.Bmax_zone, hb, hz, mb, mz, hb > 0 ? "yes" : "no"))
end
say(@sprintf("candidates every %.0f m: %d beyond the zone, %d inside it; finished %s",
             XSPEC.spacing, count(≥(x0), CrossingField(m, course, XSPEC).centres),
             count(<(x0), CrossingField(m, course, XSPEC).centres), now()))
