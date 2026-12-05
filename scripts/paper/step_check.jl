#!/usr/bin/env julia
#
# Is each margin of the paper converged in the integrator step? For one scenario, the
# reported plan and its comparator are scored at a smaller step, paired by seed against
# the margin at the production step of 0.4 s.
#
#     julia --project=. scripts/paper/step_check.jl SCENARIO [dt=0.2] [plan=wc:K/q/g planj=FILE]
#
#   SCENARIO  p00 | p01 | p02 | p03   the São Silvestre course at m = 0 and at p = 0.10, 0.20, 0.30
#             cen3 | cen2             the calibrated field at m = 0, São Silvestre and pinch courses
#
# - The plan, by default: of the scenario's chains, the one whose returned plan (its
#   FINAL entries) has the lowest mean J on seeds 1:8, as scripts/paper/r2_numbers.jl
#   picks it. That was the plan reported until 4 December 2026.
# - plan=wc:K/q/g planj=FILE gives the plan instead: the plan reported by the protocol of
#   4 December 2026 (scripts/paper/selection_numbers.jl, records/selection_plans.tsv),
#   which may be a simple rule or the plan of another chain. FILE is the record of
#   records/ that holds it on seeds 1:8 at the production step. Its scores at the new
#   step go to the same record as the default plan's, which is keyed by plan.
# - The comparator is the paper's: at m = 0, row 1 of the course's table as printed,
#   with its own mixture; at p > 0, the best on seeds 1:8 of the original's three
#   equal waves scored in the scenario (the r2_inscenario records).
# - Both come out of the records, so no plan is typed.
#
# Three steps:
# 1. Seed 1 is simulated again at 0.4 s for both and must equal the records bit for
#    bit, every field: this script scores exactly as the runs did.
# 2. Both are scored on seeds 1:8 at the new step, the K = 1 reference recomputed at
#    that step, each into a record of its own, so a killed run resumes:
#    records/journal_stepcheck_1114_<SCENARIO>_{plan,comparator}_dt<dt>.tsv.
# 3. The margin, plan − comparator, is paired by seed at the two steps.
#
# Log: records/step_check_1114_<SCENARIO>_dt<dt>.txt. DRYRUN=1 prints the plan, the
# comparator and the files, and touches nothing. About 50 min on one core at dt = 0.2.
# scripts/paper/checks_numbers.jl prints the result of every scenario from the records.

using UrbanRaceWaves, Random, Printf, Statistics, Dates

length(ARGS) ≥ 1 || error("usage: step_check.jl SCENARIO [dt=0.2]")
const SCEN = ARGS[1]
const DT = (o = findfirst(startswith("dt="), ARGS); o === nothing ? 0.2 : parse(Float64, ARGS[o][4:end]))
const PLANARG  = (o = findfirst(startswith("plan="), ARGS);  o === nothing ? nothing : ARGS[o][6:end])
const PLANJARG = (o = findfirst(startswith("planj="), ARGS); o === nothing ? nothing : ARGS[o][7:end])
(PLANARG === nothing) == (PLANJARG === nothing) || error("plan= and planj= go together")

include("law.jl")
include("populations.jl")
include("options.jl")
const LAWARG = "enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=0,kernel_reach=5.5,kernel_taper=2.5"   # the paper's law
const KIND, LAWKW = law_spec(LAWARG)
const LAW = law_tag(LAWKW)
const SIMS = joinpath(@__DIR__, "..", "..", "records")

# scenario => (chain tag, course, mixing p, field, comparator journal tag, published table)
const OPTS = ["zone=500", "obj=1114", "hmean=1"]
const O = "_zone500_o1114_hmean"
T3(p) = "enriched_silvestre_p0$(p)$(LAW)_paced0.031_eqpop$O"
const SCENARIOS = Dict(
    "p00"  => (T3(0), "silvestre", 0.0, "paced0.031:eqpop", "r1_rows", 8),
    "p01"  => (T3(1), "silvestre", 0.1, "paced0.031:eqpop", "r2_inscenario_p01", 8),
    "p02"  => (T3(2), "silvestre", 0.2, "paced0.031:eqpop", "r2_inscenario_p02", 8),
    "p03"  => (T3(3), "silvestre", 0.3, "paced0.031:eqpop", "r2_inscenario_p03", 8),
    "cen3" => ("enriched_silvestre_p00$(LAW)_paced0.031_centred33$O", "silvestre", 0.0, "paced0.031:centred33",
               "r2_rows_centred", 8),
    "cen2" => ("enriched_variable_p00$(LAW)_paced0.031_centred33$O", "variable", 0.0, "paced0.031:centred33",
               "r2_rows_variable_centred", 6))
haskey(SCENARIOS, SCEN) || error("SCENARIO must be one of $(join(sort(collect(keys(SCENARIOS))), ", "))")
const TAG, CRS, MIX, POPKIND, CMPTAG, PUBTABLE = SCENARIOS[SCEN]
const LOG = joinpath(SIMS, "step_check_1114_$(SCEN)_dt$(DT).txt")
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))

# ---- the plan and the comparator, from the journals ------------------------
floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))
key(wc) = (wc.K, wc.q, wc.g)
# EvalJournal CREATES a missing file, so an existing journal is opened through this
# guard: a mistyped name must fail, not leave an empty journal in records/.
onfile(p) = (isfile(p) || error("no journal at $p"); EvalJournal(p))
J8(j, wc) = [j.entries[(key(wc)..., s)].J for s in 1:8]
function final_key(path)
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        f[17] == "FINAL" && return WaveConfig(parse(Int, f[1]), floats(f[2]), floats(f[3]))
    end
    return nothing
end

chains = Tuple{String,WaveConfig}[]
re = Regex("^journal_" * replace(TAG, "." => "\\.") * "_chain_([A-Za-z0-9]+)_s([0-9]+)\\.tsv\$")
for f in readdir(SIMS)
    match(re, f) === nothing && continue
    wc = final_key(joinpath(SIMS, f))
    wc === nothing || push!(chains, (joinpath(SIMS, f), wc))
end
const PLANJ, PLAN = if PLANARG === nothing
    isempty(chains) && error("no finished chain journal matches $re")
    argmin(c -> mean(J8(onfile(c[1]), c[2])), chains)
else
    startswith(PLANARG, "wc:") || error("plan= takes a wc:K/q/g argument, got $PLANARG")
    a = split(PLANARG[4:end], '/'; keepempty = true)
    length(a) == 3 || error("plan= takes a wc:K/q/g argument, got $PLANARG")
    wc = WaveConfig(parse(Int, a[1]), floats(a[2]), floats(a[3]))
    p = joinpath(SIMS, PLANJARG)
    jj = onfile(p)
    all(s -> haskey(jj.entries, (key(wc)..., s)), 1:8) || error("$PLANJARG does not hold the plan on seeds 1:8")
    (p, wc)
end

const CMPJ, CMP, CMPMIX = if MIX == 0
    pc = only(filter(c -> c.row == 1, published_configs(PUBTABLE)))
    (joinpath(SIMS, "journal_score_$(CMPTAG)_row_1.tsv"), pc.wave,
     scale_mixture(pc.mixture, wave_sizes(pc.wave, 10_000)))
else
    p = joinpath(SIMS, "journal_score_$(CMPTAG).tsv")
    j = onfile(p)
    ks = unique([(k[1], k[2], k[3]) for k in keys(j.entries) if k[1] == 3])
    ks = [k for k in ks if all(s -> haskey(j.entries, (k..., s)), 1:8)]
    b = argmin(k -> mean(j.entries[(k..., s)].J for s in 1:8), ks)
    (p, WaveConfig(b...), nothing)
end

# ---- the settings of the runs ------------------------------------------------
const POP = population_sampler(POPKIND)
const XSPEC, SPEC, OPTTAG = run_options(OPTS)
OPTTAG == O || error("unexpected options tag $OPTTAG")
m      = law_model(KIND, LAWKW)
xspec  = XSPEC
spec   = SPEC
N      = 10_000
course = CRS == "variable" ? variable_course() : silvestre_course()
config(dt) = SimConfig(dt = dt, endtime = 12_000.0, sample_every = 4.0)
kw(mix) = mix === nothing ? (population = POP, mixing = MIX) :
                            (population = POP, mixing = MIX, mixture = mix)
same(a, b) = UrbanRaceWaves._same_terms(a, b)

if get(ENV, "DRYRUN", "") == "1"
    println("scenario $SCEN at dt = $DT: course $(course.name), p = $MIX, field $POPKIND")
    println("  chains: ", join((basename(c[1]) for c in chains), ", "))
    println("  plan:       $PLAN   (from $(basename(PLANJ)))")
    println("  comparator: $CMP" * (CMPMIX === nothing ? "" : ", with its printed mixture") *
            "   (from $(basename(CMPJ)))")
    println("  log $(basename(LOG))")
    exit(0)
end

say("="^78)
say("step check $SCEN at dt = $DT, started $(now())")
say("  plan:       $PLAN   (from $(basename(PLANJ)))")
say("  comparator: $CMP" * (CMPMIX === nothing ? "" : ", with its printed mixture") *
    "   (from $(basename(CMPJ)))")

# 1. the scoring path reproduces the journals at 0.4 s
t0 = time()
ref4 = objective_reference(m, config(0.4), course, N, xspec, spec; seed = 1, population = POP, mixing = MIX)
jp, jc = onfile(PLANJ), onfile(CMPJ)
e = evaluate(m, config(0.4), course, N, PLAN, spec, ref4, xspec; seed = 1, kw(nothing)...)
okp = same(e, jp.entries[(key(PLAN)..., 1)])
e = evaluate(m, config(0.4), course, N, CMP, spec, ref4, xspec; seed = 1, kw(CMPMIX)...)
okc = same(e, jc.entries[(key(CMP)..., 1)])
say(@sprintf("  dt = 0.4, seed 1, against the journals: plan %s, comparator %s   [%.1f min]",
             okp ? "bit-identical" : "DIFFERENT", okc ? "bit-identical" : "DIFFERENT", (time() - t0) / 60))
(okp && okc) || error("the scoring path does not reproduce the journals; nothing at dt = $DT is comparable")

# 2. both on seeds 1:8 at the new step, through journals of their own
t0 = time()
refd = objective_reference(m, config(DT), course, N, xspec, spec; seed = 1, population = POP, mixing = MIX)
say(@sprintf("  dt = %.2f reference: T_lost %.3f s (%.3f at 0.4), T_span %.1f s (%.1f)   [%.1f min]",
             DT, refd.T_lost, ref4.T_lost, refd.T_span, ref4.T_span, (time() - t0) / 60))
score(wc, mix, tag) = saa(m, config(DT), course, N, wc, spec, refd, xspec; M = 8, seeds = 1:8,
                          journal = EvalJournal(joinpath(SIMS, "journal_stepcheck_1114_$(SCEN)_$(tag)_dt$(DT).tsv")),
                          kw(mix)...)
t0 = time()
ep = score(PLAN, nothing, "plan")
ec = score(CMP, CMPMIX, "comparator")
say(@sprintf("  dt = %.2f, seeds 1:8: plan J %.4f, comparator J %.4f   [%.1f min]", DT, ep.J, ec.J,
             (time() - t0) / 60))

# 3. the margin at both steps, paired by seed
m4 = J8(jp, PLAN) .- J8(jc, CMP)
md = [t.J for t in ep.terms] .- [t.J for t in ec.terms]
d = md .- m4
se(x) = std(x) / sqrt(length(x))
say(@sprintf("  margin, plan − comparator, seeds 1:8: %+.4f ± %.4f at dt = 0.4; %+.4f ± %.4f at dt = %.2f",
             mean(m4), se(m4), mean(md), se(md), DT))
say(@sprintf("  change in the margin: %+.5f ± %.5f, %.1f %% of the margin; plan J %+.5f, comparator J %+.5f",
             mean(d), se(d), 100 * mean(d) / abs(mean(m4)),
             ep.J - mean(J8(jp, PLAN)), ec.J - mean(J8(jc, CMP))))
say(@sprintf("  RESULT %s dt=%.2f margin0.4 %+.5f %.5f margin%.2f %+.5f %.5f change %+.5f %.5f",
             SCEN, DT, mean(m4), se(m4), DT, mean(md), se(md), mean(d), se(d)))
say("finished $(now())")
