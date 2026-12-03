#!/usr/bin/env julia
#
# Score a list of configurations on seeds 1:8, or on the seeds `seeds=` names,
# keeping every replicate, under a chosen law, course, mixing scenario and runner
# field.
#
#     julia --project=. scripts/paper/score_configs.jl LAW COURSE MIXING POP TAG CONFIG...
#                                                [seeds=A:B] [zone=X] [weights=kS]
#
#   LAW      as scripts/paper/law.jl: baseline | enriched | enriched:kernel_ramp=E,...
#            An absent parameter takes the value of the hard-edged law.
#   COURSE   silvestre (Table 8) | variable (design 2, Table 6) | inverted (Table 9)
#   MIXING   the scenario's target misplacement p, as full_optimisation.jl takes it
#   POP      eqpop | calibrated | paced:eqpop | paced:calibrated (scripts/paper/populations.jl)
#   TAG      names the output: records/score_TAG.txt and its journals
#   CONFIG   row:R          published row R of the course's table, AS PRINTED, with
#                           its own mixture whatever MIXING is
#            split:R        published row R's waves and gaps, in the scenario's mixing
#            log:FILE:SA|BO the annealing or BO optimum a full_optimisation log reports
#            wc:K/q1,q2/g1,g2   an explicit configuration
#   seeds=A:B  score on seeds A:B instead of 1:8, so M = B - A + 1. The final pass of
#            full_optimisation.jl scores its fresh seeds, 9:16, the same way.
#   zone=X, weights=kS  as scripts/paper/options.jl: the start zone, and a ±50 % weight
#            vector. The final model's scorings pass zone=500.
#
# Settings are full_optimisation.jl's: N = 10^4, endtime 12 000 s, the 10/05
# objective, the K = 1 reference on seed 1 under the same law, field and scenario.
# Configurations scored in the scenario's mixing share one journal; a printed row
# carries an explicit mixture, which that journal's fingerprint refuses, so each has
# its own. Re-running the same command resumes from the journals. Launch it capped.

using UrbanRaceWaves, Random, Printf, Statistics, Dates

length(ARGS) ≥ 6 ||
    error("usage: score_configs.jl LAW COURSE MIXING POP TAG CONFIG... [seeds=A:B] [zone=X] [weights=kS]")
const LAWARG, CRS, MIXS, POPKIND, STAG = ARGS[1:5]
include("law.jl")
include("options.jl")
const KIND, LAWKW = law_spec(LAWARG)
const CONFIGS = filter(a -> !startswith(a, "seeds=") && !is_run_option(a), ARGS[6:end])
isempty(CONFIGS) && error("no configuration to score")
const XSPEC, SPEC, _ = run_options(filter(is_run_option, ARGS[6:end]))

function seed_range(opts)
    isempty(opts) && return 1:8
    length(opts) == 1 || error("seeds= given more than once")
    ab = parse.(Int, split(only(opts)[7:end], ':'))
    length(ab) == 2 && ab[1] ≤ ab[2] || error("seeds= takes A:B with A ≤ B, got $(only(opts))")
    return ab[1]:ab[2]
end
const SEEDS = seed_range(filter(startswith("seeds="), ARGS[6:end]))
const MIX = parse(Float64, MIXS)
const COURSES = Dict("silvestre" => silvestre_course, "variable" => variable_course,
                     "loop" => silvestre_loop_course,
                     "inverted" => inverted_silvestre_course)
haskey(COURSES, CRS) || error("course must be silvestre, variable, inverted or loop, got $CRS")
const PUBTABLE = Dict("silvestre" => 8, "variable" => 6, "inverted" => 9, "loop" => 8)[CRS]

include("populations.jl")
const POP = population_sampler(POPKIND)
m      = law_model(KIND, LAWKW)
cfg    = SimConfig(endtime = 12_000.0, sample_every = 4.0)
xspec  = XSPEC
spec   = SPEC
N      = 10_000
course = COURSES[CRS]()
const M = length(SEEDS)
const RUNKW = (population = POP, mixing = MIX)

const OUT = joinpath(@__DIR__, "..", "..", "records")
const LOG = joinpath(OUT, "score_$(STAG).txt")
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))

floats(s, sep) = isempty(s) ? Float64[] : parse.(Float64, split(s, sep))
const PUB = published_configs(PUBTABLE)
pubrow(r) = only(filter(c -> c.row == parse(Int, r), PUB))

# name => (configuration, explicit mixture or nothing)
function resolve(c::AbstractString)
    kind, rest = split(c, ':'; limit = 2)
    if kind == "row"
        p = pubrow(rest)
        return p.wave, scale_mixture(p.mixture, wave_sizes(p.wave, N))
    elseif kind == "split"
        return pubrow(rest).wave, nothing
    elseif kind == "log"
        file, phase = rsplit(rest, ':'; limit = 2)
        lines = readlines(joinpath(OUT, file))
        re = Regex("^$phase: K = (\\d+)  q = \\[(.*)\\]  g = \\[(.*)\\]\$")
        i = findlast(l -> occursin(re, l), lines)
        i === nothing && error("no $phase optimum in $file")
        x = match(re, lines[i])
        return WaveConfig(parse(Int, x[1]), floats(x[2], ", "), floats(x[3], ", ")), nothing
    elseif kind == "wc"
        K, q, g = split(rest, '/')
        return WaveConfig(parse(Int, K), floats(q, ','), floats(g, ',')), nothing
    end
    error("unknown configuration $c")
end

# DRYRUN=1 prints what would be scored, and where, and touches nothing.
if get(ENV, "DRYRUN", "") == "1"
    println("TAG     $STAG\nlaw     $m\nfield   $POP\ncourse  $(course.name), Table $PUBTABLE\n",
            "mixing  $MIX, seeds $(first(SEEDS)):$(last(SEEDS))\n", describe_options(xspec, spec))
    for c in CONFIGS
        wc, mix = resolve(c)
        println("  ", rpad(c, 10), wc, mix === nothing ? "" : "  (its own mixture)")
    end
    exit(0)
end

say("="^72)
say("score_configs $STAG: law $LAWARG, course $CRS, mixing $MIX, population $POPKIND, " *
    "M = $M on seeds $(first(SEEDS)):$(last(SEEDS)), started $(now())")
say(describe_options(xspec, spec))
say("="^72)
jobs = [(c, resolve(c)...) for c in CONFIGS]

t0 = time()
ref = objective_reference(m, cfg, course, N, xspec, spec; seed = 1, population = POP, mixing = MIX)
say(@sprintf("reference (K=1): T_lost %.2f s, T_span %.1f s   [%.1f min]",
             ref.T_lost, ref.T_span, (time() - t0) / 60))

jscen = EvalJournal(joinpath(OUT, "journal_score_$(STAG).tsv"); tag = "SCORE")
res = map(jobs) do (name, wc, mix)
    j  = mix === nothing ? jscen :
         EvalJournal(joinpath(OUT, "journal_score_$(STAG)_$(replace(name, ':' => '_')).tsv");
                     tag = "SCORE")
    kw = mix === nothing ? RUNKW : merge(RUNKW, (mixture = mix,))
    t = time()
    e = saa(m, cfg, course, N, wc, spec, ref, xspec; M, seeds = SEEDS, journal = j, kw...)
    realised = mix === nothing ? (MIX > 0 ? mixture_for(wc, N, MIX)[3] : 0.0) :
               sum(mix[w, h] for w in axes(mix, 1), h in axes(mix, 2) if w != h) / N
    say(@sprintf("  %-28s K = %2d  p realised %.4f  J = %.4f ± %.4f   [%.1f min]",
                 name, wc.K, realised, e.J, e.stderr, (time() - t) / 60))
    (name = name, e = e)
end

say("\n--- J per replicate ---")
for r in res
    say(@sprintf("  %-28s ", r.name) * join(@sprintf("%8.4f", t.J) for t in r.e.terms))
end
say(@sprintf("total %.1f min, finished %s", (time() - t0) / 60, now()))
say("="^72)
