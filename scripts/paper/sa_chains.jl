#!/usr/bin/env julia
#
# Repeat annealing chains: is θ*_SA reproducible, and does annealing reach the
# long-gap region at p > 0 when started there?
#
#     julia --project=. scripts/paper/sa_chains.jl LAW COURSE MIXING POP START SEED [zone=X] [weights=kS]
#
#   LAW     as scripts/paper/law.jl, e.g. the law as stated,
#           enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true
#           and the final model's, the same with memory_length=859
#   COURSE  silvestre (design 3, Table 8) | variable (design 2, Table 6) | loop (the two-lap
#           course of §9, silvestre_loop_course, whose starts are Table 8's rows) |
#           inverted (Table 9)
#   MIXING  the scenario's p, e.g. 0.3
#   POP     eqpop | calibrated | paced:eqpop | paced:calibrated (scripts/paper/populations.jl)
#   START   row:R            published row R's waves and gaps, projected into Θ
#                            (row:1 is the start of the runs of 14 October; in
#                            Tables 6 and 8, row 1 is equal thirds at 1 s and row 2
#                            equal thirds at 300 s)
#           equal:K          K equal waves with every gap at g_min, a closed-gap start
#           wc:K/q1,../g1,.. an explicit configuration
#   fixK=1  keep the start's wave count: no split or merge move (SAOptions(split_prob = 0)),
#           the fixed-(K, m) scenarios of version 11.14. MIXING may then be m:M, the
#           exchange count itself, a multiple of 5.
#   SEED    the chain's own random seed. The runs of 14 October used 20260928.
#   zone=X, weights=kS  as scripts/paper/options.jl: the start zone, and a ±50 % weight
#           vector. The final model's runs pass zone=500.
#
# Everything else is the run's: SAOptions(iterations = 200, M0 = 2, Mmax = 6,
# T0 = 0.05, eta = 0.97, anneal_at = 0.3), N = 10⁴, endtime 12 000 s, the K = 1
# reference on seed 1, and CRN seeds 1:6 during the search. The chain's optimum is
# then scored on seeds 1:8 and on fresh seeds 9:16, so it pairs by seed with the
# run's optima and comparators, whose journals hold the same seeds.
#
# Each chain has its own journal and log,
#     records/journal_<TAG>_chain_<start>_s<SEED>.tsv
#     records/sa_chain_<TAG>_<start>_s<SEED>.txt
# with TAG as in full_optimisation.jl. The run's own journal is never written to,
# so nothing that Sections 7 and 8 read from it changes. A killed chain resumes
# from its journal with the same command.
#
# Launch it capped, as full_optimisation.jl's header says.

using UrbanRaceWaves, Printf, Dates, Statistics

length(ARGS) ≥ 6 ||
    error("usage: sa_chains.jl LAW COURSE MIXING POP START SEED [zone=X] [weights=kS]")
include("law.jl")
include("populations.jl")
include("options.jl")
const KIND, LAWKW = law_spec(ARGS[1])
const CRS = lowercase(ARGS[2])
const COURSES = Dict("silvestre" => silvestre_course, "variable" => variable_course,
                     "loop" => silvestre_loop_course,
                     "inverted" => inverted_silvestre_course)
haskey(COURSES, CRS) || error("course must be silvestre, variable, inverted or loop")
const PUBTABLE = Dict("silvestre" => 8, "variable" => 6, "inverted" => 9, "loop" => 8)[CRS]
const MIXARG = ARGS[3]
const POPKIND = ARGS[4]
const POP = population_sampler(POPKIND)
const START = ARGS[5]
const SEED = parse(Int, ARGS[6])
const FIXK = "fixK=1" in ARGS[7:end]
const XSPEC, SPEC, OPTTAG = run_options(filter(!=("fixK=1"), ARGS[7:end]))

m      = law_model(KIND, LAWKW)
cfg    = SimConfig(endtime = 12_000.0, sample_every = 4.0)
xspec  = XSPEC
spec   = SPEC
N      = 10_000
course = COURSES[CRS]()

floats(s) = parse.(Float64, split(s, ','))
function start_config(s)
    if startswith(s, "row:")
        r = parse(Int, s[5:end])
        pc = only(filter(c -> c.row == r, published_configs(PUBTABLE)))
        return project_to_theta(pc.wave, spec)
    elseif startswith(s, "equal:")
        K = parse(Int, s[7:end])
        1 ≤ K ≤ spec.Kmax || error("equal:K needs 1 ≤ K ≤ $(spec.Kmax), got $K")
        return WaveConfig(K, [w / K for w in 1:K-1], fill(spec.gmin, K - 1))
    elseif startswith(s, "wc:")
        K, q, g = split(s[4:end], '/')
        return WaveConfig(parse(Int, K), K == "1" ? Float64[] : floats(q),
                          K == "1" ? Float64[] : floats(g))
    end
    error("START must be row:R, equal:K or wc:K/q/g, got $s")
end
const WC0 = start_config(START)
# The scenario's mixing. `m:M` is the exchange count M of a fixed-(K, m) scenario:
# with K fixed, the target misplacement p = M K (K − 1) / N resolves to exactly M
# in `mixture_for` and `cap_admissible`, whose count is 5·round(pN / (K(K−1)) / 5).
const MCOUNT = startswith(MIXARG, "m:") ? parse(Int, MIXARG[3:end]) : -1
if MCOUNT ≥ 0
    FIXK || error("MIXING m:M is a fixed-(K, m) scenario and needs fixK=1")
    MCOUNT % 5 == 0 || error("the exchange count must be a multiple of 5, got $MCOUNT")
end
const MIX = MCOUNT ≥ 0 ? MCOUNT * WC0.K * (WC0.K - 1) / 10_000 : parse(Float64, MIXARG)
0 <= MIX <= 1 || error("mixing must lie in [0,1], got $MIX")
if MCOUNT > 0
    5 * round(Int, MIX * 10_000 / (WC0.K * (WC0.K - 1)) / 5) == MCOUNT ||
        error("m = $MCOUNT does not resolve to itself at K = $(WC0.K)")
end
const SNAME = startswith(START, "row:") ? "row" * START[5:end] :
              startswith(START, "equal:") ? "equal" * START[7:end] :
              "wc" * first(replace(START[4:end], r"[^0-9]" => ""), 16)

const OUT = joinpath(@__DIR__, "..", "..", "records")
const TAG = "$(KIND)_$(CRS)_" * (MCOUNT ≥ 0 ? "m$(MCOUNT)" : "p" * replace(string(MIX), "." => "")) *
            law_tag(LAWKW) *
            (POPKIND == "eqpop" ? "" : "_" * replace(POPKIND, ':' => '_')) * OPTTAG *
            (FIXK ? "_fixK$(WC0.K)" : "")
const LOG = joinpath(OUT, "sa_chain_$(TAG)_$(SNAME)_s$(SEED).txt")
const JOURNAL = joinpath(OUT, "journal_$(TAG)_chain_$(SNAME)_s$(SEED).tsv")
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))

# DRYRUN=1 prints what the chain would run, and where, and touches nothing.
if get(ENV, "DRYRUN", "") == "1"
    println("TAG     $TAG\nLOG     $(basename(LOG))\nJOURNAL $(basename(JOURNAL))",
            "\nlaw     $m\nfield   $POP\ncourse  $(course.name), Table $PUBTABLE\n",
            "start   $WC0\nmixing  $MIX", MCOUNT ≥ 0 ? " (m = $MCOUNT)" : "",
            FIXK ? "\nK fixed at $(WC0.K): no split or merge move" : "", "\n",
            describe_options(xspec, spec))
    exit(0)
end

say("="^72)
say("annealing chain: $TAG, start $START, seed $SEED, started $(now())")
say(describe_options(xspec, spec))
say("="^72)
jr = EvalJournal(JOURNAL)
say(isempty(jr.entries) ? "journal: new, $(basename(JOURNAL))" :
    "journal: RESUMING from $(length(jr.entries)) evaluations in $(basename(JOURNAL))")
t0 = time()
ref = objective_reference(m, cfg, course, N, xspec, spec; seed = 1, population = POP, mixing = MIX)
say(@sprintf("reference (K=1): T_lost %.2f s, T_span %.1f s   [%.1f min]",
             ref.T_lost, ref.T_span, (time() - t0) / 60))
say("start: $WC0")

ts = time()
jr.tag = "SA"
sa = anneal(m, cfg, course, N, WC0, spec, ref, xspec; population = POP, mixing = MIX,
            journal = jr,
            opts = SAOptions(iterations = 200, M0 = 2, Mmax = 6, T0 = 0.05,
                             eta = 0.97, anneal_at = 0.3, seed = SEED,
                             split_prob = FIXK ? 0.0 : SAOptions().split_prob))
say(@sprintf("SA: K = %d  q = %s  g = %s", sa.best.K, string(sa.best.q), string(sa.best.g)))
say(@sprintf("    %d/%d accepted, %d rejected unadmissible, %d races, %.1f min",
             sa.accepted, length(sa.trace), sa.rejected_infeasible, sa.races,
             (time() - ts) / 60))
say(@sprintf("    journal: %d evaluations replayed, %d computed", jr.replayed, jr.recorded))

# The optimum on seeds 1:8 and 9:16, through the journal, which already holds the
# seeds the search scored it on.
jr.tag = "FINAL"
for seeds in (1:8, 9:16)
    e = saa(m, cfg, course, N, sa.best, spec, ref, xspec; M = length(seeds), seeds,
            population = POP, mixing = MIX, journal = jr)
    say(@sprintf("  seeds %2d:%-2d  J = %.4f ± %.4f   K = %d", first(seeds), last(seeds),
                 e.J, e.stderr, sa.best.K))
end
say(@sprintf("total %.1f h, finished %s", (time() - t0) / 3600, now()))
say("="^72)
