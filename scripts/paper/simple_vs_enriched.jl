#!/usr/bin/env julia
#
# The original law against the enriched one on the same plans (the paper's Discussion).
# For K = 1, ..., 7 the best plan with K waves that the four annealing chains of the São
# Silvestre course at m = 0 visited under the enriched law, the mass start at K = 1, is
# scored under the original law (argument `published`) and under the enriched law on five
# fresh seeds, 9:13. scripts/paper/sve_analysis.jl prints the comparison from the two
# records.
#
#     julia --project=. scripts/paper/simple_vs_enriched.jl enriched|published
#
# The best configuration at a K is the one with the lowest mean J on seeds 1:2,
# which every configuration a chain scored has (the chains start at M = 2), so the
# choice is made with common random numbers; on a tie, the one with more seeds. The
# fresh seeds keep that choice, made under the enriched law, from favouring the
# enriched law's scores. Each law is normalized by its own K = 1 reference on seed 1,
# as in the runs: the original law on the unpaced field of the first paper, which it would
# race identically paced, the enriched law on the paced one; both with the start
# zone and each wave's median start speed.

using UrbanRaceWaves, Printf, Random, Statistics, Dates

length(ARGS) == 1 && ARGS[1] in ("enriched", "published") ||
    error("usage: simple_vs_enriched.jl enriched|published")
const WHICH = ARGS[1]

include("law.jl")
include("options.jl")
include("populations.jl")

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const FINAL = "enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=0,kernel_reach=5.5,kernel_taper=2.5"   # version 11.14
const PUBL = "baseline:wave_start_median=true"
const FKIND, FKW = law_spec(FINAL)
const SEEDS = 9:13
const CHAINS = ["row1", "row2", "equal2", "equal6"]
const CHAINTAG = "enriched_silvestre_p00$(law_tag(FKW))_paced0.031_eqpop_zone500_o1114_hmean"

floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))
# every configuration the m = 0 chains scored: (K, q, g) => seed => J
function visited()
    d = Dict{Tuple{Int,Vector{Float64},Vector{Float64}},Dict{Int,Float64}}()
    for c in CHAINS
        for l in eachline(joinpath(SIMS, "journal_$(CHAINTAG)_chain_$(c)_s20260928.tsv"))
            (startswith(l, '#') || startswith(l, "K\t")) && continue
            f = split(l, '\t')
            get!(d, (parse(Int, f[1]), floats(f[2]), floats(f[3])), Dict{Int,Float64}())[parse(Int, f[4])] =
                parse(Float64, f[10])
        end
    end
    return d
end

V = visited()
configs = WaveConfig[WaveConfig(1, Float64[], Float64[])]
const SEL = IOBuffer()
for K in 2:7
    ks = [k for k in keys(V) if k[1] == K && haskey(V[k], 1) && haskey(V[k], 2)]
    isempty(ks) && error("the m = 0 chains visited no configuration with K = $K on seeds 1:2")
    best = argmin(k -> (V[k][1] + V[k][2], -length(V[k])), ks)
    push!(configs, WaveConfig(best...))
    println(SEL, @sprintf("  K = %d: %d visited; best on seeds 1:2 J = %.4f (%d seeds scored): q = %s, g = %s",
                          K, length(ks), (V[best][1] + V[best][2]) / 2, length(V[best]),
                          string(best[2]), string(best[3])))
end

const KIND, LAWKW = law_spec(WHICH == "enriched" ? FINAL : PUBL)
const POP = population_sampler(WHICH == "enriched" ? "paced0.031:eqpop" : "eqpop")
const XSPEC, SPEC, _ = run_options(["zone=500", "obj=1114", "hmean=1"])
m      = law_model(KIND, LAWKW)
cfg    = SimConfig(endtime = 12_000.0, sample_every = 4.0)
N      = 10_000
course = silvestre_course()

const LOG = joinpath(SIMS, "simple_vs_enriched_1114_$(WHICH).txt")
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))
say("="^88)
say("simple against enriched: $WHICH law $m, field $POP, seeds $(first(SEEDS)):$(last(SEEDS)), started $(now())")
say(describe_options(XSPEC, SPEC))
say("the plans, from the four m = 0 chains of the São Silvestre course under the enriched law:")
say(rstrip(String(take!(SEL))))
say("="^88)
get(ENV, "DRYRUN", "") == "1" && exit(0)
t0 = time()
ref = objective_reference(m, cfg, course, N, XSPEC, SPEC; seed = 1, population = POP, mixing = 0.0)
say(@sprintf("reference (K=1): T_lost %.2f s, T_span %.1f s   [%.1f min]", ref.T_lost, ref.T_span, (time() - t0) / 60))
j = EvalJournal(joinpath(SIMS, "journal_sve1114_$(WHICH).tsv"); tag = "SVE")
for wc in configs
    t = time()
    e = saa(m, cfg, course, N, wc, SPEC, ref, XSPEC; M = length(SEEDS), seeds = SEEDS, journal = j,
            population = POP, mixing = 0.0)
    say(@sprintf("  K = %d  J = %.4f ± %.4f  T_lost %.1f s  B_max %.2f  [%.1f min]   %s", wc.K, e.J, e.stderr,
                 mean(x -> x.T_lost, e.terms), mean(x -> x.Bmax, e.terms), (time() - t) / 60,
                 join((@sprintf("%.4f", x.J) for x in e.terms), " ")))
end
say(@sprintf("total %.1f min, finished %s", (time() - t0) / 60, now()))
