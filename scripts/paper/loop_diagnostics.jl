#!/usr/bin/env julia
#
# §9 on the two-lap course: the test of Proposition 3 and the cross-lap share of the
# crowding, for one configuration raced on seeds 1:8 under the final model exactly as
# the loop chains and their comparators were scored (records/launch_loop_2026-11-12.sh).
#
#     julia --project=. scripts/paper/loop_diagnostics.jl CONFIG
#
#   CONFIG  plan   the chains' best on seeds 1:8, the plan the paper reports
#           row1   Table 8's row 1 as printed, thirds unmixed at 1 s (a comparator)
#           row2   Table 8's row 2 as printed, thirds unmixed at 300 s (a comparator)
#           k1     the field started as one wave
#
# Every race but k1's is checked against its journal first, every field bit for bit,
# so the diagnostics are those of the races the paper scores. Kept per race, from the
# loop sweep (stage 1 of every step, one entry per runner on the course), and summed:
# - the kernel mass from runners on the other lap, and the whole (the flag χ of §9);
# - the evaluations, and those whose window held runners of both laps;
# - for κ_split ∈ {0.3, 0.5, 0.7} and group A (lap 1) or B (lap 2), the counts of
#   (predicted, measured): "predicted" is Proposition 3's condition on the counts in
#   the window, n_X < κ_X (n_A + n_B); "measured" is the kernel's, Σ_same K < κ_X Σ K,
#   that a lane of width fraction κ_X, holding only the runner's own lap, lowers his
#   density;
# and, from the crossing counts, B_max, where it falls, the largest ratio in the start
# zone (lap-1 windows included), and the largest in the loop-closure zone.
#
# Output: records/loop_diagnostics_<CONFIG>.txt, with one RESULT line per race and a
# TOTAL line. Launch it capped.

using UrbanRaceWaves, Random, Printf, Statistics, Dates

length(ARGS) == 1 || error("usage: loop_diagnostics.jl plan|row1|row2|k1")
const CONFIG = ARGS[1]
CONFIG in ("plan", "row1", "row2", "k1") || error("CONFIG must be plan, row1, row2 or k1")
include("law.jl")
include("options.jl")
include("populations.jl")

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const LAWARG = "enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=0,kernel_reach=5.5,kernel_taper=2.5"   # version 11.14
const KIND, LAWKW = law_spec(LAWARG)
const XSPEC, SPEC, OPTTAG = run_options(["zone=500", "kloop=0.7", "obj=1114", "hmean=1"])
const TAG = "enriched_loop_p00" * law_tag(LAWKW) * "_paced0.031_eqpop" * OPTTAG
const POP = population_sampler("paced0.031:eqpop")
const SEEDS = 1:8
m      = law_model(KIND, LAWKW)
cfg    = SimConfig(endtime = 12_000.0, sample_every = 4.0)
course = silvestre_loop_course()
N      = 10_000

floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))
function final_key(path)
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        f[17] == "FINAL" && return WaveConfig(parse(Int, f[1]), floats(f[2]), floats(f[3]))
    end
    return nothing
end
key(wc) = (wc.K, wc.q, wc.g)
onfile(p) = (isfile(p) || error("no journal at $p"); EvalJournal(p))

# the configuration, its extra keywords, and the journal its races must reproduce
function configuration()
    if CONFIG == "plan"
        best = nothing
        for st in ("row1", "row2")
            p = joinpath(SIMS, "journal_$(TAG)_chain_$(st)_s20260928.tsv")
            wc = final_key(p)
            wc === nothing && error("the chain from $st has not finished")
            j = onfile(p)
            J8 = mean(j.entries[(key(wc)..., s)].J for s in SEEDS)
            (best === nothing || J8 < best[3]) && (best = (wc, p, J8))
        end
        return best[1], NamedTuple(), best[2]
    elseif CONFIG == "k1"
        return WaveConfig(1, Float64[], Float64[]), NamedTuple(), nothing
    end
    r = CONFIG == "row1" ? 1 : 2
    pc = only(filter(c -> c.row == r, published_configs(8)))
    return pc.wave, (mixture = scale_mixture(pc.mixture, wave_sizes(pc.wave, N)),),
           joinpath(SIMS, "journal_score_r2_rows_loop_row_$r.tsv")
end
const WC, EXTRA, JPATH = configuration()

const LOG = joinpath(SIMS, "loop_diagnostics_$(CONFIG).txt")
say(s) = (open(io -> println(io, s), LOG, "a"); println(s); flush(stdout))
say("="^78)
say("loop diagnostics, $CONFIG, started $(now())")
say("course $(course.name), $(course.nlaps) laps of $(course.lap_length) m; $(describe_options(XSPEC, SPEC))")
say("configuration $WC" * (isempty(EXTRA) ? "" : ", with its printed mixture") *
    (JPATH === nothing ? "" : "; journal $(basename(JPATH))"))
t0 = time()
ref = objective_reference(m, cfg, course, N, XSPEC, SPEC; seed = 1, population = POP, mixing = 0.0)
say(@sprintf("reference (K=1): T_lost %.2f s, T_span %.1f s   [%.1f min]", ref.T_lost, ref.T_span, (time() - t0) / 60))
jr = JPATH === nothing ? nothing : onfile(JPATH)

total = zeros(Float64, UrbanRaceWaves._LOOPDIAG_LEN)
ws = SimWorkspace(m, cfg, course, N)
for s in SEEDS
    t1 = time()
    r = UrbanRaceWaves._evaluate_race(m, cfg, course, N, WC, SPEC, ref, XSPEC; seed = s,
                                  population = POP, mixing = 0.0, race_workspace = ws, EXTRA...)
    if jr !== nothing
        UrbanRaceWaves._same_terms(r.terms, jr.entries[(key(WC)..., s)]) ||
            error("seed $s: the race does not reproduce its journal entry")
    end
    d = copy(ws.loopdiag)
    total .+= d
    f = r.crossings
    zone = [k for k in eachindex(f.centres) if f.anchor[k] < 1]
    say(@sprintf("RESULT seed %d J %.6f Bmax %.4f at %.0f m zone %.4f closure %.4f kmass %.6e kcross %.6e n_eval %d n_mixed %d %s   [%.1f min]",
                 s, r.terms.J, bmax(f), bmax_location(f), bmax_zone(f), maximum(f.peak_hard[zone]),
                 d[1], d[2], round(Int, d[4]), round(Int, d[3]),
                 jr === nothing ? "(no journal)" : "(journal: bit-identical)", (time() - t1) / 60))
end
say("TOTAL " * join((@sprintf("%.17g", v) for v in total), " "))
dg = (crosslap_share = total[2] / total[1], n_eval = total[4], n_mixed = total[3],
      prop3 = reshape(total[5:end], 4, 2, length(UrbanRaceWaves._LOOP_KAPPAS)))
say(@sprintf("cross-lap share of the kernel mass %.5f; mixed windows %.4f%% of %d evaluations",
             dg.crosslap_share, 100 * dg.n_mixed / dg.n_eval, round(Int, dg.n_eval)))
for (c, κ) in enumerate(UrbanRaceWaves._LOOP_KAPPAS), (g, name) in enumerate(("A, lap 1", "B, lap 2"))
    t = dg.prop3[:, g, c]
    n = sum(t)
    κX = g == 1 ? κ : 1 - κ
    say(@sprintf("  κ_split %.1f, %s (κ_X %.1f): agree %.4f of %d; the split lowers his density in %.4f (measured), %.4f (predicted); predicted only %d, measured only %d",
                 κ, name, κX, n > 0 ? (t[1] + t[4]) / n : NaN, round(Int, n),
                 n > 0 ? (t[1] + t[3]) / n : NaN, n > 0 ? (t[1] + t[2]) / n : NaN,
                 round(Int, t[2]), round(Int, t[3])))
end
say(@sprintf("total %.1f h, finished %s", (time() - t0) / 3600, now()))
