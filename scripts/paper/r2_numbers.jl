#!/usr/bin/env julia
#
# R2 of version 11.14 (launched 2026-11-19, ended 2026-11-25): the numbers, from the
# evaluation journals alone. No race is simulated.
#
#     julia --project=. scripts/paper/r2_numbers.jl
#
#   1. the eight scenarios with K free: every chain's plan on seeds 1:8 and 9:16, the
#      best chain on seeds 1:8 (the plan reported is chosen by selection_numbers.jl), the comparators scored in the same
#      scenario, and the paired differences;
#   2. the fixed-(K, m) scenarios: both chains of each, and the better one on seeds 1:8;
#   3. the g_max probe of 23 November;
#   4. the count of evaluations, the smallest B_max beyond the start zone, the largest span,
#      how far the span exceeds the sum of the gaps and the one-wave reference span,
#      and whether the start zone ever holds a ratio above B_max; the same over every record;
#   5 to 11. what the tables and figures need beyond the margins;
#   12. where B_max falls, for the best chain of each scenario and its comparators;
#   13. rows 8 and 1 of the original over the weights of the objective.
#
# The comparators. Without mixing: the original's rows as printed, scored in the
# scenario's field and law; row 1 is the unmixed comparator, and the best row on seeds
# 1:8 is printed beside it (a row may carry its own mixture). With mixing: the
# original's equal thirds at 1, 120 and 300 s under the scenario's exchange mixing, and
# the comparator is the best of the three on seeds 1:8.
#
# A difference is "resolved" (*) when it exceeds twice its paired standard error.
# J = Σ α_k t_k is checked on every line read, at α = (0.25, 0.15, 0.30, 0.10, 0.20).
#
# Output: records/r2_numbers.txt, also printed, and records/r2_plans.tsv, one line
# per scenario (id, the best chain's plan as a wc: argument at the journal's own precision,
# its comparators as score_configs.jl arguments), which the later launchers read.

using Printf, Statistics

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const OUT = joinpath(SIMS, "r2_numbers.txt")
const PLANS = joinpath(SIMS, "r2_plans.tsv")
const ALPHA = (0.25, 0.15, 0.30, 0.10, 0.20)
const U = "ramp0.5_fade0.01_line_median_lambda0_reach5.5_taper2.5"
const O = "zone500_o1114_hmean"
const SEED = 20260928
const Key = Tuple{Int,Vector{Float64},Vector{Float64}}
const S8, F8 = 1:8, 9:16
# The calibrated field of the paper, in the names of its records: the field, the tag of its
# scorings and the prefix of its scenarios' ids. The field of the runs before the refit of
# 4 December 2026 is (calibrated33, calibrated, cal); its records are kept as superseded.
const CALFIELD, CALTAG, CALID = "centred33", "centred", "cen"

rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

struct Rec
    t::NTuple{5,Float64}
    J::Float64
    Tlost::Float64
    Tspan::Float64
    Bmax::Float64
    xB::Float64                # where B_max falls, m
    zone::Float64              # the largest ratio inside the start zone
    tag::String
end
floats(s) = isempty(s) ? Float64[] : parse.(Float64, split(s, ','))
const MINB = Ref((Inf, ""))
const NEVAL = Ref(0)
const MAXSPAN = Ref(0.0)
const NZONE = Ref(0)                          # evaluations whose zone ratio exceeds B_max
# The span against the sum of the gaps. A gap is a clearance, counted from the moment the
# wave before has cleared the start line, and the reference span is one replicate's, so
# T_span ≤ Σg + T_span^ref is no bound: the counters below say how far it fails.
const NETSPAN = Ref(0.0)                      # the largest T_span − Σg
const NOVER = Ref(0)                          # evaluations with T_span > Σg + T_span^ref
const MAXOVER = Ref(0.0)                      # the largest T_span − (Σg + T_span^ref)
const NUNF = Ref(0)                           # evaluations that leave a runner on the course
const COUNTED = Set{String}()                 # the records counted, each once
counters() = (NEVAL[], MAXSPAN[], MINB[], NZONE[], NETSPAN[], NOVER[], MAXOVER[], NUNF[])
restore!(c) = (NEVAL[], MAXSPAN[], MINB[], NZONE[], NETSPAN[], NOVER[], MAXOVER[], NUNF[]) = c
spanline() = @sprintf("largest span less the sum of the gaps %.0f s; span above the gaps plus the K = 1 reference span in %d evaluations, by at most %.0f s; evaluations that leave a runner on the course: %d",
                      NETSPAN[], NOVER[], MAXOVER[], NUNF[])
const RAW = Dict{Key,String}()                # a configuration as the journal writes it

function journal(path)
    isfile(path) || return nothing
    d = Dict{Key,Dict{Int,Rec}}()
    order = Key[]
    fin = nothing
    new = !(basename(path) in COUNTED)
    push!(COUNTED, basename(path))
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        length(f) == 18 || error("$path: not a v2 journal line")
        key = (parse(Int, f[1]), floats(f[2]), floats(f[3]))
        RAW[key] = "wc:$(f[1])/$(f[2])/$(f[3])"
        t = ntuple(i -> parse(Float64, f[4 + i]), 5)
        J = parse(Float64, f[10])
        abs(sum(ALPHA .* t) - J) ≤ 1e-12 || error("$path: J is not Σ α t")
        r = Rec(t, J, parse(Float64, f[11]), parse(Float64, f[12]), parse(Float64, f[13]),
                parse(Float64, f[14]), parse(Float64, f[15]), String(f[17]))
        haskey(d, key) || push!(order, key)
        get!(d, key, Dict{Int,Rec}())[parse(Int, f[4])] = r
        r.tag == "FINAL" && (fin = key)
        new || continue
        NEVAL[] += 1
        MAXSPAN[] = max(MAXSPAN[], r.Tspan)
        r.Bmax < MINB[][1] && (MINB[] = (r.Bmax, basename(path)))
        r.zone > r.Bmax && (NZONE[] += 1)
        net = r.Tspan - sum(key[3]; init = 0.0)
        NETSPAN[] = max(NETSPAN[], net)
        over = net - r.Tspan / t[2]            # t[2] is T_span over the reference span
        over > 0 && (NOVER[] += 1; MAXOVER[] = max(MAXOVER[], over))
        parse(Int, f[16]) > 0 && (NUNF[] += 1)
    end
    return (d = d, order = order, fin = fin)
end
P(name) = joinpath(SIMS, name)
has(c, ss) = c !== nothing && all(s -> haskey(c, s), ss)
Js(c, ss) = [c[s].J for s in ss]
ms(x) = (mean(x), length(x) > 1 ? std(x) / sqrt(length(x)) : NaN)
pm(x) = (a = ms(x); @sprintf("%.4f ± %.4f", a...))
function paired(a, b, ss)                      # a − b on the seeds ss
    (has(a, ss) && has(b, ss)) || return "(missing)"
    d = Js(a, ss) .- Js(b, ss)
    μ, se = ms(d)
    return @sprintf("%+.4f ± %.4f%s (%d/%d below)", μ, se, abs(μ) > 2se ? " *" : "  ",
                    count(<(0), d), length(d))
end
gaps(k::Key) = isempty(k[3]) ? "-" : join((@sprintf("%.0f", g) for g in k[3]), "/")
shares(k::Key) = join((@sprintf("%.0f", 100x) for x in diff(vcat(0.0, k[2], 1.0))), "/")
terms(c, ss) = join((@sprintf("%.4f", ALPHA[k] * mean(c[s].t[k] for s in ss)) for k in 1:5), " ")

# one chain: (plan, seed => record of the plan, evaluations)
function chain(tag, start)
    j = journal(P("journal_$(tag)_chain_$(start)_s$SEED.tsv"))
    (j === nothing || j.fin === nothing) && return nothing
    return (key = j.fin, c = j.d[j.fin], n = sum(length(v) for v in values(j.d)))
end
# a scoring journal with one configuration, seeds merged from the _s9 twin
function single(tagbase, suffix)
    a = journal(P("journal_score_$(tagbase)$(suffix).tsv"))
    a === nothing && return nothing
    c = copy(a.d[only(a.order)])
    b = journal(P("journal_score_$(tagbase)_s9$(suffix).tsv"))
    b === nothing || merge!(c, b.d[only(b.order)])
    return (key = only(a.order), c = c)
end
# a scoring journal with several configurations, in order, seeds merged likewise
function several(tagbase)
    a = journal(P("journal_score_$(tagbase).tsv"))
    a === nothing && return []
    b = journal(P("journal_score_$(tagbase)_s9.tsv"))
    return [(key = k, c = (b === nothing || !haskey(b.d, k)) ? a.d[k] : merge(a.d[k], b.d[k])) for k in a.order]
end

# The scenarios: id, title, the chains' journal tag, the starts, and the comparators
# as (name, score_configs argument, record).
function rows(tagbase, rs)
    out = []
    for r in rs
        s = single(tagbase, "_row_$r")
        s === nothing || push!(out, ("row $r", "row:$r", s.c))
    end
    return out
end
function splits(tagbase)
    s = several(tagbase)
    length(s) == 3 || error("$tagbase: expected the three equal-thirds plans")
    issorted([x.key[3][1] for x in s[[1, 3]]]) || error("$tagbase: not split:1, split:4, split:2 in order")
    # the launcher scored split:1 split:4 split:2, the gaps 1, 120, 300 s
    args = ("split:1", "split:4", "split:2")
    return [(@sprintf("thirds at %.0f s", s[i].key[3][1]), args[i], s[i].c) for i in (1, 2, 3)]
end
const E = "enriched_silvestre"
const SCEN = [
    ("d3_m0", "São Silvestre, m = 0", "$(E)_p00_$(U)_paced0.031_eqpop_$O",
     ("row1", "row2", "equal2", "equal6"), () -> rows("r1_rows", 1:8), false),
    ("d3_p01", "São Silvestre, p = 0.10", "$(E)_p01_$(U)_paced0.031_eqpop_$O",
     ("row1", "row2"), () -> splits("r2_inscenario_p01"), true),
    ("d3_p02", "São Silvestre, p = 0.20", "$(E)_p02_$(U)_paced0.031_eqpop_$O",
     ("row1", "row2"), () -> splits("r2_inscenario_p02"), true),
    ("d3_p03", "São Silvestre, p = 0.30", "$(E)_p03_$(U)_paced0.031_eqpop_$O",
     ("row1", "row2"), () -> splits("r2_inscenario_p03"), true),
    (CALID * "3", "calibrated field (33 runners), São Silvestre, m = 0",
     "$(E)_p00_$(U)_paced0.031_$(CALFIELD)_$O", ("row1", "row2"), () -> rows("r2_rows_$CALTAG", 1:8), false),
    (CALID * "2", "calibrated field (33 runners), pinch course, m = 0",
     "enriched_variable_p00_$(U)_paced0.031_$(CALFIELD)_$O", ("row1", "row2"),
     () -> rows("r2_rows_variable_$CALTAG", 1:2), false),
    ("control", "the original law, São Silvestre, m = 0", "baseline_silvestre_p00_median_$O",
     ("row1", "row2"), () -> rows("r2_rows_published", 1:8), false),
    ("loop", "two-lap course, m = 0, κ_loop = 0.7",
     "enriched_loop_p00_$(U)_paced0.031_eqpop_zone500_kloop0.7_o1114_hmean", ("row1", "row2"),
     () -> rows("r2_rows_loop", 1:2), false),
]

say("R2 of version 11.14, from the journals; written ", basename(OUT))
say("N = 10⁴, paced field σ_δ = 0.031, start zone 500 m, α = ", ALPHA, ", K_max = 7, g_max = 400 s.")
say("Chains: seed $SEED. row1 is the closed start, row2 the 300 s start.")

say("\n1. THE SCENARIOS WITH K FREE")
plans = String[]
for (id, title, tag, starts, comps, mixed) in SCEN
    say("\n  ", title, "   [", id, "]")
    ch = [(s, chain(tag, s)) for s in starts]
    ch = [(s, c) for (s, c) in ch if c !== nothing]
    isempty(ch) && (say("    (no chain ended)"); continue)
    for (s, c) in ch
        say(@sprintf("    %-7s K = %d  shares %s  gaps %s  (%d evaluations)", s, c.key[1], shares(c.key),
                     gaps(c.key), c.n))
        say(@sprintf("            J 1:8 %s   9:16 %s   terms 1:8 %s   B_max %.2f  T_lost %.1f  T_span %.0f",
                     pm(Js(c.c, S8)), pm(Js(c.c, F8)), terms(c.c, S8), mean(c.c[s].Bmax for s in S8),
                     mean(c.c[s].Tlost for s in S8), mean(c.c[s].Tspan for s in S8)))
    end
    bs, b = ch[argmin([mean(Js(c.c, S8)) for (_, c) in ch])]
    say("    best chain on seeds 1:8: the chain from ", bs, any(≥(399.9), b.key[3]) ? "; g_max is ACTIVE" : "")
    for (s, c) in ch
        s == bs || say(@sprintf("      %-7s − best chain 1:8 %s   9:16 %s", s, paired(c.c, b.c, S8), paired(c.c, b.c, F8)))
    end
    cs = [x for x in comps() if has(x[3], S8)]
    for (name, _, c) in cs
        say(@sprintf("    %-16s J 1:8 %s   %s   best chain − it: 1:8 %s   9:16 %s", name, pm(Js(c, S8)),
                     has(c, F8) ? "9:16 " * pm(Js(c, F8)) : "9:16 (not scored)     ",
                     paired(b.c, c, S8), paired(b.c, c, F8)))
    end
    isempty(cs) && continue
    best = cs[argmin([mean(Js(c, S8)) for (_, _, c) in cs])]
    cmp = mixed ? [best] : unique([cs[1], best])
    say("    comparator", length(cmp) > 1 ? "s" : "", ": ", join((x[1] for x in cmp), ", and the best row on seeds 1:8, "))
    for x in cmp
        d = Js(b.c, S8) .- Js(x[3], S8)
        say(@sprintf("      against %s: %+.1f %% of its J on seeds 1:8", x[1], 100mean(d) / mean(Js(x[3], S8))))
    end
    push!(plans, join((id, RAW[b.key], join((x[2] for x in cmp), ' ')), '\t'))
end
open(io -> foreach(l -> println(io, l), plans), PLANS, "w")

say("\n2. THE FIXED-(K, m) SCENARIOS, São Silvestre; p = m K (K − 1) / N")
say("   K   m     p      closed start: J 1:8, 9:16           300 s start: J 1:8, 9:16            300 s − closed, 1:8        gaps of the better chain on 1:8")
levels(K) = (mm = 5 * (1000 ÷ (K * (K - 1))); (0, 5 * (mm ÷ 4 ÷ 5), 5 * (mm ÷ 2 ÷ 5), 5 * (3mm ÷ 4 ÷ 5)))
longname(K) = "wc" * first(replace(join((@sprintf("%.6f", w / K) for w in 1:K-1), ",") |> s -> "$K/$s/" *
                                   join(fill("300", K - 1), ","), r"[^0-9]" => ""), 16)
lowest = (Inf, "")
unmixed = Dict{Int,Any}()                     # K => the better chain on seeds 1:8, without mixing
for K in 2:7, m in levels(K)
    tag = "$(E)_m$(m)_$(U)_paced0.031_eqpop_$(O)_fixK$K"
    a, b = chain(tag, "equal$K"), chain(tag, longname(K))
    (a === nothing || b === nothing) && (say(@sprintf("   %d  %4d   (a chain is missing)", K, m)); continue)
    w = mean(Js(a.c, S8)) ≤ mean(Js(b.c, S8)) ? a : b
    m == 0 && (unmixed[K] = w)
    say(@sprintf("   %d  %4d  %.3f   %s, %s   %s, %s   %s   %s%s", K, m, m * K * (K - 1) / 1e4,
                 pm(Js(a.c, S8)), pm(Js(a.c, F8)), pm(Js(b.c, S8)), pm(Js(b.c, F8)), paired(b.c, a.c, S8),
                 gaps(w.key), any(≥(399.9), w.key[3]) ? "  (g_max active)" : ""))
    if mean(Js(w.c, S8)) < lowest[1]
        global lowest = (mean(Js(w.c, S8)), @sprintf("K = %d, m = %d: J %s on 1:8, %s on 9:16, shares %s, gaps %s",
                                                     K, m, pm(Js(w.c, S8)), pm(Js(w.c, F8)), shares(w.key), gaps(w.key)))
    end
end
say("   lowest J on seeds 1:8: ", lowest[2])
# the step from K to K + 1 waves without mixing: for each K the plan of the better chain on
# seeds 1:8 (the first row of that K above), one plan minus the other, paired by seed
say("   without mixing, one more wave (K + 1 minus K, the better chain of each on seeds 1:8):")
for K in 2:6
    (haskey(unmixed, K) && haskey(unmixed, K + 1)) || continue
    say(@sprintf("     K = %d − K = %d   1:8 %s   9:16 %s", K + 1, K, paired(unmixed[K+1].c, unmixed[K].c, S8),
                 paired(unmixed[K+1].c, unmixed[K].c, F8)))
end

say("\n3. THE g_max PROBE (23 November): each plan with its bound-sitting gaps raised, seeds 1:8")
for t in ("p03", "K4m205", "K5m185")
    j = journal(P("journal_score_gmax_$t.tsv"))
    j === nothing && (say("   $t: (not scored)"); continue)
    base = j.d[j.order[1]]
    for k in j.order
        say(@sprintf("   %-8s gaps %-20s J %s  T_span %.0f  B_max %.3f%s", t, gaps(k), pm(Js(j.d[k], S8)),
                     mean(j.d[k][s].Tspan for s in S8), mean(j.d[k][s].Bmax for s in S8),
                     k == j.order[1] ? "" : "   − at 400 s: " * paired(j.d[k], base, S8)))
    end
end

# the curves J(m) and the regime diagram are read too, for the counts of section 4
for f in readdir(SIMS)
    (startswith(f, "journal_score_r4_") || startswith(f, "journal_score_r5_") ||
     startswith(f, "journal_score_r2_inscenario_published") ||
     startswith(f, "journal_score_r2_inscenario_$CALTAG")) && journal(P(f))
end
say("\n4. OVER THE ", NEVAL[], " EVALUATIONS READ (R2's chains and scorings, R4, R5, the probe; R1's rows of section 1)")
say(@sprintf("   smallest B_max beyond the start zone: %.3f (%s)", MINB[]...))
say(@sprintf("   largest span: %.0f s (T_max = 10 800 s)", MAXSPAN[]))
say("   evaluations whose largest ratio inside the start zone exceeds B_max: ", NZONE[])
say("   ", spanline())
# Every other record of the repository: the superseded field, the checks under other
# settings (window speed, kernel, step, recorder, K_max = 10) and the later scorings.
let skipped = String[]
    for f in sort(readdir(SIMS))
        (startswith(f, "journal_") && endswith(f, ".tsv") && !(f in COUNTED)) || continue
        before = counters()
        try
            journal(P(f))
        catch                      # a record being written by a run in progress: not counted
            restore!(before)
            push!(skipped, f)
        end
    end
    say("   over every record of the repository, ", length(COUNTED) - length(skipped), " files and ", NEVAL[],
        " evaluations: smallest B_max ", @sprintf("%.3f", MINB[][1]), "; largest ratio inside the start zone above B_max in ",
        NZONE[], " evaluations; largest span ", @sprintf("%.0f", MAXSPAN[]), " s; ", spanline(),
        isempty(skipped) ? "" : "; NOT READ: " * join(skipped, ", "))
end

# ---------------------------------------------------------------------------------------
# What the paper's tables need beyond the margins (Sections 7.1, 7.2, 10).
# ---------------------------------------------------------------------------------------
resolved(a, b, ss) = (d = Js(a, ss) .- Js(b, ss); μ = mean(d); se = std(d) / sqrt(length(d)); abs(μ) > 2se ? sign(μ) : 0.0)
pd(a, b, ss) = (d = Js(a, ss) .- Js(b, ss); @sprintf("%+.4f ± %.4f%s", mean(d), std(d) / sqrt(length(d)),
                                                    abs(mean(d)) > 2std(d) / sqrt(length(d)) ? " *" : "  "))
const MODELS = (("original law", "r2_rows_published", "r2_inscenario_published_p0", "r6_split4_published"),
                ("enriched, one coefficient", "r1_rows", "r2_inscenario_p0", "r6_split4_enriched"),
                ("enriched, calibrated", "r2_rows_$CALTAG", "r2_inscenario_$(CALTAG)_p0", "r6_split4_$CALTAG"))
R = Dict(name => [single(tb, "_row_$r").c for r in 1:8] for (name, tb, _, _) in MODELS)

say("\n5. THE ORIGINAL'S EIGHT ROWS UNDER THE THREE MODELS, seeds 1:8 (Table threefields)")
for (name, _, _, _) in MODELS
    c = R[name]
    J = [mean(Js(c[r], S8)) for r in 1:8]
    b = argmin(J)
    say(@sprintf("   %-26s %s   best row %d; rows not resolved worse than it: %s", name,
                 join((@sprintf("%.4f", x) for x in J), " "), b,
                 join((r for r in 1:8 if r != b && resolved(c[r], c[b], S8) <= 0), ",")))
    say("       ranking: ", join(("r$r" for r in sortperm(J)), " < "),
        "   row 8 − row 1: ", pd(c[8], c[1], S8), "   terms: ",
        join((@sprintf("%+.4f", ALPHA[k] * (mean(c[8][s].t[k] for s in S8) - mean(c[1][s].t[k] for s in S8))) for k in 1:5), " "))
    say(@sprintf("       row 1: T_lost %.1f s, B_max %.2f; row 8: T_lost %.1f s, B_max %.2f", mean(c[1][s].Tlost for s in S8),
                 mean(c[1][s].Bmax for s in S8), mean(c[8][s].Tlost for s in S8), mean(c[8][s].Bmax for s in S8)))
end
function kendall(a, b)
    n = length(a); s = 0
    for i in 1:n-1, j in i+1:n
        s += sign(a[i] - a[j]) * sign(b[i] - b[j])
    end
    return s / (n * (n - 1) / 2)
end
let names = [m[1] for m in MODELS]
    J(n) = [mean(Js(R[n][r], S8)) for r in 1:8]
    rk(n) = invperm(sortperm(J(n)))
    for (a, b) in ((1, 2), (1, 3), (2, 3))
        both = 0; alike = 0; onlya = 0; onlyb = 0
        for i in 1:7, j in i+1:8
            x = resolved(R[names[a]][i], R[names[a]][j], S8); y = resolved(R[names[b]][i], R[names[b]][j], S8)
            x != 0 && y != 0 && (both += 1; alike += x == y)
            x != 0 && y == 0 && (onlya += 1)
            x == 0 && y != 0 && (onlyb += 1)
        end
        say(@sprintf("   %s / %s: Kendall τ %+.3f, %d rows change rank; of 28 pairs %d resolved in both, %d ordered alike; %d in the first only, %d in the second only",
                     names[a], names[b], kendall(J(names[a]), J(names[b])), count(rk(names[a]) .!= rk(names[b])), both, alike, onlya, onlyb))
    end
end

say("\n6. MIXING AT A FIXED GAP (Table lawmixing), paired on seeds 1:8; rows (p, gap): 1 (0, 1) 2 (0, 300) 3 (.1, 1) 4 (.1, 120) 5 (.1, 300) 6 (.3, 1) 7 (.3, 120) 8 (.3, 300)")
for (label, hi, lo) in (("1 s, 0 to 0.30", 6, 1), ("1 s, 0 to 0.10", 3, 1), ("120 s, 0.10 to 0.30", 7, 4), ("300 s, 0 to 0.10", 5, 2),
                        ("300 s, 0.10 to 0.30", 8, 5), ("300 s, 0 to 0.30", 8, 2))
    say(@sprintf("   %-20s %s", label, join((pd(R[n][hi], R[n][lo], S8) for (n, _, _, _) in MODELS), "   ")))
end

say("\n7. GAP AGAINST MIXING (Table gapmix), J on seeds 1:8; per level: 1 s, 120 s, 300 s, then the best gap and the gaps not resolved worse")
for (name, _, insc, s4) in MODELS
    c = R[name]
    j4 = journal(P("journal_score_$s4.tsv"))
    grid = Dict{Float64,Vector{Any}}()
    j4 === nothing || (grid[0.0] = [c[1], j4.d[only(j4.order)], c[2]])
    grid[0.1] = [c[3], c[4], c[5]]
    grid[0.3] = [c[6], c[7], c[8]]
    j2 = journal(P("journal_score_$(insc)2.tsv"))
    j2 === nothing || (grid[0.2] = [j2.d[k] for k in j2.order])
    for p in sort(collect(keys(grid)))
        g = grid[p]
        J = [mean(Js(x, S8)) for x in g]
        b = argmin(J)
        say(@sprintf("   %-26s p = %.2f   %s   best %s; not resolved worse: %s", name, p, join((@sprintf("%.4f", x) for x in J), " "),
                     ("1 s", "120 s", "300 s")[b], join((("1 s", "120 s", "300 s")[i] for i in 1:3 if i != b && resolved(g[i], g[b], S8) <= 0), ", ")))
    end
    if haskey(grid, 0.0) && haskey(grid, 0.2)
        for (gi, gl) in ((1, "1 s"), (2, "120 s"), (3, "300 s"))
            say(@sprintf("       at %-5s  p 0.10 − 0: %s   0.20 − 0: %s   0.30 − 0: %s   0.30 − 0.20: %s", gl, pd(grid[0.1][gi], grid[0.0][gi], S8),
                         pd(grid[0.2][gi], grid[0.0][gi], S8), pd(grid[0.3][gi], grid[0.0][gi], S8), pd(grid[0.3][gi], grid[0.2][gi], S8)))
        end
    end
end

# a comparator's records in a scoring of TAG_id: a row has its own journal, a split
# follows the plan in the plan's journal
function scored(tag, id, arg, j, i)
    startswith(arg, "row:") || return j.d[j.order[1 + i]]
    r = journal(P("journal_score_$(tag)_$(id)_row_$(arg[5:end]).tsv"))
    return r.d[only(r.order)]
end
say("\n8. THE BEST CHAIN OF EACH SCENARIO ON SEEDS 1:8: decomposition against each comparator on seeds 1:8, and the M = 32 pass (the plans reported: selection_numbers.txt)")
for (id, title, tag, starts, comps, mixed) in SCEN
    ch = [chain(tag, s) for s in starts]; ch = [c for c in ch if c !== nothing]
    b = ch[argmin([mean(Js(c.c, S8)) for c in ch])]
    cs = [x for x in comps() if has(x[3], S8)]
    best = cs[argmin([mean(Js(c, S8)) for (_, _, c) in cs])]
    cmp = mixed ? [best] : unique([cs[1], best])
    say("   ", title, ": K = ", b.key[1], ", q = (", join((@sprintf("%.3f", x) for x in b.key[2]), ", "), "), g = (",
        join((@sprintf("%.1f", x) for x in b.key[3]), ", "), "); smallest wave ", @sprintf("%.0f", 1e4 * minimum(diff(vcat(0.0, b.key[2], 1.0)))), " runners")
    j32 = journal(P("journal_score_m32_$id.tsv"))
    jck = journal(P("journal_score_m32check_$id.tsv"))
    for (name, arg, c) in cmp
        say(@sprintf("     − %-16s terms %s   Δ %+.4f   T_lost %.1f / %.1f   B_max %.2f / %.2f   T_span %.0f / %.0f", name,
                     join((@sprintf("%+.4f", ALPHA[k] * (mean(b.c[s].t[k] for s in S8) - mean(c[s].t[k] for s in S8))) for k in 1:5), " "),
                     mean(Js(b.c, S8)) - mean(Js(c, S8)), mean(b.c[s].Tlost for s in S8), mean(c[s].Tlost for s in S8),
                     mean(b.c[s].Bmax for s in S8), mean(c[s].Bmax for s in S8), mean(b.c[s].Tspan for s in S8), mean(c[s].Tspan for s in S8)))
    end
    if j32 === nothing || !has(j32.d[j32.order[1]], 17:48)
        say("     M = 32: (not scored yet)")
        continue
    end
    p32 = j32.d[j32.order[1]]
    for (i, (name, arg, c)) in enumerate(cmp)
        c32 = scored("m32", id, arg, j32, i)
        has(c32, 17:48) || (say("     M = 32 against $name: (not scored yet)"); continue)
        d = Js(p32, 17:48) .- Js(c32, 17:48)
        all40 = vcat(Js(b.c, F8) .- Js(c, F8), d)
        d8 = Js(b.c, S8) .- Js(c, S8)
        say(@sprintf("     M = 32 against %-8s J32 %.4f / %.4f   Δ %+.4f ± %.4f%s (%+.1f %%)   lower on %d of 32   seeds 9:48: %+.4f ± %.4f   selection − 17:48: %+.4f ± %.4f",
                     name, mean(Js(p32, 17:48)), mean(Js(c32, 17:48)), mean(d), std(d) / sqrt(32), abs(mean(d)) > 2std(d) / sqrt(32) ? " *" : "",
                     100mean(d) / mean(Js(c32, 17:48)), count(<(0), d), mean(all40), std(all40) / sqrt(40),
                     mean(d8) - mean(d), sqrt(var(d8) / 8 + var(d) / 32)))
        if jck !== nothing
            ok = jck.d[jck.order[1]][16].J == b.c[16].J && scored("m32check", id, arg, jck, i)[16].J == c[16].J
            say("       seed-16 check against the chain's and the comparator's journals: ", ok ? "bit-identical" : "DIFFERS")
        end
    end
end

say("\n9. THE SHAPE OF J(m) (R4): each plan across the exchange counts, seeds 1:32; J at each m, in order of m")
for K in 2:7
    cur = Dict{Key,Vector{Tuple{Int,Float64,Float64,Float64,Float64}}}()
    ord = Key[]
    fs = filter(f -> startswith(f, "journal_score_r4_K$(K)_m"), readdir(SIMS))
    for f in sort(fs; by = f -> parse(Int, match(r"_m(\d+)\.tsv", f)[1]))
        m = parse(Int, match(r"_m(\d+)\.tsv", f)[1])
        j = journal(P(f))
        for k in j.order
            has(j.d[k], 1:32) || continue
            haskey(cur, k) || push!(ord, k)
            x = Js(j.d[k], 1:32)
            push!(get!(cur, k, []), (m, mean(x), std(x) / sqrt(32), mean(j.d[k][s].Tlost for s in 1:32), mean(j.d[k][s].Bmax for s in 1:32)))
        end
    end
    for k in ord
        v = cur[k]
        im = argmin([x[2] for x in v])
        say(@sprintf("   K = %d  shares %s  gaps %s: %d counts, m = %d..%d", K, shares(k), gaps(k), length(v), v[1][1], v[end][1]))
        say("       m:      ", join((@sprintf("%5d", x[1]) for x in v), " "))
        say("       J:      ", join((@sprintf("%.3f", x[2]) for x in v), " "))
        say("       T_lost: ", join((@sprintf("%5.0f", x[4]) for x in v), " "))
        say("       B_max:  ", join((@sprintf("%5.2f", x[5]) for x in v), " "))
        say(@sprintf("       J(0) %.4f, minimum %.4f at m = %d, J at the largest m %.4f; standard errors %.4f to %.4f; steps down %d, up %d",
                     v[1][2], v[im][2], v[im][1], v[end][2], minimum(x[3] for x in v), maximum(x[3] for x in v),
                     count(i -> v[i+1][2] < v[i][2], 1:length(v)-1), count(i -> v[i+1][2] > v[i][2], 1:length(v)-1)))
    end
end

say("\n10. THE REGIME DIAGRAM (R5): K equal waves, every gap g, m = 0, seeds 1:5")
j1 = journal(P("journal_score_r5_regime_K1.tsv"))
j1 === nothing || say(@sprintf("   K = 1: J %.4f, B_max %.3f, T_lost %.1f", mean(Js(j1.d[only(j1.order)], 1:5)),
                               mean(j1.d[only(j1.order)][s].Bmax for s in 1:5), mean(j1.d[only(j1.order)][s].Tlost for s in 1:5)))
for K in 2:7
    j = journal(P("journal_score_r5_regime_K$K.tsv"))
    j === nothing && continue
    c = [j.d[k] for k in j.order]
    J = [mean(Js(x, 1:5)) for x in c]
    mov = maximum(maximum(abs(ALPHA[k] * (mean(x[s].t[k] for s in 1:5) - mean(c[1][s].t[k] for s in 1:5))) for k in (1, 3, 4, 5)) for x in c)
    say(@sprintf("   K = %d  g = %s: J %s   B_max %.3f to %.3f, T_lost %.1f to %.1f; largest move of a weighted term but the span %.1e", K,
                 join((@sprintf("%.0f", k[3][1]) for k in j.order), "/"), join((@sprintf("%.4f", x) for x in J), " "),
                 extrema(mean(x[s].Bmax for s in 1:5) for x in c)..., extrema(mean(x[s].Tlost for s in 1:5) for x in c)..., mov))
end

say("\n11. EVERY CHAIN AGAINST ITS SCENARIO'S COMPARATORS, paired (Table enrichedruns)")
for (id, title, tag, starts, comps, mixed) in SCEN
    cs = [x for x in comps() if has(x[3], S8)]
    best = cs[argmin([mean(Js(c, S8)) for (_, _, c) in cs])]
    cmp = mixed ? [best] : unique([cs[1], best])
    for s in starts
        c = chain(tag, s)
        c === nothing && continue
        for (name, _, x) in cmp
            say(@sprintf("   %-8s %-7s K = %d  J %.4f / %.4f   − %-16s 1:8 %s   9:16 %s   (cmp J %.4f / %.4f)", id, s, c.key[1],
                         mean(Js(c.c, S8)), mean(Js(c.c, F8)), name, pd(c.c, x, S8), pd(c.c, x, F8), mean(Js(x, S8)), mean(Js(x, F8))))
        end
    end
end

say("\n12. WHERE B_max FALLS (m): the best chain of each scenario and its comparators, on seeds 1:8, 9:16 and 17:48")
xr(c, ss) = (v = [c[s].xB for s in ss if haskey(c, s)]; isempty(v) ? Float64[] : v)
fx(v) = isempty(v) ? "     -      " : @sprintf("%4.0f to %4.0f", extrema(v)...)
let all48 = Dict{String,Vector{Float64}}(), first8 = Dict{String,Vector{Float64}}()
    for (id, title, tag, starts, comps, mixed) in SCEN
        ch = [chain(tag, s) for s in starts]; ch = [c for c in ch if c !== nothing]
        isempty(ch) && continue
        b = ch[argmin([mean(Js(c.c, S8)) for c in ch])]
        cs = [x for x in comps() if has(x[3], S8)]
        isempty(cs) && continue
        best = cs[argmin([mean(Js(c, S8)) for (_, _, c) in cs])]
        cmp = mixed ? [best] : unique([cs[1], best])
        j32 = journal(P("journal_score_m32_$id.tsv"))
        crs = id == "loop" ? "two-lap course (position on the lap)" : occursin("_variable_", tag) ? "pinch course" : "São Silvestre course"
        say("   ", title)
        who = Any[("best chain", b.c, j32 === nothing ? nothing : j32.d[j32.order[1]])]
        for (i, (name, arg, c)) in enumerate(cmp)
            push!(who, (name, c, j32 === nothing ? nothing : scored("m32", id, arg, j32, i)))
        end
        for (name, c, c32) in who
            v8, v16, v48 = xr(c, S8), xr(c, F8), c32 === nothing ? Float64[] : xr(c32, 17:48)
            say(@sprintf("     %-16s 1:8 %s   9:16 %s   17:48 %s", name, fx(v8), fx(v16), fx(v48)))
            append!(get!(all48, crs, Float64[]), v8, v16, v48)
            append!(get!(first8, crs, Float64[]), v8)
        end
    end
    for crs in sort(collect(keys(all48)))
        say(@sprintf("   %s, every plan and comparator above: %s on all the seeds scored, %s on seeds 1:8", crs, fx(all48[crs]), fx(first8[crs])))
    end
end

say("\n13. ROWS 8 AND 1 OVER THE WEIGHTS, seeds 1:8; d_k is the mean of term k of row 8 minus row 1 (three waves both, so d_4 = 0)")
# J is linear in the weights: J(row 8) − J(row 1) = Σ_k α_k d_k, and row 8 wins where it is negative.
# - With the other weights held at the paper's values the sign changes at α_3 = −(α_1 d_1 + α_2 d_2 + α_5 d_5) / d_3.
# - On the edge of the simplex that joins the safety weight to weight k, at α_3 = d_k / (d_k − d_3).
# - For a weight vector uniform on the simplex and distinct d_k,
#       P(Σ_k α_k d_k > 0) = Σ_{k: d_k > 0} d_k⁴ / Π_{j ≠ k} (d_k − d_j),
#   the distribution of a linear form of uniform spacings (a divided difference of the
#   truncated power (x)₊⁴). It is checked by a sum over 10⁶ Halton points, mapped to the
#   simplex as the spacings of their sorted coordinates; the two must agree to 0.1 point.
function share_row1(d)
    n = length(d)
    minimum(abs(d[i] - d[j]) for i in 1:n-1 for j in i+1:n) > 1e-6 || error("the closed form needs distinct d_k")
    return sum(d[k]^(n - 1) / prod(d[k] - d[j] for j in 1:n if j != k) for k in 1:n if d[k] > 0; init = 0.0)
end
halton(i, b) = (x = 0.0; f = 1 / b; while i > 0; x += f * (i % b); i ÷= b; f /= b; end; x)
function share_row1_halton(d, n)
    pos = 0
    u = zeros(4)
    for i in 1:n
        u[1] = halton(i, 2); u[2] = halton(i, 3); u[3] = halton(i, 5); u[4] = halton(i, 7)
        sort!(u)
        v = u[1] * d[1] + (u[2] - u[1]) * d[2] + (u[3] - u[2]) * d[3] + (u[4] - u[3]) * d[4] + (1 - u[4]) * d[5]
        pos += v > 0
    end
    return pos / n
end
for (name, _, _, _) in MODELS
    c = R[name]
    d = [mean(c[8][s].t[k] - c[1][s].t[k] for s in S8) for k in 1:5]
    d[4] == 0 || error("rows 8 and 1 do not have the same number of waves")
    thr = -(ALPHA[1] * d[1] + ALPHA[2] * d[2] + ALPHA[5] * d[5]) / d[3]
    edge(k) = d[k] > 0 ? @sprintf("%.3f", d[k] / (d[k] - d[3])) : "none"
    exact, check = share_row1(d), share_row1_halton(d, 10^6)
    abs(exact - check) < 1e-3 || error("$name: the closed form and the Halton sum disagree, $exact against $check")
    say(@sprintf("   %-26s d = (%+.4f, %+.4f, %+.4f, %+.4f, %+.4f); at the paper's weights %+.4f", name, d..., sum(ALPHA .* d)))
    say(@sprintf("       row 8 ahead of row 1 while α_3 > %.3f, the other four weights held", thr))
    say("       largest α_3 at which row 1 wins, on the edge to: time lost ", edge(1), ", span ", edge(2), ", proximity ", edge(5))
    say(@sprintf("       row 8 wins on %.1f %% of the simplex of weights (closed form; %.1f %% on 10⁶ Halton points)", 100 * (1 - exact), 100 * (1 - check)))
end
