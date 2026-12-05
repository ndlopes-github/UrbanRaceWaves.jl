#!/usr/bin/env julia
#
# The plans reported, by the protocol of 4 December 2026, from the evaluation journals
# alone. No race is simulated.
#
#     julia --project=. scripts/paper/selection_numbers.jl
#
# The candidates of a scenario are
#   (a) the plan returned by each of its chains, the chain started from the best rule
#       included; without mixing on the São Silvestre course also the plans of the chains
#       run with K held, which are plans of the same scenario;
#   (b) the best, on seeds 1:8, of the 24 simple rules: K equal waves at one common gap,
#       K = 2,…,7, gaps of 15, 120, 300 and 400 s.
# A chain chooses its plan on the seeds of its search (1:6 at most) and the rule is chosen
# on seeds 1:8, so the candidates are compared on the fresh seeds 9:48, which no choice
# saw: the plan reported is the candidate with the lowest mean J on them. That choice in
# turn favours the plan reported on seeds 9:48, so its margins are measured on the seeds
# 49:80, on which nothing was chosen.
#
# For each scenario: the candidates on each set of seeds; the plan reported, with the
# candidates not resolved worse than it; its margin over each comparator on seeds 9:48 and
# on seeds 49:80, with the terms of J; and the same for the best rule and for the plan
# that the earlier protocol reported: the best, on seeds 1:8, of the chains with K free
# that started from the original's configurations (not from a rule).
# A difference is "resolved" (*) when it exceeds twice its paired standard error.
#
# Scores of one plan and seed found in two journals must agree to 1e-12, or the script
# stops: that is the check that the journals merged here share a normalization (the K = 1
# reference on seed 1 of the same law, course, field, mixing and options).
#
# It also prints where B_max falls for the plan and its comparators, and the plan under
# the time-ordered window recorder (tord=1) against the default one, on seeds 17:48.
#
# Output: records/selection_numbers.txt, also printed; records/selection_plans.tsv, one
# line per scenario whose selection is final (id, the plan reported as a wc: argument at
# the journal's own precision, its comparators as score_configs.jl arguments), which the
# scripts that need the reported plans read; and five complete tabulars for the paper and
# its supplementary material, records/selection_table_{margins,candidates,recorder,plans,terms}.tex
# (plans: each plan reported as K, q and g; terms: its margin over its first comparator on
# the confirmation seeds, by weighted term of J, with the time lost and B_max of both).
# For the scripts downstream it also writes records/selection_summary.tsv, one line per
# scenario and comparator (id, 1 if the selection is final, the plan, its source, the
# comparator, the mean J of the plan and of the comparator on seeds 49:80 and on seeds 9:48,
# NaN where not scored), and records/selection_terms.tsv (id, "plan" or the comparator,
# seed, the five normalized terms) on the fresh seeds 9:80.
# PROVISIONAL=<file> also writes, to that file, the line of every scenario with a plan
# lowest so far, final or not: for testing the scripts downstream, never for the paper.

include(joinpath(@__DIR__, "journals.jl"))

const REC = joinpath(@__DIR__, "..", "..", "records")
const OUT = joinpath(REC, "selection_numbers.txt")
const PLANS = joinpath(REC, "selection_plans.tsv")
const U = "ramp0.5_fade0.01_line_median_lambda0_reach5.5_taper2.5"
const O = "zone500_o1114_hmean"
const S8, F8, F32, F40, C32 = 1:8, 9:16, 17:48, 9:48, 49:80
P(name) = joinpath(REC, name)

rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

# A scenario: its id (the name of its scoring journals), the tag of its chains' journals,
# the tag of the chains with K held that belong to it (`held`), and its comparators: the
# original's rows as printed (`rows`, in the journals `rowsbase`), or, with mixing, the
# original's equal thirds at 300 s in the scenario's mixing (journal `insc`). `cmp` gives
# the comparators as score_configs.jl takes them.
const E = "enriched_silvestre"
const SCEN = [
    (id = "d3_m0", title = "São Silvestre, m = 0", tag = "$(E)_p00_$(U)_paced0.031_eqpop_$O",
     held = "$(E)_m0_$(U)_paced0.031_eqpop_$O", rows = (1, 8), rowsbase = "r1_rows", insc = "", cmp = "row:1 row:8"),
    (id = "d3_p01", title = "São Silvestre, p = 0.10", tag = "$(E)_p01_$(U)_paced0.031_eqpop_$O",
     held = "", rows = (), rowsbase = "", insc = "r2_inscenario_p01", cmp = "split:2"),
    (id = "d3_p02", title = "São Silvestre, p = 0.20", tag = "$(E)_p02_$(U)_paced0.031_eqpop_$O",
     held = "", rows = (), rowsbase = "", insc = "r2_inscenario_p02", cmp = "split:2"),
    (id = "d3_p03", title = "São Silvestre, p = 0.30", tag = "$(E)_p03_$(U)_paced0.031_eqpop_$O",
     held = "", rows = (), rowsbase = "", insc = "r2_inscenario_p03", cmp = "split:2"),
    (id = "cen3", title = "calibrated field, São Silvestre, m = 0", tag = "$(E)_p00_$(U)_paced0.031_centred33_$O",
     held = "", rows = (1, 8), rowsbase = "r2_rows_centred", insc = "", cmp = "row:1 row:8"),
    (id = "cen2", title = "calibrated field, pinch course, m = 0", tag = "enriched_variable_p00_$(U)_paced0.031_centred33_$O",
     held = "", rows = (1,), rowsbase = "r2_rows_variable_centred", insc = "", cmp = "row:1"),
    (id = "control", title = "the original law (the control), São Silvestre, m = 0, the first paper's field",
     tag = "baseline_silvestre_p00_median_$O", held = "", rows = (1, 8), rowsbase = "r2_rows_published", insc = "",
     cmp = "row:1 row:8"),
    (id = "loop", title = "the two-lap course, m = 0",
     tag = "enriched_loop_p00_$(U)_paced0.031_eqpop_zone500_kloop0.7_o1114_hmean", held = "", rows = (1,),
     rowsbase = "r2_rows_loop", insc = "", cmp = "row:1"),
]

equalwaves(k::Key) = maximum(abs, diff(vcat(0.0, k[2], 1.0)) .- 1 / k[1]) < 1e-12
quiet(path) = try journal(path) catch; nothing end       # a job still running may hold a half-written line

"""
Every record of the scenario's own normalization, `plan => seed => Rec`, and its chains as
`(label, plan returned or nothing while the chain runs, whether K was free)`.
"""
function gather(sc)
    score = Dict{Key,Dict{Int,Rec}}()
    chains = Tuple{String,Union{Nothing,Key},Bool}[]
    function absorb!(file)
        j = quiet(P(file))
        j === nothing && return nothing
        for (k, d) in j.d, (s, r) in d
            dd = get!(score, k, Dict{Int,Rec}())
            haskey(dd, s) && abs(dd[s].J - r.J) > 1e-12 &&
                error("$(sc.id): $file disagrees with another journal on $(RAW[k]), seed $s: $(dd[s].J) against $(r.J)")
            dd[s] = r
        end
        return j
    end
    id = sc.id
    for f in sort(readdir(REC))
        endswith(f, ".tsv") || continue
        free = startswith(f, "journal_$(sc.tag)_chain_")
        held = sc.held != "" && startswith(f, "journal_$(sc.held)_fixK")
        if free || held
            label = replace(f, r"^journal_.*?_(fixK\d+_)?chain_" => s"\1", r"\.tsv$" => "")
            j = absorb!(f)
            ended = j !== nothing && j.fin !== nothing && has(j.d[j.fin], 1:16)
            push!(chains, ((held ? "K held, " : "chain ") * label, ended ? j.fin : nothing, free))
        elseif occursin(Regex("^journal_score_(m32|m32check|rules32)_$id\\.tsv\$"), f) ||
               occursin(Regex("^journal_score_(cand32|conf)_$id(_[a-z])?\\.tsv\$"), f) ||
               occursin(Regex("^journal_score_rules_$(id)_K\\d\\.tsv\$"), f) ||
               (sc.insc != "" && (f == "journal_score_$(sc.insc).tsv" || f == "journal_score_$(sc.insc)_s9.tsv"))
            absorb!(f)
        end
    end
    return score, chains
end

"The best of the 24 rules on seeds 1:8, or nothing while the grid is incomplete."
function best_rule(sc, score)
    grid = Dict{Tuple{Int,Float64},Key}()
    for K in 2:7
        j = quiet(P("journal_score_rules_$(sc.id)_K$K.tsv"))
        j === nothing && continue
        for k in j.order
            (k[1] == K && equalwaves(k) && allequal(k[3])) || error("rules_$(sc.id)_K$K: not a rule: $(RAW[k])")
            has(j.d[k], S8) && (grid[(K, k[3][1])] = k)
        end
    end
    length(grid) == 24 || return nothing
    ks = sort!(collect(keys(grid)))
    return grid[ks[argmin([mean(Js(score[grid[k]], S8)) for k in ks])]]
end

"The comparators on every seed scored: (name, seed => record)."
function comparators(sc, score)
    out = Tuple{String,Dict{Int,Rec}}[]
    if sc.insc != ""
        j = quiet(P("journal_score_$(sc.insc).tsv"))
        j === nothing && return out
        ks = [k for k in j.order if k[1] == 3 && all(==(300.0), k[3])]
        length(ks) == 1 || error("$(sc.insc): expected one configuration of three waves at 300 s")
        push!(out, ("thirds at 300 s", score[ks[1]]))
    else
        for r in sc.rows
            c = Dict{Int,Rec}()
            for f in ("journal_score_$(sc.rowsbase)_row_$r.tsv", "journal_score_$(sc.rowsbase)_s9_row_$r.tsv",
                      "journal_score_m32_$(sc.id)_row_$r.tsv", "journal_score_conf_$(sc.id)_row_$r.tsv")
                j = quiet(P(f))
                j === nothing && continue
                length(j.order) == 1 || error("$f: expected one configuration")
                for (s, rec) in j.d[j.order[1]]
                    haskey(c, s) && abs(c[s].J - rec.J) > 1e-12 && error("$f disagrees with another journal on seed $s")
                    c[s] = rec
                end
            end
            isempty(c) || push!(out, ("row $r", c))
        end
    end
    return out
end

Jm(c, ss) = has(c, ss) ? mean(Js(c, ss)) : NaN
f4(x) = isnan(x) ? "   -  " : @sprintf("%.4f", x)
pct(a, b, ss) = has(a, ss) && has(b, ss) ? @sprintf("%+.1f %%", 100 * (Jm(a, ss) - Jm(b, ss)) / Jm(b, ss)) : ""
describe(k::Key) = @sprintf("K = %d, shares %s, gaps %s", k[1], shares(k), gaps(k))

const PLANLINES = String[]
const PROVLINES = String[]
const NOTFINAL = String[]
const TMARGINS = String[]
const SUMMARY = String[]
const TERMS = String[]
const TCANDS = String[]      # the candidates table, first part: the São Silvestre course with the field of the original paper
const TCANDS2 = String[]     # second part: the other scenarios (one table would not fit a page of the supplement)
const TRECORDER = String[]
const TPLANS = String[]
const TTERMS = String[]
const TEXTITLE = Dict("d3_m0" => "S\\~ao Silvestre, \$m=0\$", "d3_p01" => "S\\~ao Silvestre, \$p=0.10\$",
                      "d3_p02" => "S\\~ao Silvestre, \$p=0.20\$", "d3_p03" => "S\\~ao Silvestre, \$p=0.30\$",
                      "cen3" => "Calibrated, S\\~ao Silvestre", "cen2" => "Calibrated, pinch",
                      "control" => "Original law", "loop" => "Two-lap course")
# a paired difference as mean ± standard error, starred above twice the error
texd(d) = (a = ms(d); @sprintf("\$%+.4f\\pm%.4f%s\$", a..., abs(a[1]) > 2a[2] ? "\\,{}^\\ast" : ""))
texrow(cells...) = join(cells, " & ") * " \\\\"
texname(n) = replace(n, "row " => "row~", "300 s" => "\$300\$~s")
texvec(x, fmt) = "\$(" * join((Printf.format(Printf.Format(fmt), v) for v in x), ",\\,") * ")\$"
"A candidate's source as the tables print it."
function texlabel(src)
    one(x) = begin
        r = match(r"^best rule \((\d+) equal waves at (\d+) s\)$", x)
        r === nothing || return "best rule (\$" * r[1] * "\$ equal waves at \$" * r[2] * "\$~s)"
        m = match(r"^(chain |K held, fixK(\d+)_)([A-Za-z0-9]+)_s(\d+)$", x)
        m === nothing && return replace(x, "_" => "\\_")
        start = m[3] == "row1" ? "closed start" : m[3] == "row2" ? "\$300\$~s start" :
                startswith(m[3], "equal") ? "from \$" * m[3][6:end] * "\$ equal waves, closed" :
                m[2] === nothing ? "from the best rule" : "\$300\$~s start"
        seed = m[4] == "20260928" ? "" : m[4] == "20261016" ? ", second seed" : m[4] == "20261017" ? ", third seed" : ", seed " * m[4]
        return (m[2] === nothing ? "chain, " : "\$K=" * m[2] * "\$ held, ") * start * seed
    end
    return join((one(String(x)) for x in split(src, "; ")), "; ")
end
"A row of the margins table: a − b on the confirmation seeds 49:80 and on the selection seeds 9:48."
function texmargin(title, a, b)
    cells = String[title]
    if has(a, C32) && has(b, C32)
        d = Js(a, C32) .- Js(b, C32)
        push!(cells, @sprintf("\$%.4f\$ / \$%.4f\$", mean(Js(a, C32)), mean(Js(b, C32))),
              texd(d) * @sprintf(" (\$%+.1f\\%%\$)", 100mean(d) / mean(Js(b, C32))),
              @sprintf("\$%d\$ of \$%d\$", count(<(0), d), length(d)))
    else
        push!(cells, "--", "--", "--")
    end
    push!(cells, has(a, F40) && has(b, F40) ? texd(Js(a, F40) .- Js(b, F40)) : "--")
    return texrow(cells...)
end

"The scenario's records under the time-ordered recorder: plan => seed => Rec, and its comparators."
function recorded(sc)
    t = Dict{Key,Dict{Int,Rec}}()
    for f in ("journal_score_tord_m32_$(sc.id).tsv", "journal_score_tordsel_$(sc.id).tsv")
        j = quiet(P(f))
        j === nothing && continue
        for (k, d) in j.d
            merge!(get!(t, k, Dict{Int,Rec}()), d)
        end
    end
    cmps = Tuple{String,Dict{Int,Rec}}[]
    if sc.insc != ""
        ks = [k for k in keys(t) if k[1] == 3 && all(==(300.0), k[3])]
        length(ks) == 1 && push!(cmps, ("thirds at 300 s", t[ks[1]]))
    else
        for r in sc.rows
            j = quiet(P("journal_score_tord_m32_$(sc.id)_row_$r.tsv"))
            j === nothing || length(j.order) != 1 || push!(cmps, ("row $r", j.d[j.order[1]]))
        end
    end
    return t, cmps
end

say("THE PLANS REPORTED: the candidates of each scenario on the fresh seeds 9:48, and the confirmation on seeds 49:80")
for sc in SCEN
    say("\n", sc.title, "   [", sc.id, "]")
    score, chains = gather(sc)
    cands = Tuple{Key,String}[]
    for (label, k, _) in chains
        k === nothing && continue
        i = findfirst(c -> c[1] == k, cands)
        i === nothing ? push!(cands, (k, label)) : (cands[i] = (k, cands[i][2] * "; " * label))
    end
    running = [label for (label, k, _) in chains if k === nothing]
    freeplans = unique([k for (_, k, free) in chains if free && k !== nothing])
    # the earlier protocol's plan: of the free chains that did not start from a rule
    oldplans = unique([k for (label, k, free) in chains if free && k !== nothing && !startswith(label, "chain wc")])
    if isempty(freeplans) || isempty(oldplans)
        say("  (no chain of this scenario has ended)"); push!(NOTFINAL, sc.id); continue
    end
    old = oldplans[argmin([Jm(score[k], S8) for k in oldplans])]
    rule = best_rule(sc, score)
    if rule !== nothing
        i = findfirst(c -> c[1] == rule, cands)
        label = @sprintf("best rule (%d equal waves at %.0f s)", rule[1], rule[3][1])
        i === nothing ? push!(cands, (rule, label)) : (cands[i] = (rule, cands[i][2] * "; " * label))
    end
    complete = [c[1] for c in cands if has(score[c[1]], F40)]
    final = rule !== nothing && isempty(running) && length(complete) == length(cands)
    sel = isempty(complete) ? nothing : complete[argmin([Jm(score[k], F40) for k in complete])]

    say("  candidates: ", length(cands), rule === nothing ? "; the rule grid is not complete" : "",
        isempty(running) ? "" : "; chains not ended: " * join(running, ", "))
    say("     J on seeds 1:8    9:16    17:48     9:48    49:80   K  largest gap   candidate")
    order = sort(cands; by = c -> (x = Jm(score[c[1]], F40); isnan(x) ? 10 + Jm(score[c[1]], 1:16) : x))
    for (k, src) in order
        c = score[k]
        say(@sprintf("              %s  %s  %s  %s  %s   %d    %5.0f s    %s%s%s%s", f4(Jm(c, S8)), f4(Jm(c, F8)), f4(Jm(c, F32)),
                     f4(Jm(c, F40)), f4(Jm(c, C32)), k[1], isempty(k[3]) ? 0.0 : maximum(k[3]), src,
                     k == old ? "   [the earlier protocol's plan]" : "", k == sel ? (final ? "   [REPORTED]" : "   [lowest so far]") : "",
                     (sel !== nothing && k != sel && has(c, F40)) ? "   − the lowest, 9:48: " * paired(c, score[sel], F40) : ""))
    end
    if sel === nothing
        say("  (no candidate is on seeds 9:48 yet)"); push!(NOTFINAL, sc.id); continue
    end
    final || (say("  NOT FINAL: ", length(cands) - length(complete), " candidates lack seeds 9:48",
                  isempty(running) ? "" : ", $(length(running)) chains have not ended", rule === nothing ? ", no best rule yet" : "");
              push!(NOTFINAL, sc.id))
    S = score[sel]
    say("  the plan ", final ? "reported" : "lowest so far", ": ", describe(sel), "   (", only(c[2] for c in cands if c[1] == sel), ")")
    say(@sprintf("    on seeds 9:48: J %s, B_max %.2f, T_lost %.1f s, T_span %.0f s", pm(Js(S, F40)), mean(S[s].Bmax for s in F40),
                 mean(S[s].Tlost for s in F40), mean(S[s].Tspan for s in F40)))
    near = [c for c in order if c[1] != sel && has(score[c[1]], F40) && resolved(score[c[1]], S, F40) <= 0]
    say("    candidates not resolved worse than it on seeds 9:48: ",
        isempty(near) ? "none" : join((@sprintf("%s (%s)", c[2], paired(score[c[1]], S, F40)) for c in near), "; "))
    cmps = comparators(sc, score)
    for (who, k) in (("the plan", sel), ("the best rule", rule), ("the earlier protocol's plan", old))
        (k === nothing || (who != "the plan" && k == sel)) && continue
        c = score[k]
        say("    ", who, who == "the plan" ? "" : ": " * describe(k))
        for (name, cc) in cmps, (ss, what) in ((F40, "seeds  9:48"), (C32, "seeds 49:80"))
            has(c, ss) && has(cc, ss) || (say(@sprintf("      − %-16s %s: (missing)", name * ",", what)); continue)
            say(@sprintf("      − %-16s %s: %s  %s   J %.4f against %.4f   terms %s", name * ",", what, paired(c, cc, ss), pct(c, cc, ss),
                         Jm(c, ss), Jm(cc, ss), termdiff(c, cc, ss)))
            who == "the plan" && say(@sprintf("          B_max %.2f against %.2f, T_lost %.1f against %.1f s, T_span %.0f against %.0f s",
                                              mean(c[s].Bmax for s in ss), mean(cc[s].Bmax for s in ss), mean(c[s].Tlost for s in ss),
                                              mean(cc[s].Tlost for s in ss), mean(c[s].Tspan for s in ss), mean(cc[s].Tspan for s in ss)))
        end
        who == "the plan" && continue
        for (ss, what) in ((F40, "seeds  9:48"), (C32, "seeds 49:80"))
            has(c, ss) && has(S, ss) && say(@sprintf("      the plan − it,      %s: %s   terms %s", what, paired(S, c, ss), termdiff(S, c, ss)))
        end
        # what the best rule alone gives of the plan's margin over the scenario's first comparator
        if who == "the best rule" && !isempty(cmps) && has(c, C32) && has(S, C32) && has(cmps[1][2], C32)
            cc = cmps[1][2]
            say(@sprintf("      of the plan's margin over %s on seeds 49:80 the rule gives %.1f %%", cmps[1][1],
                         100 * (Jm(c, C32) - Jm(cc, C32)) / (Jm(S, C32) - Jm(cc, C32))))
        end
    end
    # where B_max falls, over the fresh seeds scored
    where(c) = (ss = [s for s in vcat(F40, C32) if haskey(c, s)]; isempty(ss) ? "-" :
                @sprintf("%.0f to %.0f m (%d seeds)", extrema(c[s].xB for s in ss)..., length(ss)))
    say("    where B_max falls: the plan ", where(S), join(("; " * name * " " * where(cc) for (name, cc) in cmps), ""))

    # the time-ordered recorder against the default one, seeds 17:48, each with its own K = 1 reference
    t, tcmps = recorded(sc)
    if haskey(t, sel) && has(t[sel], F32) && has(S, F32)
        p0, p1 = S, t[sel]
        line(name, a, b) = say(@sprintf("      %-16s J %.4f / %.4f (%+.4f ± %.4f)   B_max %.3f / %.3f (%+.1f %%, largest %+.1f %%, smallest %+.2f %%)   safety %.4f / %.4f   proximity %.4f / %.4f",
                                        name, mean(Js(a, F32)), mean(Js(b, F32)), ms(Js(b, F32) .- Js(a, F32))...,
                                        mean(a[s].Bmax for s in F32), mean(b[s].Bmax for s in F32),
                                        100 * (mean(b[s].Bmax for s in F32) / mean(a[s].Bmax for s in F32) - 1),
                                        100 * maximum(b[s].Bmax / a[s].Bmax - 1 for s in F32), 100 * minimum(b[s].Bmax / a[s].Bmax - 1 for s in F32),
                                        ALPHA[3] * mean(a[s].t[3] for s in F32), ALPHA[3] * mean(b[s].t[3] for s in F32),
                                        ALPHA[5] * mean(a[s].t[5] for s in F32), ALPHA[5] * mean(b[s].t[5] for s in F32)))
        say("    the time-ordered recorder, seeds 17:48 (default / time-ordered):")
        line("the plan", p0, p1)
        for (name, c1) in tcmps
            i = findfirst(x -> x[1] == name, cmps)
            (i === nothing || !has(cmps[i][2], F32) || !has(c1, F32)) && (say("      $name: (not on seeds 17:48 under both recorders)"); continue)
            c0 = cmps[i][2]
            line(name, c0, c1)
            d0, d1 = Js(p0, F32) .- Js(c0, F32), Js(p1, F32) .- Js(c1, F32)
            say(@sprintf("        margin against %s: %+.4f ± %.4f / %+.4f ± %.4f; change %+.4f ± %.4f%s, %.1f %% of the margin",
                         name, ms(d0)..., ms(d1)..., ms(d1 .- d0)..., abs(mean(d1 .- d0)) > 2std(d1 .- d0) / sqrt(32) ? " *" : "",
                         100abs(mean(d1 .- d0)) / abs(mean(d0))))
            push!(TRECORDER, texrow(TEXTITLE[sc.id], texname(name),
                                    @sprintf("\$%.4f\$ / \$%.4f\$", mean(Js(p0, F32)), mean(Js(p1, F32))),
                                    @sprintf("\$%.3f\$ / \$%.3f\$", mean(p0[s].Bmax for s in F32), mean(p1[s].Bmax for s in F32)),
                                    texd(d0), texd(d1), texd(d1 .- d0)))
        end
    else
        say("    the time-ordered recorder: the plan is not on seeds 17:48 under it")
    end

    # the flat files
    for (name, cc) in cmps
        both(ss) = has(S, ss) && has(cc, ss) ? @sprintf("%.6f\t%.6f", Jm(S, ss), Jm(cc, ss)) : "NaN\tNaN"
        push!(SUMMARY, join((sc.id, final ? 1 : 0, RAW[sel], only(c[2] for c in cands if c[1] == sel), name, both(C32), both(F40)), '\t'))
    end
    for (who, c) in vcat([("plan", S)], cmps), q in 9:80
        haskey(c, q) && push!(TERMS, join((sc.id, who, q, (repr(x) for x in c[q].t)...), '\t'))
    end

    # the rows of the tables
    for (i, (name, cc)) in enumerate(cmps)
        push!(TMARGINS, texmargin(i == 1 ? TEXTITLE[sc.id] * (length(cmps) > 1 ? ", " * texname(name) : "") : "\\quad against " * texname(name), S, cc))
    end
    rule !== nothing && rule != sel && push!(TMARGINS, texmargin("\\quad against the best rule", S, score[rule]))
    old != sel && push!(TMARGINS, texmargin("\\quad against the best chain's plan", S, score[old]))
    tcands = startswith(sc.id, "d3_") ? TCANDS : TCANDS2
    push!(tcands, "\\midrule", "\\multicolumn{7}{@{}l}{" * TEXTITLE[sc.id] * "} \\\\")
    for (k, src) in order
        c = score[k]
        cell(ss) = has(c, ss) ? @sprintf("\$%.4f\$", Jm(c, ss)) : "--"
        mark = k == sel ? (final ? "\\,\\textsuperscript{r}" : "\\,\\textsuperscript{?}") : ""
        push!(tcands, texrow("\\quad " * texlabel(src) * mark, @sprintf("\$%d\$", k[1]),
                             isempty(k[3]) ? "--" : @sprintf("\$%.0f\$", maximum(k[3])), cell(S8), cell(F8), cell(F40), cell(C32)))
    end
    # the plan as the supplement prints it, and its margin over its first comparator by term, on the confirmation seeds
    if final
        push!(TPLANS, texrow(TEXTITLE[sc.id], @sprintf("\$%d\$", sel[1]), texvec(sel[2], "%.3f"), texvec(sel[3], "%.1f")))
        if !isempty(cmps) && has(S, C32) && has(cmps[1][2], C32)
            cc = cmps[1][2]
            w(k) = ALPHA[k] * (mean(S[s].t[k] for s in C32) - mean(cc[s].t[k] for s in C32))
            push!(TTERMS, texrow(TEXTITLE[sc.id], (@sprintf("\$%+.4f\$", w(k)) for k in 1:5)...,
                                 @sprintf("\$%+.4f\$", Jm(S, C32) - Jm(cc, C32)),
                                 @sprintf("\$%.1f\$ / \$%.1f\$", mean(S[s].Tlost for s in C32), mean(cc[s].Tlost for s in C32)),
                                 @sprintf("\$%.2f\$ / \$%.2f\$", mean(S[s].Bmax for s in C32), mean(cc[s].Bmax for s in C32))))
        end
    end
    final && push!(PLANLINES, join((sc.id, RAW[sel], sc.cmp), '\t'))
    push!(PROVLINES, join((sc.id, RAW[sel], sc.cmp), '\t'))
end

open(io -> foreach(l -> println(io, l), PLANLINES), PLANS, "w")
haskey(ENV, "PROVISIONAL") && open(io -> foreach(l -> println(io, l), PROVLINES), ENV["PROVISIONAL"], "w")
wtab(name, lines) = open(io -> foreach(l -> println(io, l), lines), P(name), "w")
wtab("selection_summary.tsv", SUMMARY)
wtab("selection_terms.tsv", TERMS)
wtab("selection_table_margins.tex", vcat(
    "\\begin{tabular}{@{}lcccc@{}}", "\\toprule",
    " & \\multicolumn{3}{c}{confirmation seeds \$49,\\dots,80\$} & selection seeds \$9,\\dots,48\$ \\\\",
    "\\cmidrule(lr){2-4}\\cmidrule(l){5-5}",
    "Run & \$\\hat J_{32}\$, plan / other & \$\\Delta\$ & lower on & \$\\Delta\$ \\\\",
    "\\midrule", TMARGINS, "\\bottomrule", "\\end{tabular}"))
candtab(rows) = vcat(
    "\\begin{tabular}{@{}lcccccc@{}}", "\\toprule",
    " & & largest & \\multicolumn{4}{c}{mean of \$J\$ on seeds} \\\\", "\\cmidrule(l){4-7}",
    "Candidate & \$K\$ & gap (s) & \$1,\\dots,8\$ & \$9,\\dots,16\$ & \$9,\\dots,48\$ & \$49,\\dots,80\$ \\\\",
    rows, "\\bottomrule", "\\end{tabular}")
wtab("selection_table_candidates.tex", candtab(TCANDS))
wtab("selection_table_candidates2.tex", candtab(TCANDS2))
isempty(TRECORDER) || wtab("selection_table_recorder.tex", vcat(
    "\\begin{tabular}{@{}llccccc@{}}", "\\toprule",
    " & & \\multicolumn{2}{c}{the plan, default / time-ordered} & \\multicolumn{3}{c}{margin over the comparator} \\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(l){5-7}",
    "Scenario & comparator & \$\\hat J_{32}\$ & \$B_{\\max}\$ & default & time-ordered & change \\\\",
    "\\midrule", TRECORDER, "\\bottomrule", "\\end{tabular}"))
wtab("selection_table_plans.tex", vcat(
    "\\begin{tabular}{@{}lcll@{}}", "\\toprule",
    "Run & \$K\$ & \$\\mathbf q\$ & \$\\mathbf g\$ (s) \\\\", "\\midrule", TPLANS, "\\bottomrule", "\\end{tabular}"))
wtab("selection_table_terms.tex", vcat(
    "\\begin{tabular}{@{}lrrrrrrcc@{}}", "\\toprule",
    " & \\multicolumn{6}{c}{reported plan \$-\$ comparator, weighted} & \$T_{\\mathrm{lost}}\$ (s) & \$B_{\\max}\$ \\\\",
    "\\cmidrule(lr){2-7}",
    "Run & lost & span & safety & waves & prox. & \$\\Delta\\hat J_{32}\$ & plan / cmp. & plan / cmp. \\\\",
    "\\midrule", TTERMS, "\\bottomrule", "\\end{tabular}"))
say("\n", length(PLANLINES), " of ", length(SCEN), " selections are final", isempty(NOTFINAL) ? "" : "; not final: " * join(NOTFINAL, ", "),
    ". Written: records/selection_plans.tsv")
