#!/usr/bin/env julia
#
# The runs made after the review of 4 December 2026, from the evaluation journals alone.
# No race is simulated.
#
#     julia --project=. scripts/paper/review_numbers.jl
#
#   A. Simple rules. K equal waves at one common gap (K = 2,…,7; 15, 120, 300 and 400 s),
#      scored in each scenario on seeds 1:8. The best of the 24 on those seeds is scored
#      again on seeds 9:48, and compared there with the best chain's plan and its comparator.
#      Both the plan and the rule are chosen on seeds 1:8, so a difference on those seeds
#      favours neither by construction; the seeds 9:48 were seen by no choice.
#   B. The time-ordered crossing recorder (tord=1). The best chains' plans and their
#      comparators on seeds 17:48 under both recorders, each with its own K = 1 reference,
#      and how far each margin moves.
#   C. The chains that returned a plan scored on two seeds while they had visited, on six
#      seeds, a plan with a lower mean: that plan, scored on seeds 6:16 (seed 6 repeats the
#      chain's own evaluation), against the plan returned. A census of every chain of the
#      records comes first, and the script stops if the cases listed are not all of them.
#
# A difference is "resolved" (*) when it exceeds twice its paired standard error.
#
# Output: records/review_numbers.txt, also printed; records/review_rules.tsv, one line
# per scenario (id, its best rule as a score_configs.jl argument), which the launcher of
# the second stage of A reads; and records/review_table_{rules,fresh,recorder,visited}.tex,
# the same numbers as the tabulars of the supplementary material's last four tables.

include(joinpath(@__DIR__, "journals.jl"))

const REC = joinpath(@__DIR__, "..", "..", "records")
const OUT = joinpath(REC, "review_numbers.txt")
const RULES = joinpath(REC, "review_rules.tsv")
const U = "ramp0.5_fade0.01_line_median_lambda0_reach5.5_taper2.5"
const O = "zone500_o1114_hmean"
const SEED = 20260928
const S8, F8, F32, F40 = 1:8, 9:16, 17:48, 9:48
const RULEGAPS = (15.0, 120.0, 300.0, 400.0)
P(name) = joinpath(REC, name)

rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

# The same numbers as LaTeX tables for the supplementary material, collected as the
# sections run and written at the end to records/review_table_*.tex, each a complete
# tabular. A table holds only the scenarios whose records are complete.
const TEXTITLE = Dict("d3_m0" => "S\\~ao Silvestre, \$m=0\$", "d3_p01" => "S\\~ao Silvestre, \$p=0.10\$",
                      "d3_p02" => "S\\~ao Silvestre, \$p=0.20\$", "d3_p03" => "S\\~ao Silvestre, \$p=0.30\$",
                      "cen3" => "Calibrated field, S\\~ao Silvestre, \$m=0\$",
                      "cen2" => "Calibrated field, pinch course, \$m=0\$",
                      "control" => "Original law, S\\~ao Silvestre, \$m=0\$", "loop" => "Two-lap course, \$m=0\$")
const TGRID = Tuple{String,Vector{String}}[]      # a scenario's title and the six rows of its grid
const TFRESH = String[]
const TRECORDER = String[]
const TVISITED = String[]
# a paired difference as mean ± standard error, starred above twice the error
texd(d) = (a = ms(d); @sprintf("\$%+.4f\\pm%.4f%s\$", a..., abs(a[1]) > 2a[2] ? "\\,{}^\\ast" : ""))
texd(a, b, ss) = texd(Js(a, ss) .- Js(b, ss))
texrow(cells...) = join(cells, " & ") * " \\\\"

# A scenario: its id (the m32 journals' name), the chains' journal tag and starts, the tag
# of its rule grid, and its comparator: the original's rows (`rows`, journals `rowsbase`)
# without mixing, the original's equal thirds at 300 s in the scenario's mixing (`insc`)
# with it.
const E = "enriched_silvestre"
const SCEN = [
    (id = "d3_m0", title = "São Silvestre, m = 0", tag = "$(E)_p00_$(U)_paced0.031_eqpop_$O",
     starts = ("row1", "row2", "equal2", "equal6"), rules = "rules_d3_m0", mixed = false,
     rows = (1, 8), rowsbase = "r1_rows", insc = ""),
    (id = "d3_p01", title = "São Silvestre, p = 0.10", tag = "$(E)_p01_$(U)_paced0.031_eqpop_$O",
     starts = ("row1", "row2"), rules = "rules_d3_p01", mixed = true, rows = (), rowsbase = "",
     insc = "r2_inscenario_p01"),
    (id = "d3_p02", title = "São Silvestre, p = 0.20", tag = "$(E)_p02_$(U)_paced0.031_eqpop_$O",
     starts = ("row1", "row2"), rules = "rules_d3_p02", mixed = true, rows = (), rowsbase = "",
     insc = "r2_inscenario_p02"),
    (id = "d3_p03", title = "São Silvestre, p = 0.30", tag = "$(E)_p03_$(U)_paced0.031_eqpop_$O",
     starts = ("row1", "row2"), rules = "rules_d3_p03", mixed = true, rows = (), rowsbase = "",
     insc = "r2_inscenario_p03"),
    (id = "cen3", title = "calibrated field, São Silvestre, m = 0",
     tag = "$(E)_p00_$(U)_paced0.031_centred33_$O", starts = ("row1", "row2"), rules = "rules_cen3",
     mixed = false, rows = (1, 8), rowsbase = "r2_rows_centred", insc = ""),
    (id = "cen2", title = "calibrated field, pinch course, m = 0",
     tag = "enriched_variable_p00_$(U)_paced0.031_centred33_$O", starts = ("row1", "row2"),
     rules = "rules_cen2", mixed = false, rows = (1,), rowsbase = "r2_rows_variable_centred", insc = ""),
    (id = "control", title = "the original law (the control), São Silvestre, m = 0, the first paper's field",
     tag = "baseline_silvestre_p00_median_$O", starts = ("row1", "row2"), rules = "rules_control",
     mixed = false, rows = (1, 8), rowsbase = "r2_rows_published", insc = ""),
    (id = "loop", title = "the two-lap course, m = 0",
     tag = "enriched_loop_p00_$(U)_paced0.031_eqpop_zone500_kloop0.7_o1114_hmean", starts = ("row1", "row2"),
     rules = "rules_loop", mixed = false, rows = (1,), rowsbase = "r2_rows_loop", insc = ""),
]

isthirds300(k::Key) = k[1] == 3 && all(==(300.0), k[3])

# seed => record of one configuration, merged over the journals that hold it
function merged(files, pick)
    c = Dict{Int,Rec}()
    for f in files
        j = journal(P(f))
        j === nothing && continue
        ks = filter(pick, j.order)
        length(ks) == 1 && merge!(c, j.d[ks[1]])
    end
    return c
end

# What each chain of a scenario visited among the plans with four or more waves, and how
# many of those have every gap at 200 s or more. A split inserts its new gap at g_min, so a
# chain reaches many waves with long gaps only by lengthening each new gap afterwards. The
# chains started from a rule (a wc: start) begin inside that region and are named as such.
function visited_long(sc)
    out = String[]
    for f in sort(readdir(REC))
        m = match(Regex("^journal_" * replace(sc.tag, "." => "\\.") * "_chain_(.+)_s(\\d+)\\.tsv\$"), f)
        m === nothing && continue
        j = try journal(P(f)) catch; nothing end       # a chain still running may hold a half-written line
        j === nothing && continue
        ks = [k for k in j.order if k[1] >= 4]
        push!(out, @sprintf("%s, seed %s: %d of %d", m[1], m[2], count(k -> minimum(k[3]) >= 200.0, ks), length(ks)))
    end
    return out
end

# The best chain: the best of the scenario's chains on seeds 1:8 (the earlier protocol's plan), with the seeds its
# chain scored (1:16) and those of the 32-seed pass (17:48).
function reported(sc)
    best = nothing
    for s in sc.starts
        j = journal(P("journal_$(sc.tag)_chain_$(s)_s$SEED.tsv"))
        (j === nothing || j.fin === nothing || !has(j.d[j.fin], S8)) && continue
        x = (key = j.fin, c = copy(j.d[j.fin]), start = s)
        (best === nothing || mean(Js(x.c, S8)) < mean(Js(best.c, S8))) && (best = x)
    end
    best === nothing && return nothing
    j32 = journal(P("journal_score_m32_$(sc.id).tsv"))
    j32 === nothing || !haskey(j32.d, best.key) || merge!(best.c, j32.d[best.key])
    return best
end

# The comparators on every seed scored: (name, seed => record).
function comparators(sc, prefix = "m32")
    out = Tuple{String,Dict{Int,Rec}}[]
    if sc.mixed
        files = prefix == "m32" ? ("journal_score_$(sc.insc).tsv", "journal_score_$(sc.insc)_s9.tsv",
                                   "journal_score_m32_$(sc.id).tsv") : ("journal_score_$(prefix)_$(sc.id).tsv",)
        c = merged(files, isthirds300)
        isempty(c) || push!(out, ("thirds at 300 s", c))
    else
        for r in sc.rows
            files = prefix == "m32" ?
                    ("journal_score_$(sc.rowsbase)_row_$r.tsv", "journal_score_$(sc.rowsbase)_s9_row_$r.tsv",
                     "journal_score_m32_$(sc.id)_row_$r.tsv") : ("journal_score_$(prefix)_$(sc.id)_row_$r.tsv",)
            c = merged(files, k -> true)
            isempty(c) || push!(out, ("row $r", c))
        end
    end
    return out
end

function section_a()
    say("A. SIMPLE RULES: K equal waves at one common gap, against the plans found")
    lines = String[]
    for sc in SCEN
        say("\n  ", sc.title, "   [", sc.id, "]")
        grid = Dict{Tuple{Int,Float64},NamedTuple}()
        for K in 2:7
            j = journal(P("journal_score_$(sc.rules)_K$K.tsv"))
            j === nothing && continue
            for k in j.order
                k[1] == K || error("$(sc.rules)_K$K: a plan with $(k[1]) waves")
                maximum(abs, diff(vcat(0.0, k[2], 1.0)) .- 1 / K) < 1e-12 || error("$(sc.rules)_K$K: waves not equal")
                allequal(k[3]) || error("$(sc.rules)_K$K: gaps not equal")
                has(j.d[k], S8) && (grid[(K, k[3][1])] = (key = k, c = j.d[k]))
            end
        end
        isempty(grid) && (say("    (no rule scored yet)"); continue)
        say("    mean J on seeds 1:8; rows K, columns the common gap")
        say("      K    ", join((@sprintf("%5.0f s", g) for g in RULEGAPS), "   "))
        for K in 2:7
            say(@sprintf("      %d    ", K), join((haskey(grid, (K, g)) ? @sprintf("%.4f ", mean(Js(grid[(K, g)].c, S8))) : "   --  "
                                                  for g in RULEGAPS), "   "))
        end
        length(grid) == 24 || say("    (", length(grid), " of the 24 rules scored so far: what follows is provisional)")
        ks = sort!(collect(keys(grid)))
        bk = ks[argmin([mean(Js(grid[k].c, S8)) for k in ks])]
        best = grid[bk]
        say(@sprintf("    best rule on seeds 1:8: %d equal waves at %.0f s, J %s, B_max %.2f, T_lost %.1f s, T_span %.0f s",
                     bk[1], bk[2], pm(Js(best.c, S8)), mean(best.c[s].Bmax for s in S8),
                     mean(best.c[s].Tlost for s in S8), mean(best.c[s].Tspan for s in S8)))
        near = [k for k in ks if k != bk && resolved(grid[k].c, best.c, S8) <= 0]
        say("    rules not resolved worse than it on seeds 1:8: ",
            isempty(near) ? "none" : join((@sprintf("%d at %.0f s (%s)", k[1], k[2], paired(grid[k].c, best.c, S8)) for k in near), "; "))
        length(grid) == 24 && push!(lines, join((sc.id, RAW[best.key]), '\t'))   # never a provisional rule
        length(grid) == 24 && push!(TGRID, (TEXTITLE[sc.id],
            [texrow("\$$K\$", ((K, g) == bk ? @sprintf("\$\\mathbf{%.4f}\$", mean(Js(grid[(K, g)].c, S8))) :
                                             @sprintf("\$%.4f\$", mean(Js(grid[(K, g)].c, S8))) for g in RULEGAPS)...) for K in 2:7]))
        plan = reported(sc)
        plan === nothing && (say("    (no chain of this scenario has ended)"); continue)
        say(@sprintf("    best chain on seeds 1:8 (the chain from %s): K = %d, shares %s, gaps %s, J on seeds 1:8 %s",
                     plan.start, plan.key[1], shares(plan.key), gaps(plan.key), pm(Js(plan.c, S8))))
        say("      plan − best rule, seeds 1:8 (both chosen on them):  ", paired(plan.c, best.c, S8),
            "   terms ", termdiff(plan.c, best.c, S8))
        cmps = comparators(sc)
        for (name, c) in cmps
            say(@sprintf("      best rule − %-16s seeds 1:8:               %s", name * ",", paired(best.c, c, S8)))
        end
        sc.mixed && say("      of the plans with four or more waves that each chain visited, those with every gap of 200 s or more: ",
                        join(visited_long(sc), "; "))
        # a chain started from the best rule: sa_chains.jl names a closed start equal<K>, and
        # a wc: start by its first sixteen digits
        rstart = bk[2] == 15.0 ? "equal$(bk[1])" : "wc" * first(replace(RAW[best.key][4:end], r"[^0-9]" => ""), 16)
        jr = journal(P("journal_$(sc.tag)_chain_$(rstart)_s$SEED.tsv"))
        if jr !== nothing
            if jr.fin === nothing || !has(jr.d[jr.fin], 1:16)
                say("      the chain started from the best rule has not ended (", length(jr.order), " plans visited)")
            else
                rc = jr.d[jr.fin]
                say(@sprintf("      the chain started from the best rule (%s): K = %d, shares %s, gaps %s, J on seeds 1:8 %s, on 9:16 %s",
                             rstart, jr.fin[1], shares(jr.fin), gaps(jr.fin), pm(Js(rc, S8)), pm(Js(rc, F8))))
                say("        its plan − the best rule, seeds 1:8:      ", paired(rc, best.c, S8), "   terms ", termdiff(rc, best.c, S8))
                say("        its plan − the best chain, seeds 1:8:     ", paired(rc, plan.c, S8))
                has(plan.c, F8) && say("        its plan − the best chain, seeds 9:16:    ", paired(rc, plan.c, F8))
                for (name, cc) in comparators(sc)
                    has(cc, 1:16) && say(@sprintf("        its plan − %s: seeds 1:8 %s, seeds 9:16 %s", name, paired(rc, cc, S8), paired(rc, cc, F8)))
                end
                jr2 = journal(P("journal_score_rules32_$(sc.id).tsv"))
                (jr2 !== nothing && haskey(jr2.d, best.key) && has(jr2.d[best.key], F8)) &&
                    say("        its plan − the best rule, seeds 9:16:     ", paired(rc, jr2.d[best.key], F8))
            end
        end
        # a best rule whose gap sits on g_max: the same waves with every gap beyond the bound
        jg = journal(P("journal_score_gmax_rule_$(sc.id).tsv"))
        if jg !== nothing
            for k in jg.order
                (k[1] == bk[1] && k[2] == best.key[2] && allequal(k[3]) && has(jg.d[k], S8)) || continue
                say(@sprintf("      the best rule with every gap at %.0f s, seeds 1:8: J %s   − at %.0f s: %s   T_span %.0f s   terms %s",
                             k[3][1], pm(Js(jg.d[k], S8)), bk[2], paired(jg.d[k], best.c, S8),
                             mean(jg.d[k][s].Tspan for s in S8), termdiff(jg.d[k], best.c, S8)))
            end
        end
        j2 = journal(P("journal_score_rules32_$(sc.id).tsv"))
        if j2 === nothing || !haskey(j2.d, best.key) || !has(j2.d[best.key], F40)
            say("      second stage (the best rule on seeds 9:48): not scored yet")
            continue
        end
        r2 = j2.d[best.key]
        for (name, ss) in (("9:16", F8), ("17:48", F32), ("9:48", F40))
            has(plan.c, ss) || (say("      plan − best rule, seeds $name: (the plan is not scored there)"); continue)
            d = Js(plan.c, ss) .- Js(r2, ss)
            say(@sprintf("      plan − best rule, seeds %-6s J %.4f / %.4f   %s   (%+.1f %% of the rule's J)   terms %s", name * ":",
                         mean(Js(plan.c, ss)), mean(Js(r2, ss)), paired(plan.c, r2, ss), 100mean(d) / mean(Js(r2, ss)),
                         termdiff(plan.c, r2, ss)))
        end
        for (name, c) in cmps
            has(c, F32) || continue
            d = Js(r2, F32) .- Js(c, F32)
            say(@sprintf("      best rule − %-16s seeds 17:48: %s   (%+.1f %% of its J)", name * ",", paired(r2, c, F32),
                         100mean(d) / mean(Js(c, F32))))
            has(plan.c, F32) || continue
            dp = Js(plan.c, F32) .- Js(c, F32)
            say(@sprintf("      plan − %-21s seeds 17:48: %s   (%+.1f %% of its J); the rule gives %.0f %% of that margin", name * ",",
                         paired(plan.c, c, F32), 100mean(dp) / mean(Js(c, F32)), 100mean(d) / mean(dp)))
        end
        if length(grid) == 24 && has(plan.c, F40) && !isempty(cmps) && has(cmps[1][2], F32)
            c = cmps[1][2]                                  # the scenario's first comparator
            pc(x) = @sprintf("\$%+.1f\\%%\$", 100mean(Js(x, F32) .- Js(c, F32)) / mean(Js(c, F32)))
            push!(TFRESH, texrow(TEXTITLE[sc.id], @sprintf("\$%d\$ at \$%.0f\$~s", bk[1], bk[2]), texd(plan.c, best.c, S8),
                                 texd(plan.c, r2, F8), texd(plan.c, r2, F32), texd(plan.c, r2, F40),
                                 @sprintf("\$%d\$", count(<(0), Js(plan.c, F40) .- Js(r2, F40))), pc(r2), pc(plan.c)))
        end
    end
    open(io -> foreach(l -> println(io, l), lines), RULES, "w")
    return nothing
end

function section_b()
    say("\nB. THE TIME-ORDERED RECORDER (tord=1): the best chain of each scenario on seeds 1:8 and its comparators, on seeds 17:48 (the plans reported: selection_numbers.txt)")
    say("   J, B_max and the weighted safety and proximity terms under the default recorder / the time-ordered one;")
    say("   each recorder has its own K = 1 reference.")
    for sc in SCEN
        j0 = journal(P("journal_score_m32_$(sc.id).tsv"))
        j1 = journal(P("journal_score_tord_m32_$(sc.id).tsv"))
        say("\n  ", sc.title, "   [", sc.id, "]")
        (j0 === nothing || j1 === nothing) && (say("    (not scored under both recorders yet)"); continue)
        key = j0.order[1]
        haskey(j1.d, key) || error("tord_m32_$(sc.id): the plan differs from the one of m32_$(sc.id)")
        p0, p1 = j0.d[key], j1.d[key]
        (has(p0, F32) && has(p1, F32)) || (say("    (the plan is not on seeds 17:48 under both recorders yet)"); continue)
        line(name, a, b) = say(@sprintf("    %-16s J %.4f / %.4f (%+.4f ± %.4f)   B_max %.3f / %.3f (%+.1f %%, largest %+.1f %%)   safety %.4f / %.4f   proximity %.4f / %.4f",
                                        name, mean(Js(a, F32)), mean(Js(b, F32)), ms(Js(b, F32) .- Js(a, F32))...,
                                        mean(a[s].Bmax for s in F32), mean(b[s].Bmax for s in F32),
                                        100 * (mean(b[s].Bmax for s in F32) / mean(a[s].Bmax for s in F32) - 1),
                                        100 * maximum(b[s].Bmax / a[s].Bmax - 1 for s in F32),
                                        ALPHA[3] * mean(a[s].t[3] for s in F32), ALPHA[3] * mean(b[s].t[3] for s in F32),
                                        ALPHA[5] * mean(a[s].t[5] for s in F32), ALPHA[5] * mean(b[s].t[5] for s in F32)))
        line("best chain", p0, p1)
        c0s, c1s = comparators(sc), comparators(sc, "tord_m32")
        for (name, c1) in c1s
            i = findfirst(x -> x[1] == name, c0s)
            (i === nothing || !has(c0s[i][2], F32) || !has(c1, F32)) && (say("    $name: (not on seeds 17:48 under both recorders)"); continue)
            c0 = c0s[i][2]
            line(name, c0, c1)
            d0 = Js(p0, F32) .- Js(c0, F32)
            d1 = Js(p1, F32) .- Js(c1, F32)
            say(@sprintf("      margin against %s: %+.4f ± %.4f (%+.1f %%) / %+.4f ± %.4f (%+.1f %%); change %+.4f ± %.4f%s, %.1f %% of the margin; largest on a seed %+.4f",
                         name, ms(d0)..., 100mean(d0) / mean(Js(c0, F32)), ms(d1)..., 100mean(d1) / mean(Js(c1, F32)),
                         ms(d1 .- d0)..., abs(mean(d1 .- d0)) > 2std(d1 .- d0) / sqrt(32) ? " *" : "",
                         100abs(mean(d1 .- d0)) / abs(mean(d0)), (d1 .- d0)[argmax(abs.(d1 .- d0))]))
            push!(TRECORDER, texrow(TEXTITLE[sc.id], replace(name, "row " => "row~", "300 s" => "\$300\$~s"),
                                    @sprintf("\$%.4f\$ / \$%.4f\$", mean(Js(p0, F32)), mean(Js(p1, F32))),
                                    @sprintf("\$%.3f\$ / \$%.3f\$", mean(p0[s].Bmax for s in F32), mean(p1[s].Bmax for s in F32)),
                                    texd(d0), texd(d1), texd(d1 .- d0)))
        end
    end
    return nothing
end

# the name sa_chains.jl gives the start of K equal waves at 300 s
longname(K) = "wc" * first(replace("$K/" * join((@sprintf("%.6f", w / K) for w in 1:K-1), ",") * "/" *
                                   join(fill("300", K - 1), ","), r"[^0-9]" => ""), 16)
fixtag(K, m) = "$(E)_m$(m)_$(U)_paced0.031_eqpop_$(O)_fixK$K"

# Every chain of the records that returned a plan: how many returned one that the search had
# scored on fewer than six seeds, and in which of those a plan that the search scored on all
# of seeds 1:6 has a lower mean of J on those seeds than the plan returned. A chain scores a
# plan on seeds 1:2 or on seeds 1:6 (records tagged SA); the plan returned is on seeds 1:16
# whatever the search scored, the rest tagged FINAL.
function chain_census()
    n = short = 0
    lower = String[]
    for f in sort(readdir(REC))
        occursin(r"^journal_.+_chain_.+_s\d+\.tsv$", f) || continue
        j = journal(P(f))
        (j === nothing || j.fin === nothing) && continue
        n += 1
        ret = j.d[j.fin]
        count(r -> r.tag == "SA", values(ret)) >= 6 && continue
        short += 1
        has(ret, 1:6) || error("$f: the plan returned is not on seeds 1:6")
        best = minimum((mean(Js(c, 1:6)) for (k, c) in j.d
                        if k != j.fin && all(s -> haskey(c, s) && c[s].tag == "SA", 1:6)); init = Inf)
        best < mean(Js(ret, 1:6)) && push!(lower, f)
    end
    return n, short, lower
end

function section_c()
    say("\nC. THE BEST PLAN VISITED AGAINST THE PLAN RETURNED")
    say("   chains that returned a plan scored on seeds 1 and 2 only, and had visited on seeds 1:6 a plan with a lower mean")
    cases = (("K = 5, m = 0, closed start", fixtag(5, 0), "equal5", "d6_K5_m0_closed", (5, 0), "\$(K,m)=(5,0)\$, closed start"),
             ("K = 5, m = 0, 300 s start", fixtag(5, 0), longname(5), "d6_K5_m0_300", (5, 0), "\$(K,m)=(5,0)\$, \$300\$~s start"),
             ("K = 4, m = 205, 300 s start", fixtag(4, 205), longname(4), "d6_K4_m205_300", (4, 205), "\$(K,m)=(4,205)\$, \$300\$~s start"),
             ("K = 2, m = 625, 300 s start", fixtag(2, 625), longname(2), "d6_K2_m625_300", (2, 625), "\$(K,m)=(2,625)\$, \$300\$~s start"),
             ("K free, p = 0.20, closed start", "$(E)_p02_$(U)_paced0.031_eqpop_$O", "row1", "d6_p02_closed", nothing, "\$K\$ free, \$p=0.20\$, closed start"))
    n, short, lower = chain_census()
    say("   census of the records: ", n, " chains returned a plan (", count(f -> occursin("_fixK", f), filter(f -> occursin(r"^journal_.+_chain_.+_s\d+\.tsv$", f), readdir(REC))),
        " of them with (K, m) held); ", short, " returned a plan that the search had scored on fewer than six seeds;")
    say("     in ", length(lower), " of those a plan that the search scored on seeds 1:6 has a lower mean of J on them than the plan returned")
    Set(lower) == Set("journal_$(tag)_chain_$(start)_s$SEED.tsv" for (_, tag, start, _, _, _) in cases) ||
        error("the cases of section C are not the chains of the census: " * join(lower, ", "))
    say("     (the ", length(cases), " cases below, and no other chain)")
    for (title, tag, start, d6, fixed, textitle) in cases
        say("\n  ", title)
        j = journal(P("journal_$(tag)_chain_$(start)_s$SEED.tsv"))
        j === nothing && error("the chain's journal is missing: $tag, $start")
        s = journal(P("journal_score_$(d6).tsv"))
        s === nothing && (say("    (the visited plan is not scored yet)"); continue)
        vk = only(s.order)
        haskey(j.d, vk) || error("$d6: the plan scored is not one the chain visited")
        ret = j.d[j.fin]
        seen = sort!(collect(keys(j.d[vk])))
        vis = merge(j.d[vk], s.d[vk])
        has(vis, 1:16) || (say("    (the visited plan is not on seeds 1:16 yet)"); continue)
        say("    returned: K = ", j.fin[1], ", shares ", shares(j.fin), ", gaps ", gaps(j.fin), "; scored by the search on seeds ",
            join(sort!([q for (q, r) in ret if r.tag == "SA"]), ","))
        say("    visited:  K = ", vk[1], ", shares ", shares(vk), ", gaps ", gaps(vk), "; scored by the search on seeds ", join(seen, ","),
            "; seed 6 scored again: ", j.d[vk][6].J == s.d[vk][6].J ? "bit-identical" : "DIFFERS")
        say(@sprintf("    J on seeds 1:6: returned %.4f, visited %.4f", mean(Js(ret, 1:6)), mean(Js(vis, 1:6))))
        for (name, ss) in (("1:8", S8), ("9:16", F8), ("1:16", 1:16))
            say(@sprintf("    visited − returned, seeds %-5s J %.4f / %.4f   %s", name * ":", mean(Js(vis, ss)), mean(Js(ret, ss)),
                         paired(vis, ret, ss)))
        end
        push!(TVISITED, texrow(textitle, @sprintf("\$%d\$", j.fin[1]), @sprintf("\$%.4f\$", mean(Js(ret, 1:16))),
                               @sprintf("\$%d\$", vk[1]), @sprintf("\$%.4f\$", mean(Js(vis, 1:16))),
                               texd(vis, ret, S8), texd(vis, ret, F8), texd(vis, ret, 1:16)))
        if fixed !== nothing
            K, m = fixed
            other = start == "equal$K" ? longname(K) : "equal$K"
            jo = journal(P("journal_$(tag)_chain_$(other)_s$SEED.tsv"))
            if jo !== nothing && jo.fin !== nothing
                o = jo.d[jo.fin]
                tab = mean(Js(ret, S8)) ≤ mean(Js(o, S8)) ? ret : o
                say(@sprintf("    the scenario's entry in the table of fixed (K, m) (the better chain on seeds 1:8): J %.4f on 1:8, %.4f on 9:16; visited − it: 1:8 %s, 9:16 %s",
                             mean(Js(tab, S8)), mean(Js(tab, F8)), paired(vis, tab, S8), paired(vis, tab, F8)))
            end
        else
            sc = SCEN[findfirst(x -> x.id == "d3_p02", SCEN)]
            for (name, c) in comparators(sc)
                say(@sprintf("    visited − %s: 1:8 %s, 9:16 %s; returned − it: 1:8 %s, 9:16 %s", name, paired(vis, c, S8),
                             paired(vis, c, F8), paired(ret, c, S8), paired(ret, c, F8)))
            end
            plan = reported(sc)
            plan === nothing || say(@sprintf("    visited − the scenario's best chain: 1:8 %s, 9:16 %s", paired(vis, plan.c, S8), paired(vis, plan.c, F8)))
        end
    end
    return nothing
end

say("The runs after the review of 4 December 2026, from the journals; written ", basename(OUT))
say("N = 10⁴, paced field σ_δ = 0.031, start zone 500 m, α = ", ALPHA, ", K_max = 7, g_max = 400 s.\n")
section_a()
section_b()
section_c()

# The tables of the supplementary material, each a complete tabular.
function write_tables()
    w(name, lines) = open(io -> foreach(l -> println(io, l), lines), P(name), "w")
    grid(part) = vcat("\\begin{tabular}[t]{@{}lcccc@{}}", "\\toprule",
                      "\$K\$ & \$15\$~s & \$120\$~s & \$300\$~s & \$400\$~s \\\\",
                      reduce(vcat, (vcat("\\midrule", "\\multicolumn{5}{@{}l}{$t} \\\\", rows) for (t, rows) in part); init = String[]),
                      "\\bottomrule", "\\end{tabular}")
    half = cld(length(TGRID), 2)
    isempty(TGRID) || w("review_table_rules.tex", length(TGRID) == 1 ? grid(TGRID) :
                        vcat(grid(TGRID[1:half]), "\\qquad", grid(TGRID[half+1:end])))
    isempty(TFRESH) || w("review_table_fresh.tex", vcat(
        "\\begin{tabular}{@{}llccccccc@{}}", "\\toprule",
        " & & \\multicolumn{4}{c}{plan \$-\$ best rule, on seeds} & plan & \\multicolumn{2}{c}{against the comparator} \\\\",
        "\\cmidrule(lr){3-6}\\cmidrule(l){8-9}",
        "Scenario & best rule & \$1,\\dots,8\$ & \$9,\\dots,16\$ & \$17,\\dots,48\$ & \$9,\\dots,48\$ & lower on & rule & plan \\\\",
        "\\midrule", TFRESH, "\\bottomrule", "\\end{tabular}"))
    isempty(TRECORDER) || w("review_table_recorder.tex", vcat(
        "\\begin{tabular}{@{}llccccc@{}}", "\\toprule",
        " & & \\multicolumn{2}{c}{the plan, default / time-ordered} & \\multicolumn{3}{c}{margin over the comparator} \\\\",
        "\\cmidrule(lr){3-4}\\cmidrule(l){5-7}",
        "Scenario & comparator & \$\\hat J_{32}\$ & \$B_{\\max}\$ & default & time-ordered & change \\\\",
        "\\midrule", TRECORDER, "\\bottomrule", "\\end{tabular}"))
    isempty(TVISITED) || w("review_table_visited.tex", vcat(
        "\\begin{tabular}{@{}lccccccc@{}}", "\\toprule",
        " & \\multicolumn{2}{c}{returned} & \\multicolumn{2}{c}{visited} & \\multicolumn{3}{c}{visited \$-\$ returned, on seeds} \\\\",
        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(l){6-8}",
        "Chain & \$K\$ & \$\\hat J_{16}\$ & \$K\$ & \$\\hat J_{16}\$ & \$1,\\dots,8\$ & \$9,\\dots,16\$ & \$1,\\dots,16\$ \\\\",
        "\\midrule", TVISITED, "\\bottomrule", "\\end{tabular}"))
    return nothing
end
write_tables()
