#!/usr/bin/env julia
#
# The checks that the paper's text reports, from the records alone. No race is simulated.
#
#     julia --project=. scripts/paper/checks_numbers.jl
#
#   1. The integrator step (scripts/paper/step_check.jl): each margin, reported plan minus
#      comparator, at δt = 0.4 s and at 0.2 s, paired by seed on seeds 1:8.
#   2. The window speed and the kernel: the original's eight rows on seeds 1:8 under the
#      paper's law, with the arithmetic mean of the crossing speeds in place of the
#      harmonic one, and with the exponential kernel of the first version of the law.
#   3. Seven equal waves with closed gaps against the plan reported without mixing and
#      against row 1, on seeds 17:48.
#   4. The two-lap course: where B_max falls, the other lap's share of the kernel mass, the
#      start and loop-closure zones, from the logs of scripts/paper/loop_diagnostics.jl; and
#      what a gap costs there, three equal waves at 300 s minus at 1 s, from the records.
#
# A difference is "resolved" (*) when it exceeds twice its paired standard error.
# Output: records/checks_numbers.txt, also printed.

include(joinpath(@__DIR__, "journals.jl"))

const REC = joinpath(@__DIR__, "..", "..", "records")
const OUT = joinpath(REC, "checks_numbers.txt")
const U = "ramp0.5_fade0.01_line_median_lambda0_reach5.5_taper2.5"
const O = "zone500_o1114_hmean"
const S8, F32 = 1:8, 17:48
P(name) = joinpath(REC, name)

rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

# seed => record of the configuration `key` at the production step, from the first of the
# journals `files` that holds it on seeds 1:8
function at_production(key::Key, files)
    for f in files
        j = journal(P(f))
        j === nothing && continue
        haskey(j.d, key) && has(j.d[key], S8) && return j.d[key]
    end
    return nothing
end

function section_step()
    say("1. THE INTEGRATOR STEP: the margin, reported plan − comparator, at δt = 0.4 s and at 0.2 s, seeds 1:8")
    scen = (("p00", "São Silvestre, m = 0", "enriched_silvestre_p00_$(U)_paced0.031_eqpop_$O", ("journal_score_r1_rows_row_1.tsv",)),
            ("p01", "São Silvestre, p = 0.10", "enriched_silvestre_p01_$(U)_paced0.031_eqpop_$O", ("journal_score_r2_inscenario_p01.tsv",)),
            ("p02", "São Silvestre, p = 0.20", "enriched_silvestre_p02_$(U)_paced0.031_eqpop_$O", ("journal_score_r2_inscenario_p02.tsv",)),
            ("p03", "São Silvestre, p = 0.30", "enriched_silvestre_p03_$(U)_paced0.031_eqpop_$O", ("journal_score_r2_inscenario_p03.tsv",)),
            ("cen3", "calibrated field, São Silvestre, m = 0", "enriched_silvestre_p00_$(U)_paced0.031_centred33_$O",
             ("journal_score_r2_rows_centred_row_1.tsv",)),
            ("cen2", "calibrated field, pinch course, m = 0", "enriched_variable_p00_$(U)_paced0.031_centred33_$O",
             ("journal_score_r2_rows_variable_centred_row_1.tsv",)))
    worst = 0.0
    sel = selected_plans(REC)                    # the plans reported, where the selection is final
    selid = Dict("p00" => "d3_m0", "p01" => "d3_p01", "p02" => "d3_p02", "p03" => "d3_p03")
    for (id, title, tag, cmpfiles) in scen
        jp = journal(P("journal_stepcheck_1114_$(id)_plan_dt0.2.tsv"))
        jc = journal(P("journal_stepcheck_1114_$(id)_comparator_dt0.2.tsv"))
        (jp === nothing || jc === nothing) && (say(@sprintf("   %-40s (not scored at 0.2 s)", title)); continue)
        sid = get(selid, id, id)
        kc = only(jc.order)
        kp = if haskey(sel, sid)
            wckey(sel[sid])
        elseif length(jp.order) == 1
            say(@sprintf("   %-40s [the selection is not final: the best chain's plan]", title))
            jp.order[1]
        else
            say(@sprintf("   %-40s (several plans at 0.2 s and no final selection)", title)); continue
        end
        haskey(jp.d, kp) || (say(@sprintf("   %-40s (the plan reported is not scored at 0.2 s)", title)); continue)
        p2, c2 = jp.d[kp], jc.d[kc]
        (has(p2, S8) && has(c2, S8)) || (say(@sprintf("   %-40s (not on seeds 1:8 at 0.2 s yet)", title)); continue)
        # where a candidate's seeds 1:8 at the production step are: the scenario's chains, its
        # rule grid and, without mixing on São Silvestre, the chains run with K held
        chains = [f for f in readdir(REC) if startswith(f, "journal_$(tag)_chain_") ||
                                              occursin(Regex("^journal_score_rules_$(sid)_K\\d\\.tsv\$"), f) ||
                                              (id == "p00" && startswith(f, "journal_enriched_silvestre_m0_$(U)_paced0.031_eqpop_$(O)_fixK"))]
        p4, c4 = at_production(kp, chains), at_production(kc, cmpfiles)
        (p4 === nothing || c4 === nothing) && error("$id: the plan or the comparator is not in the records at 0.4 s")
        m4 = Js(p4, S8) .- Js(c4, S8)
        m2 = Js(p2, S8) .- Js(c2, S8)
        d = m2 .- m4
        worst = max(worst, 100abs(mean(d)) / abs(mean(m4)))
        say(@sprintf("   %-40s %+.4f ± %.4f at 0.4 s; %+.4f ± %.4f at 0.2 s; change %+.5f ± %.5f%s, %.1f %% of the margin; plan J %+.5f, comparator J %+.5f",
                     title, ms(m4)..., ms(m2)..., ms(d)..., abs(mean(d)) > 2std(d) / sqrt(8) ? " *" : "  ",
                     100abs(mean(d)) / abs(mean(m4)), mean(Js(p2, S8)) - mean(Js(p4, S8)), mean(Js(c2, S8)) - mean(Js(c4, S8))))
        say(@sprintf("   %-40s safety ratio at 0.2 s over 0.4 s, plan: %+.2f %% to %+.2f %% over the seeds; B_max: %+.2f %% to %+.2f %%", "",
                     100 * minimum(p2[s].t[3] / p4[s].t[3] - 1 for s in S8), 100 * maximum(p2[s].t[3] / p4[s].t[3] - 1 for s in S8),
                     100 * minimum(p2[s].Bmax / p4[s].Bmax - 1 for s in S8), 100 * maximum(p2[s].Bmax / p4[s].Bmax - 1 for s in S8)))
    end
    say(@sprintf("   largest change of a margin: %.1f %% of itself", worst))
    return nothing
end

function kendall(a, b)
    n = length(a); s = 0
    for i in 1:n-1, j in i+1:n
        s += sign(a[i] - a[j]) * sign(b[i] - b[j])
    end
    return s / (n * (n - 1) / 2)
end

function section_rows()
    say("\n2. THE WINDOW SPEED AND THE KERNEL: the original's eight rows on seeds 1:8")
    row(tb, r) = (j = journal(P("journal_score_$(tb)_row_$r.tsv")); j === nothing ? nothing : j.d[only(j.order)])
    base = [row("r1_rows", r) for r in 1:8]
    any(isnothing, base) && (say("   (the rows under the paper's law are missing)"); return nothing)
    Jb = [mean(Js(c, S8)) for c in base]
    say("   the paper's law:            J ", join((@sprintf("%.4f", x) for x in Jb), " "), "   B_max ",
        join((@sprintf("%.2f", mean(c[s].Bmax for s in S8)) for c in base), " "))
    say("       ranking: ", join(("r$r" for r in sortperm(Jb)), " < "))
    for (name, tb, same_races) in (("arithmetic window speed", "r1_rows_amean", true), ("exponential kernel", "r1_rows_expkernel", false))
        v = [row(tb, r) for r in 1:8]
        any(isnothing, v) && (say("   $name: (not scored)"); continue)
        Jv = [mean(Js(c, S8)) for c in v]
        say(@sprintf("   %-27s J ", name * ":"), join((@sprintf("%.4f", x) for x in Jv), " "), "   B_max ",
            join((@sprintf("%.2f", mean(c[s].Bmax for s in S8)) for c in v), " "))
        say("       ranking: ", join(("r$r" for r in sortperm(Jv)), " < "), @sprintf("   Kendall τ against the paper's law %+.3f", kendall(Jb, Jv)),
            sortperm(Jv) == sortperm(Jb) ? "; the same ranking" : "; the ranking DIFFERS")
        dJ = Jv .- Jb
        rB = [mean(v[r][s].Bmax for s in S8) / mean(base[r][s].Bmax for s in S8) - 1 for r in 1:8]
        say(@sprintf("       J against the paper's law, by row: %+.4f to %+.4f (largest in size %.4f); B_max of a row: %+.1f %% to %+.1f %%; B_max over the rows %.2f to %.2f against %.2f to %.2f",
                     extrema(dJ)..., maximum(abs, dJ), 100 .* extrema(rB)..., extrema(mean(c[s].Bmax for s in S8) for c in v)...,
                     extrema(mean(c[s].Bmax for s in S8) for c in base)...))
        if same_races
            # the races are the same: only the window speed of the criterion differs
            same = all(v[r][s].Tlost == base[r][s].Tlost && v[r][s].Tspan == base[r][s].Tspan for r in 1:8, s in S8)
            say("       time lost and span of every race equal to the paper's law's: ", same ? "yes, bit for bit" : "NO")
        end
    end
    return nothing
end

# seed => record of the configuration `key`, merged over the journals `files`
function merged_key(key::Key, files)
    out = Dict{Int,Rec}()
    for f in files
        j = journal(P(f))
        (j === nothing || !haskey(j.d, key)) && continue
        merge!(out, j.d[key])
    end
    return out
end

function section_equal7()
    say("\n3. SEVEN EQUAL WAVES WITH CLOSED GAPS, São Silvestre, m = 0, seeds 17:48")
    je = journal(P("journal_score_m32_equal7.tsv"))
    jr = journal(P("journal_score_m32_d3_m0_row_1.tsv"))
    sel = selected_plans(REC)
    (je === nothing || jr === nothing) && (say("   (a record is missing)"); return nothing)
    haskey(sel, "d3_m0") || (say("   (the selection of this scenario is not final)"); return nothing)
    ke = only(je.order)
    (ke[1] == 7 && maximum(abs, diff(vcat(0.0, ke[2], 1.0)) .- 1 / 7) < 1e-6 && all(==(15.0), ke[3])) ||   # shares given to six decimals
        error("m32_equal7 is not seven equal waves at 15 s")
    kp = wckey(sel["d3_m0"])                    # the plan reported: the candidate lowest on seeds 9:48
    p = merged_key(kp, [f for f in readdir(REC) if startswith(f, "journal_score_cand32_d3_m0")])
    has(p, F32) || (say("   (the plan reported is not on seeds 17:48)"); return nothing)
    e, r = je.d[ke], jr.d[only(jr.order)]
    say("   the plan reported: K = ", kp[1], ", shares ", shares(kp), ", gaps ", gaps(kp))
    say(@sprintf("   J: seven equal waves %.4f, the reported plan %.4f, row 1 %.4f", mean(Js(e, F32)), mean(Js(p, F32)), mean(Js(r, F32))))
    say("   reported plan − seven equal waves: ", paired(p, e, F32), "   terms ", termdiff(p, e, F32))
    d = Js(e, F32) .- Js(r, F32)
    say("   seven equal waves − row 1:         ", paired(e, r, F32), @sprintf("   (%+.1f %% of row 1's J)", 100mean(d) / mean(Js(r, F32))))
    d = Js(p, F32) .- Js(r, F32)
    say("   reported plan − row 1:             ", paired(p, r, F32), @sprintf("   (%+.1f %% of row 1's J); seven equal waves give %.0f %% of that margin",
                                                                              100mean(d) / mean(Js(r, F32)), 100mean(Js(e, F32) .- Js(r, F32)) / mean(d)))
    return nothing
end


function section_loop()
    say("\n4. THE TWO-LAP COURSE: the diagnostics of scripts/paper/loop_diagnostics.jl, seeds 1:8")
    xs = Float64[]; zs = Float64[]; cs = Float64[]; nid = 0; nrace = 0; nbelow = 0
    # the plan reported: the log of the plan selected where one was written, else the chains' best
    plancfg = isfile(P("loop_diagnostics_selected.txt")) ? "selected" : "plan"
    for (cfg, title) in ((plancfg, "the reported plan"), ("row1", "three equal waves at 1 s"), ("row2", "three equal waves at 300 s"))
        p = P("loop_diagnostics_$cfg.txt")
        isfile(p) || (say("   $title: (no log)"); continue)
        x = Float64[]; z = Float64[]; c = Float64[]; share = NaN; seeds = Int[]
        for l in eachline(p)
            if startswith(l, "RESULT")
                m = match(r"^RESULT seed (\d+) J \S+ Bmax (\S+) at (\S+) m zone (\S+) closure (\S+) ", l)
                m === nothing && error("$p: a RESULT line is not in the expected form")
                push!(seeds, parse(Int, m[1])); push!(x, parse(Float64, m[3])); push!(z, parse(Float64, m[4])); push!(c, parse(Float64, m[5]))
                nrace += 1; nbelow += max(z[end], c[end]) < parse(Float64, m[2])
                occursin("(journal: bit-identical)", l) && (nid += 1)
            elseif startswith(l, "cross-lap share of the kernel mass")
                share = parse(Float64, match(r"mass (\S+);", l)[1])
            end
        end
        sort(seeds) == collect(S8) || error("$p: not seeds 1:8")
        append!(xs, x); append!(zs, z); append!(cs, c)
        say(@sprintf("   %-27s other-lap share of the kernel mass %.1f %%; B_max falls at %.0f to %.0f m; start zone (every window, the first lap's included) at most %.2f; loop-closure zone at most %.2f",
                     title * ":", 100share, extrema(x)..., maximum(z), maximum(c)))
    end
    nrace == 0 && return nothing
    say(@sprintf("   over the %d races: B_max falls at %.0f to %.0f m; start zone at most %.2f; loop-closure zone at most %.2f; both below B_max in %d races; races equal to their records bit for bit: %d of %d",
                 nrace, extrema(xs)..., maximum(zs), maximum(cs), nbelow, nid, nrace))
    # What a gap costs on the loop: three equal waves at 300 s minus at 1 s (rows 2 and 1 of
    # the original's table), seeds 1:8 and, from the _s9 records, 9:16; the same two rows on
    # the São Silvestre course beside it.
    function row(tb, r)
        a, b = journal(P("journal_score_$(tb)_row_$r.tsv")), journal(P("journal_score_$(tb)_s9_row_$r.tsv"))
        a === nothing && return nothing
        b === nothing && return a.d[only(a.order)]
        only(a.order) == only(b.order) || error("$tb, row $r: the two records hold different configurations")
        return merge(a.d[only(a.order)], b.d[only(b.order)])
    end
    l1, l2 = row("r2_rows_loop", 1), row("r2_rows_loop", 2)
    F8 = 9:16
    if !(has(l1, S8) && has(l2, S8) && has(l1, F8) && has(l2, F8))
        say("   three equal waves at 300 s − at 1 s: (the rows are not in the records on seeds 1:16)")
        return nothing
    end
    say("   three equal waves at 300 s − at 1 s: seeds 1:8 ", paired(l2, l1, S8), "   9:16 ", paired(l2, l1, F8))
    say("      weighted terms (time lost, span, safety, waves, proximity): 1:8 ", termdiff(l2, l1, S8), "   9:16 ", termdiff(l2, l1, F8))
    say(@sprintf("      time lost per runner, seeds 1:8: %.1f s at 300 s, %.1f s at 1 s", mean(l2[s].Tlost for s in S8), mean(l1[s].Tlost for s in S8)))
    s1, s2 = row("r1_rows", 1), row("r1_rows", 2)
    (has(s1, S8) && has(s2, S8)) &&
        say("      the same two rows on the São Silvestre course: seeds 1:8 ", paired(s2, s1, S8), "   terms ", termdiff(s2, s1, S8))
    return nothing
end

say("The checks reported in the text, from the records; written ", basename(OUT), "\n")
section_step()
section_rows()
section_equal7()
section_loop()
