#!/usr/bin/env julia
#
# The six chains of 2 December 2026, from the
# journals alone: no race is simulated.
#
#     julia --project=. scripts/paper/more_chains.jl
#
# Item 9: two more long-gap chains (the original's thirds at 300 s, chain seeds 20261016
# and 20261017) at p = 0.20 and at p = 0.30, each paired by seed with the reported plan of
# its scenario (the chain of seed 20260928) on seeds 1:8 and 9:16.
#
# Item 10: two chains without mixing under K_max = 10 (from row 1 and from six equal waves).
# K_max enters J twice: as the bound on K and as the denominator of the wave term,
# (K − 1)/(K_max − 1). The other four terms do not depend on it (the K = 1 reference has a
# zero wave term under either), so a plan's J under either price is a re-weighting of its
# stored terms:  J_Kmax = J − α₄ (K − 1) [1/(K_stored − 1) − 1/(K_max − 1)].
# The script prints each comparison under both prices, on seeds 1:8, 9:16 and, when
# journal_score_m32_kmax10_<start>.tsv is there, 17:48.
#
# A chain's plan is the configuration its journal holds on seed 16: only the final pass
# scores seeds 9:16, and it scores the chain's best plan alone.
#
# Writes records/more_chains.txt.

using Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const ALPHA = (0.25, 0.15, 0.30, 0.10, 0.20)
const BASE = "ramp0.5_fade0.01_line_median_lambda0_reach5.5_taper2.5_paced0.031_eqpop_zone500_o1114_hmean"

rows(file) = [split(l, '\t') for l in eachline(joinpath(SIMS, file)) if !(startswith(l, '#') || startswith(l, "K\t"))]

# (K, q, g) => seed => the five terms, for one journal
function plans(file)
    d = Dict{NTuple{3,String},Dict{Int,NTuple{5,Float64}}}()
    for c in rows(file)
        get!(d, (String(c[1]), String(c[2]), String(c[3])), Dict{Int,NTuple{5,Float64}}())[parse(Int, c[4])] =
            ntuple(k -> parse(Float64, c[4+k]), 5)
    end
    return d
end

# the chain's plan: the one configuration scored on seed 16
function chainplan(file)
    d = plans(file)
    ks = [k for (k, v) in d if haskey(v, 16)]
    length(ks) == 1 || error("$file: $(length(ks)) configurations on seed 16")
    return only(ks), d[only(ks)]
end

# J of stored terms with the wave term priced by Kmax; kstored is the journal's K_max
function J(t, kstored, kmax)
    w = t[4] * (kstored - 1) / (kmax - 1)
    return ALPHA[1] * t[1] + ALPHA[2] * t[2] + ALPHA[3] * t[3] + ALPHA[4] * w + ALPHA[5] * t[5]
end

function paired(a, ka, b, kb, kmax, seeds)
    x = [J(a[s], ka, kmax) - J(b[s], kb, kmax) for s in seeds]
    return mean(J(a[s], ka, kmax) for s in seeds), mean(J(b[s], kb, kmax) for s in seeds), mean(x),
           std(x) / sqrt(length(x)), count(<(0), x)
end

describe(p) = @sprintf("K = %s, q = (%s), g = (%s) s", p[1], join((@sprintf("%.3f", parse(Float64, x)) for x in split(p[2], ',')), ", "),
                       join((@sprintf("%.0f", parse(Float64, x)) for x in split(p[3], ',')), ", "))

io = open(joinpath(SIMS, "more_chains.txt"), "w")
say(s) = (println(s); println(io, s))

say("In this record \"reported plan\" is the plan of the best chain on seeds 1:8, the plan that the paper reported until")
say("4 December 2026. The plans reported since then are in selection_numbers.txt; the last block below compares the one")
say("reported without mixing with the two ten-wave plans.\n")

say("ITEM 9: MORE LONG-GAP CHAINS WITH MIXING (new chain − reported plan, paired by seed)")
for p in ("p02", "p03")
    rp, rt = chainplan("journal_enriched_silvestre_$(p)_$(BASE)_chain_row2_s20260928.tsv")
    say("\n$p, reported plan (chain seed 20260928): $(describe(rp))")
    new = Dict{Int,Any}()
    for cs in (20261016, 20261017)
        np, nt = chainplan("journal_enriched_silvestre_$(p)_$(BASE)_chain_row2_s$cs.tsv")
        new[cs] = nt
        say("  chain seed $cs: $(describe(np))")
        for seeds in (1:8, 9:16, 1:16)
            ja, jb, m, se, n = paired(nt, 7, rt, 7, 7, seeds)
            say(@sprintf("     seeds %-5s  J %.4f against %.4f: %+.4f ± %.4f%s, new lower on %d of %d", "$(first(seeds)):$(last(seeds))",
                         ja, jb, m, se, abs(m) > 2se ? " *" : "", n, length(seeds)))
        end
    end
    for seeds in (1:8, 9:16, 1:16)
        ja, jb, m, se, n = paired(new[20261016], 7, new[20261017], 7, 7, seeds)
        say(@sprintf("  the two new chains, seeds %-5s: %+.4f ± %.4f%s", "$(first(seeds)):$(last(seeds))", m, se, abs(m) > 2se ? " *" : ""))
    end
end

say("\n\nITEM 10: K_max = 10 WITHOUT MIXING (ten-wave plan − comparator, paired by seed, under each price per wave)")
# the reported plan and row 1, K_max = 7 journals
rp, rt16 = chainplan("journal_enriched_silvestre_p00_$(BASE)_chain_row2_s20260928.tsv")
reported32 = only(v for (k, v) in plans("journal_score_m32_d3_m0.tsv") if k[1] != "3")
row1_32 = only(values(plans("journal_score_m32_d3_m0_row_1.tsv")))
say("reported plan of the paper in the m32 journal: $(describe(only(k for (k, v) in plans("journal_score_m32_d3_m0.tsv") if k[1] != "3")))")
# the reported plan on seeds 1:16: whichever K_max = 7 chain at m = 0 holds it
rep16 = nothing
for st in ("row1", "row2", "equal2", "equal6")
    f = "journal_enriched_silvestre_p00_$(BASE)_chain_$(st)_s20260928.tsv"
    isfile(joinpath(SIMS, f)) || continue
    k, t = chainplan(f)
    if k == only(k for (k, v) in plans("journal_score_m32_d3_m0.tsv") if k[1] != "3")
        global rep16 = t
        say("   it is the chain from $st")
    end
end
for st in ("row1", "equal6")
    np, nt = chainplan("journal_enriched_silvestre_p00_$(BASE)_kmax10_chain_$(st)_s20260928.tsv")
    say("\nK_max = 10 chain from $st: $(describe(np))")
    sets = Any[(1:8, nt, rep16, nothing), (9:16, nt, rep16, nothing)]
    f32 = "journal_score_m32_kmax10_$st.tsv"
    if isfile(joinpath(SIMS, f32))
        t32 = only(values(plans(f32)))
        all(s -> haskey(t32, s), 17:48) && push!(sets, (17:48, t32, reported32, row1_32))
    end
    for kmax in (10, 7)
        say(@sprintf("  wave term (K − 1)/(%d − 1), α₄/(K_max − 1) = %.4f of J per wave:", kmax, ALPHA[4] / (kmax - 1)))
        for (seeds, a, b, r1) in sets
            b === nothing && continue
            ja, jb, m, se, n = paired(a, 10, b, 7, kmax, seeds)
            say(@sprintf("     seeds %-6s ten waves %.4f, reported seven %.4f: %+.4f ± %.4f%s (%+.1f %%), lower on %d of %d",
                         "$(first(seeds)):$(last(seeds))", ja, jb, m, se, abs(m) > 2se ? " *" : "", 100m / jb, n, length(seeds)))
            if r1 !== nothing
                ja, jb, m, se, n = paired(a, 10, r1, 7, kmax, seeds)
                say(@sprintf("     seeds %-6s ten waves %.4f, row 1 %.4f: %+.4f ± %.4f%s (%+.1f %%), lower on %d of %d",
                             "$(first(seeds)):$(last(seeds))", ja, jb, m, se, abs(m) > 2se ? " *" : "", 100m / jb, n, length(seeds)))
            end
        end
    end
    # the unweighted terms, means over the largest seed set at hand
    (seeds, a, b, _) = sets[end]
    b === nothing && continue
    say(@sprintf("  terms on seeds %d:%d (time lost, span, safety, proximity), ten waves: %s; reported: %s", first(seeds), last(seeds),
                 join((@sprintf("%.4f", mean(a[s][k] for s in seeds)) for k in (1, 2, 3, 5)), ", "),
                 join((@sprintf("%.4f", mean(b[s][k] for s in seeds)) for k in (1, 2, 3, 5)), ", ")))
end
# the reported seven-wave plan against row 1 under each price, for the last column of Table S9
say("\nreported seven-wave plan against row 1, seeds 17:48:")
for kmax in (10, 7)
    ja, jb, m, se, n = paired(reported32, 7, row1_32, 7, kmax, 17:48)
    say(@sprintf("  wave term (K − 1)/(%d − 1): reported seven %.4f, row 1 %.4f: %+.4f ± %.4f%s (%+.1f %%), lower on %d of %d",
                 kmax, ja, jb, m, se, abs(m) > 2se ? " *" : "", 100m / jb, n, 32))
end

# The two ten-wave plans, one against the other, as the supplementary material quotes it.
# Both have ten waves, so the wave term cancels: the difference is the same under either price.
let a = only(values(plans("journal_score_m32_kmax10_equal6.tsv"))), b = only(values(plans("journal_score_m32_kmax10_row1.tsv")))
    say("\nthe two ten-wave plans, from six equal waves minus from row 1, seeds 17:48:")
    for kmax in (10, 7)
        ja, jb, m, se, n = paired(a, 10, b, 10, kmax, 17:48)
        say(@sprintf("  wave term (K − 1)/(%d − 1): %.4f against %.4f: %+.4f ± %.4f%s, lower on %d of 32",
                     kmax, ja, jb, m, se, abs(m) > 2se ? " *" : "", n))
    end
end

# Added on 5 December 2026. The plan now reported without mixing (records/selection_plans.tsv:
# the candidate with the lowest mean J on seeds 9:48) against the two ten-wave plans and the
# best chain's plan, on seeds 17:48. Those seeds are among the ones it was chosen on, so the
# comparison favours it; the ten-wave plans were scored on no other fresh seeds.
let sel = nothing
    for l in eachline(joinpath(SIMS, "selection_plans.tsv"))
        c = split(l, '\t')
        c[1] == "d3_m0" && (sel = Tuple(String.(split(c[2][4:end], '/'))))
    end
    sel === nothing && error("selection_plans.tsv has no plan for d3_m0")
    now = Dict{Int,NTuple{5,Float64}}()
    for file in sort(readdir(SIMS))
        occursin(r"^journal_score_(cand32|conf)_d3_m0(_[a-z])?\.tsv$", file) || continue
        d = plans(file)
        haskey(d, sel) && merge!(now, d[sel])
    end
    all(s -> haskey(now, s), 17:48) || error("the plan now reported is not on seeds 17:48")
    say("\nTHE PLAN NOW REPORTED WITHOUT MIXING (selection_plans.tsv): $(describe(sel))")
    for kmax in (7, 10)
        say(@sprintf("  wave term (K − 1)/(%d − 1), seeds 17:48:", kmax))
        ja, jb, m, se, n = paired(now, 7, reported32, 7, kmax, 17:48)
        say(@sprintf("     the plan now reported %.4f, the best chain's plan %.4f: %+.4f ± %.4f%s, lower on %d of 32", ja, jb, m, se, abs(m) > 2se ? " *" : "", n))
        for st in ("row1", "equal6")
            t32 = only(values(plans("journal_score_m32_kmax10_$st.tsv")))
            ja, jb, m, se, n = paired(t32, 10, now, 7, kmax, 17:48)
            say(@sprintf("     ten waves from %-6s %.4f, the plan now reported %.4f: %+.4f ± %.4f%s (%+.1f %%), ten waves lower on %d of 32",
                         st, ja, jb, m, se, abs(m) > 2se ? " *" : "", 100m / jb, n))
        end
    end
end
close(io)
