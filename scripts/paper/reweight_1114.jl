#!/usr/bin/env julia
#
# The reported plans of version 11.14 rescored under perturbed weights (item 8 of the list of
# 1 December 2026, item 8), from the journals alone: no race is simulated. A journal holds
# the five normalized terms of every evaluation, and J = Σ α_k term_k, so the margin of a
# plan over its comparator under any α is a re-weighting of stored numbers. The K = 1
# reference does not depend on α, so the terms do not change.
#
#     julia --project=. scripts/paper/reweight_1114.jl
#
# THE RULE: one weight at a time multiplied by
# 0.5, 0.7, 1.3 and 1.5, the other four rescaled to keep Σ α = 1; 20 vectors beside the
# paper's α = (0.25, 0.15, 0.30, 0.10, 0.20). The plans are NOT re-optimized: this says
# whether the plan found under the paper's weights still beats its comparator under other
# weights, on the fresh seeds 17:48, paired by seed. A margin is called resolved when it
# exceeds twice its paired standard error.
#
# Writes records/reweight_1114.txt.

using Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const ALPHA = (0.25, 0.15, 0.30, 0.10, 0.20)
const CONF, SEL = 49:80, 9:48     # the confirmation seeds, and the selection seeds (a fallback, flagged)
const NAMES = ("time lost", "span", "safety", "waves", "proximity")
const FACTORS = (0.5, 0.7, 1.3, 1.5)

# (id, label, the comparator as records/selection_terms.tsv names it)
const CASES = [("d3_m0", "São Silvestre, m = 0", "row 1"),
               ("d3_m0", "São Silvestre, m = 0", "row 8"),
               ("d3_p01", "p = 0.10", "thirds at 300 s"),
               ("d3_p02", "p = 0.20", "thirds at 300 s"),
               ("d3_p03", "p = 0.30", "thirds at 300 s"),
               ("cen3", "calibrated, São Silvestre", "row 1"),
               ("cen3", "calibrated, São Silvestre", "row 8"),
               ("cen2", "calibrated, pinch", "row 1"),
               ("control", "original law", "row 1"),
               ("control", "original law", "row 8"),
               ("loop", "two-lap course", "row 1")]

reweighted(k, a) = ntuple(j -> j == k ? a : ALPHA[j] * (1 - a) / (1 - ALPHA[k]), 5)

# seed => the five terms of the plan reported ("plan") or of a comparator, from
# records/selection_terms.tsv, which scripts/paper/selection_numbers.jl writes from the journals
function terms(id, who)
    d = Dict{Int,NTuple{5,Float64}}()
    for l in eachline(joinpath(SIMS, "selection_terms.tsv"))
        c = split(l, '\t')
        (c[1] == id && c[2] == who) || continue
        d[parse(Int, c[3])] = ntuple(k -> parse(Float64, c[3+k]), 5)
    end
    return d
end

function margin(p, c, α, seeds)
    x = [sum(α .* p[s]) - sum(α .* c[s]) for s in seeds]
    jc = mean(sum(α .* c[s]) for s in seeds)
    return mean(x), std(x) / sqrt(length(x)), 100 * mean(x) / jc
end

io = open(joinpath(SIMS, "reweight_1114.txt"), "w")
say(s) = (println(s); println(io, s))
say("THE REPORTED PLANS UNDER PERTURBED WEIGHTS, the confirmation seeds 49:80, plan − comparator, paired; * resolved (|Δ| > 2 SE)")
say("one weight × f, the others rescaled; α = $(ALPHA)")
for (id, label, cname) in CASES
    p, c = terms(id, "plan"), terms(id, cname)
    onall(ss) = all(q -> haskey(p, q) && haskey(c, q), ss)
    seeds = onall(CONF) ? CONF : onall(SEL) ? SEL : nothing
    seeds === nothing && (say("\n$label, against $cname: (not scored on the fresh seeds)"); continue)
    m0, s0, r0 = margin(p, c, ALPHA, seeds)
    say(@sprintf("\n%s, against %s%s: at the paper's weights %+.4f ± %.4f (%+.1f %%)", label, cname,
                 seeds == CONF ? "" : "  [PROVISIONAL: seeds 9:48, on which the plan was selected]", m0, s0, r0))
    lo, hi, flips, unres = r0, r0, 0, 0
    for k in 1:5
        line = @sprintf("   %-10s", NAMES[k])
        for f in FACTORS
            m, s, r = margin(p, c, reweighted(k, f * ALPHA[k]), seeds)
            lo, hi = min(lo, r), max(hi, r)
            sign(m) == sign(m0) || (flips += 1)
            abs(m) > 2s || (unres += 1)
            line *= @sprintf("  ×%.1f: %+.4f ± %.4f%s (%+5.1f %%)", f, m, s, abs(m) > 2s ? "*" : " ", r)
        end
        say(line)
    end
    say(@sprintf("   over the 20 vectors: %+.1f %% to %+.1f %%; sign changed in %d, not resolved in %d", lo, hi, flips, unres))
end
close(io)
