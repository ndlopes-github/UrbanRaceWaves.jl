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
const SEEDS = 17:48
const NAMES = ("time lost", "span", "safety", "waves", "proximity")
const FACTORS = (0.5, 0.7, 1.3, 1.5)

# (id, label, the comparator's journal suffix or "" when it is in the plan's own journal, comparator label)
const CASES = [("d3_m0", "São Silvestre, m = 0", "_row_1", "row 1"),
               ("d3_m0", "São Silvestre, m = 0", "_row_8", "row 8"),
               ("d3_p01", "p = 0.10", "", "thirds at 300 s"),
               ("d3_p02", "p = 0.20", "", "thirds at 300 s"),
               ("d3_p03", "p = 0.30", "", "thirds at 300 s"),
               ("cal3", "calibrated, São Silvestre", "_row_1", "row 1"),
               ("cal3", "calibrated, São Silvestre", "_row_8", "row 8"),
               ("cal2", "calibrated, pinch", "_row_1", "row 1"),
               ("control", "original law", "_row_1", "row 1"),
               ("control", "original law", "_row_8", "row 8"),
               ("loop", "two-lap course", "_row_1", "row 1")]

reweighted(k, a) = ntuple(j -> j == k ? a : ALPHA[j] * (1 - a) / (1 - ALPHA[k]), 5)

# seed => the five terms, for the entries of a journal that are (or are not) the original's thirds
function terms(file, thirds::Bool)
    d = Dict{Int,NTuple{5,Float64}}()
    for l in eachline(joinpath(SIMS, file))
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        c = split(l, '\t')
        q = parse.(Float64, split(c[2], ','))
        isthirds = c[1] == "3" && maximum(abs.(q .- [1 / 3, 2 / 3])) < 1e-3 && c[3] in ("1.0,1.0", "300.0,300.0")
        isthirds == thirds || continue
        t = ntuple(k -> parse(Float64, c[4+k]), 5)
        # the stored J must be the paper's weighting of the stored terms
        abs(sum(ALPHA .* t) - parse(Float64, c[10])) < 1e-9 || error("$file: J is not Σ α term at seed $(c[4])")
        d[parse(Int, c[4])] = t
    end
    all(s -> haskey(d, s), SEEDS) || error("$file: seeds $(SEEDS) incomplete (thirds = $thirds)")
    return d
end

function margin(p, c, α)
    x = [sum(α .* p[s]) - sum(α .* c[s]) for s in SEEDS]
    jc = mean(sum(α .* c[s]) for s in SEEDS)
    return mean(x), std(x) / sqrt(length(x)), 100 * mean(x) / jc
end

io = open(joinpath(SIMS, "reweight_1114.txt"), "w")
say(s) = (println(s); println(io, s))
say("THE REPORTED PLANS UNDER PERTURBED WEIGHTS, seeds 17:48, plan − comparator, paired; * resolved (|Δ| > 2 SE)")
say("one weight × f, the others rescaled; α = $(ALPHA)")
for (id, label, suffix, cname) in CASES
    p = terms("journal_score_m32_$id.tsv", false)
    c = terms("journal_score_m32_$id$suffix.tsv", true)
    m0, s0, r0 = margin(p, c, ALPHA)
    say(@sprintf("\n%s, against %s: at the paper's weights %+.4f ± %.4f (%+.1f %%)", label, cname, m0, s0, r0))
    lo, hi, flips, unres = r0, r0, 0, 0
    for k in 1:5
        line = @sprintf("   %-10s", NAMES[k])
        for f in FACTORS
            m, s, r = margin(p, c, reweighted(k, f * ALPHA[k]))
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
