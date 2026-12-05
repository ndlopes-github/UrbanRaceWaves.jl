#!/usr/bin/env julia
#
# The original law against the enriched one (scripts/paper/simple_vs_enriched.jl), from its
# two records alone: the same seven plans, the best the m = 0 chains visited at K = 1, ..., 7,
# scored under the original law (`published`) and under the enriched law on seeds 9:13.
#
#     julia --project=. scripts/paper/sve_analysis.jl
#
# Per law: J of each configuration, its rank, and each K against the next, paired by
# seed. Between the laws: whether they order the seven alike (Kendall's τ, and the pairs
# both resolve in opposite directions), and each term's weighted contribution to the
# difference between consecutive K under each law. The laws are normalized by their
# own K = 1 references, so J compares within a law; the orderings compare across them.
# Output: records/sve_numbers.txt, also printed.

using Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const SEEDS = 9:13
const ALPHA = (0.25, 0.15, 0.30, 0.10, 0.20)   # version 11.14
const NAMES = ("lost", "span", "safety", "waves", "prox")
const OUT = joinpath(SIMS, "sve_numbers.txt")
rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

function journal(path)
    d = Dict{Int,Dict{Int,Vector{Float64}}}()          # K => seed => fields 5:15
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        K, s = parse(Int, f[1]), parse(Int, f[4])
        haskey(d, K) && haskey(d[K], s) && error("$path: two entries at K = $K on seed $s, so two configurations")
        get!(d, K, Dict{Int,Vector{Float64}}())[s] = parse.(Float64, f[5:15])
    end
    return d
end
Js(c) = [c[s][6] for s in SEEDS]
pse(a, b) = (d = a .- b; (mean(d), std(d) / sqrt(length(d))))
fd(t) = @sprintf("%+.4f ± %.4f%s", t[1], t[2], abs(t[1]) > 2t[2] ? "*" : " ")

L = Dict(law => journal(joinpath(SIMS, "journal_sve1114_$law.tsv")) for law in ("published", "enriched"))
for law in ("published", "enriched")
    d = L[law]
    all(K -> haskey(d, K) && all(s -> haskey(d[K], s), SEEDS), 1:7) || (say("$law: incomplete"); exit(0))
end
order = Dict(law => sortperm([mean(Js(L[law][K])) for K in 1:7]) for law in keys(L))
for law in ("published", "enriched")
    d = L[law]
    say("== $law law, seeds 9:13")
    for K in 1:7
        say(@sprintf("   K = %d  J %.4f  T_lost %.1f s  B_max %.2f", K, mean(Js(d[K])),
                     mean(d[K][s][7] for s in SEEDS), mean(d[K][s][9] for s in SEEDS)))
    end
    say("   ranking: ", join(("K=$K" for K in order[law]), " < "))
    for K in 2:7
        w = [mean(ALPHA[k] * (d[K][s][k] - d[K-1][s][k]) for s in SEEDS) for k in 1:5]
        say(@sprintf("   K = %d − K = %d: ", K, K - 1), fd(pse(Js(d[K]), Js(d[K-1]))), "; by weighted term ",
                join((@sprintf("%s %+.4f", NAMES[k], w[k]) for k in 1:5), ", "))
    end
end
pos(o) = Dict(K => i for (i, K) in enumerate(o))
p1, p2 = pos(order["published"]), pos(order["enriched"])
let c = 0, d = 0, opp = String[]
    for a in 1:7, b in a+1:7
        s = sign(p1[a] - p1[b]) * sign(p2[a] - p2[b]); s > 0 ? (c += 1) : (d += 1)
        r1 = pse(Js(L["published"][a]), Js(L["published"][b])); r2 = pse(Js(L["enriched"][a]), Js(L["enriched"][b]))
        if abs(r1[1]) > 2r1[2] && abs(r2[1]) > 2r2[2] && sign(r1[1]) != sign(r2[1])
            push!(opp, "K=$a/K=$b")
        end
    end
    say(@sprintf("Kendall τ between the laws' orderings: %+.2f; pairs both laws resolve in opposite directions: %s",
                 (c - d) / (c + d), isempty(opp) ? "none" : join(opp, ", ")))
end
