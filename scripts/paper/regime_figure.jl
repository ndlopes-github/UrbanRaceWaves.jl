#!/usr/bin/env julia
#
# The regime diagram of the paper's Discussion, from its records alone (the jobs r5_* of
# scripts/paper/runs.tsv under the enriched law): the maps of J and of B_max over (K, g)
# on the São Silvestre course at m = 0, equal waves, every gap equal to g, seeds 1:5.
#
#     julia --project=. scripts/paper/regime_figure.jl
#
# Prints, per K, J and B_max at each gap with the standard error of J over the five
# seeds, how far each weighted term but the span and the waves moves along the gaps (the
# gap invariance at m = 0), and J's slope in g, into records/regime_numbers.txt; draws
# figures/fig_regime.png. K = 1 has no gap: its one cell is repeated along its row.

using CairoMakie, Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const GAPS = [15.0, 30.0, 60.0, 90.0, 120.0, 180.0, 240.0, 300.0, 400.0]
const SEEDS = 1:5
const KMAX = 7
const ALPHA = (0.25, 0.15, 0.30, 0.10, 0.20)
const OUT = joinpath(SIMS, "regime_numbers.txt")
rm(OUT; force = true)
say(s...) = (open(io -> print(io, s...), OUT, "a"); print(s...))

# (gap => seed => fields) for one K's journal; K = 1 under the key 0.0
function cells(K)
    d = Dict{Float64,Dict{Int,Vector{Float64}}}()
    path = joinpath(SIMS, "journal_score_r5_regime_K$K.tsv")
    isfile(path) || return d
    for l in eachline(path)
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        f = split(l, '\t')
        parse(Int, f[1]) == K || error("journal_score_r5_regime_K$K.tsv holds a K = $(f[1]) entry")
        g = K == 1 ? 0.0 : parse(Float64, first(split(f[3], ',')))
        get!(d, g, Dict{Int,Vector{Float64}}())[parse(Int, f[4])] = parse.(Float64, f[5:15])
    end
    return d
end
# fields: 1-5 terms, 6 J, 7 T_lost, 8 T_span, 9 B_max, 10 x_Bmax, 11 B_max in the zone
mean_over(c, i) = mean(c[s][i] for s in SEEDS)
se_over(c, i) = std([c[s][i] for s in SEEDS]) / sqrt(length(SEEDS))

J = fill(NaN, length(GAPS), KMAX); B = fill(NaN, length(GAPS), KMAX); TL = fill(NaN, length(GAPS), KMAX)
tlmove = 0.0    # largest move of the time lost along the gaps on a seed, against g = 15 s, over K
for K in 1:KMAX
    d = cells(K)
    keysK = K == 1 ? [0.0] : GAPS
    all(g -> haskey(d, g) && all(s -> haskey(d[g], s), SEEDS), keysK) ||
        (say("K = $K: not complete\n"); continue)
    for (i, g) in enumerate(GAPS)
        c = d[K == 1 ? 0.0 : g]
        J[i, K] = mean_over(c, 6); B[i, K] = mean_over(c, 9); TL[i, K] = mean_over(c, 7)
    end
    c15 = d[K == 1 ? 0.0 : 15.0]
    say(@sprintf("K = %d: J at 15 s %.4f ± %.4f, B_max %.3f", K, mean_over(c15, 6), se_over(c15, 6), mean_over(c15, 9)))
    if K > 1
        c400 = d[400.0]
        # every weighted term but the span, along the gaps, against g = 15 s, paired by seed
        dev = maximum(abs(ALPHA[k] * (d[g][s][k] - c15[s][k])) for g in GAPS, s in SEEDS, k in (1, 3, 5))
        slope = (mean_over(c400, 6) - mean_over(c15, 6)) / (400 - 15) * 100
        global tlmove = max(tlmove, maximum(abs(d[g][s][7] - c15[s][7]) for g in GAPS, s in SEEDS))
        say(@sprintf("; at 400 s %.4f; J rises %.4f per 100 s of gap; B_max %.3f–%.3f over the gaps; largest move of a weighted term but the span and the waves %.1e",
                     mean_over(c400, 6), slope, minimum(B[:, K]), maximum(B[:, K]), dev))
    end
    say("\n")
end
any(isnan, J) && (say("incomplete: no figure\n"); exit(0))
best = argmin(J)
say(@sprintf("lowest J: K = %d at %.0f s, %.4f\n", best[2], GAPS[best[1]], J[best]))
for K in 2:KMAX
    say(@sprintf("K = %d minus K = %d at 15 s: %+.4f\n", K, K - 1, J[1, K] - J[1, K - 1]))
end
say("K of the lowest J at each gap: ", join((@sprintf("%.0f s: %d", GAPS[i], argmin(J[i, :])) for i in eachindex(GAPS)), "; "), "\n")
say(@sprintf("time lost per runner at 15 s: %s s for K = 1, ..., %d; its largest move along the gaps against 15 s, for any K: %.2f s on a seed, %.2f s in the mean over the seeds\n",
             join((@sprintf("%.1f", TL[1, K]) for K in 1:KMAX), ", "), KMAX, tlmove, maximum(abs, TL .- TL[1:1, :])))

blue = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
orange = ["#fde4d6", "#f8b896", "#f28c5c", "#eb6834", "#c4501f", "#9a3c14", "#6e2a0c"]
fig = Figure(size = (1150, 500), fontsize = 13)
# J's colour range is that of K = 2..5: the mass start, at about 0.9, would otherwise take
# the whole scale; it is clipped to the darkest step and its value printed in its cells.
for (col, M, name, ramp, fmt) in ((1, J, rich("Objective ", rich("J"; font = :italic)), blue, "%.3f"),
                                  (3, B, rich("Peak crossing ratio ", rich("B"; font = :italic), subscript("max")), orange, "%.2f"))
    ax = Axis(fig[1, col]; title = name, xlabel = "gap between waves g (s)", ylabel = "number of waves K",
              xticks = (1:length(GAPS), [@sprintf("%.0f", g) for g in GAPS]), yticks = 1:KMAX)
    lo, hi = col == 1 ? extrema(M[:, 2:KMAX]) : extrema(M)
    hm = col == 1 ? heatmap!(ax, 1:length(GAPS), 1:KMAX, M; colormap = cgrad(ramp), colorrange = (lo, hi), highclip = last(ramp)) :
                    heatmap!(ax, 1:length(GAPS), 1:KMAX, M; colormap = cgrad(ramp), colorrange = (lo, hi))
    for i in eachindex(GAPS), K in 1:KMAX
        v = M[i, K]
        text!(ax, i, K; text = Printf.format(Printf.Format(fmt), v), align = (:center, :center), fontsize = 10,
              color = (v - lo) / (hi - lo) > 0.55 ? :white : "#1a1a1a")
    end
    col == 1 && poly!(ax, Rect(best[1] - 0.5, best[2] - 0.5, 1, 1); color = :transparent, strokecolor = "#1a1a1a", strokewidth = 2)
    Colorbar(fig[1, col + 1], hm)
end
save(joinpath(mkpath(joinpath(@__DIR__, "..", "..", "figures")), "fig_regime.png"), fig; px_per_unit = 3)
println("wrote figures/fig_regime.png")
