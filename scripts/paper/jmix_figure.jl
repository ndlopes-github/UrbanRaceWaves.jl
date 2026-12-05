#!/usr/bin/env julia
#
# J against the mixture for fixed plans, point by point:
# three plans on the São Silvestre course, misplacement p from 0 to 30 %, seeds 1:32
# with common random numbers. From the records alone: journal_score_r4_K<K>_m<m>.tsv and
# journal_score_jmix_K<K>_m<m>.tsv (the jobs r4_* and jmix_* of scripts/paper/runs.tsv).
#
#     julia --project=. scripts/paper/jmix_figure.jl
#
# Prints each curve (m, p, J with its standard error over the seeds, T_lost, B_max) into
# records/jmix_numbers.txt and draws figures/fig_jmix.png. A point enters only when all 32
# seeds are in its record.

using CairoMakie, Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const SEEDS = 1:32
const N = 10_000
const PMAX = 0.30
const OUT = joinpath(SIMS, "jmix_numbers.txt")
rm(OUT; force = true)
say(s...) = (open(io -> println(io, s...), OUT, "a"); println(s...))

# the plans: (K, the journal's g column, label)
const PLANS = [(5, "15,15,15,15", "five equal waves, gaps 15 s"),
               (5, "300,300,300,300", "five equal waves, gaps 300 s"),
               (3, "300,300", "three equal waves, gaps 300 s")]

samegaps(a, b) = parse.(Float64, split(a, ',')) == parse.(Float64, split(b, ','))
equalshares(q, K) = maximum(abs.(parse.(Float64, split(q, ',')) .- (1:K-1) ./ K)) < 1e-5

# m => seed => (J, T_lost, B_max) for one plan
function curve(K, g)
    d = Dict{Int,Dict{Int,NTuple{3,Float64}}}()
    for f in readdir(SIMS)
        mt = match(Regex("^journal_score_(r4|jmix)_K$(K)_m(\\d+)\\.tsv\$"), f)
        mt === nothing && continue
        m = parse(Int, mt[2])
        for l in eachline(joinpath(SIMS, f))
            (startswith(l, '#') || startswith(l, "K\t")) && continue
            c = split(l, '\t')
            (parse(Int, c[1]) == K && equalshares(c[2], K) && samegaps(c[3], g)) || continue
            get!(d, m, Dict{Int,NTuple{3,Float64}}())[parse(Int, c[4])] =
                (parse(Float64, c[10]), parse(Float64, c[11]), parse(Float64, c[13]))
        end
    end
    ms = sort([m for (m, v) in d if all(s -> haskey(v, s), SEEDS) && m * K * (K - 1) / N <= PMAX + 1e-9])
    return ms, d
end

fig = Figure(size = (1100, 470), fontsize = 14)
axJ = Axis(fig[1, 1]; xlabel = "misplaced runners p (%)", ylabel = "J", title = "objective", xticks = 0:5:30)
axT = Axis(fig[1, 2]; xlabel = "p (%)", ylabel = "time lost (s per runner)", title = "time lost", xticks = 0:10:30)
axB = Axis(fig[1, 3]; xlabel = "p (%)", ylabel = rich("B", subscript("max")), title = "peak beyond the start zone", xticks = 0:10:30)
colsize!(fig.layout, 1, Relative(0.46))
cols = Makie.wong_colors()
for (i, (K, g, label)) in enumerate(PLANS)
    ms, d = curve(K, g)
    isempty(ms) && (say("$label: no complete point"); continue)
    p = [100 * m * K * (K - 1) / N for m in ms]
    col(j) = [mean(d[m][s][j] for s in SEEDS) for m in ms]
    J, T, B = col(1), col(2), col(3)
    se = [std([d[m][s][1] for s in SEEDS]) / sqrt(length(SEEDS)) for m in ms]
    say("\n$label: $(length(ms)) points")
    say("     m    p(%)       J       SE   T_lost   B_max")
    for k in eachindex(ms)
        say(@sprintf("  %4d  %6.2f  %.4f  %.4f   %6.1f   %5.2f", ms[k], p[k], J[k], se[k], T[k], B[k]))
    end
    # paired with the unmixed plan, seed by seed: the change from p = 0 and its standard error
    if ms[1] == 0
        dl = [d[ms[end]][s][1] - d[0][s][1] for s in SEEDS]
        say(@sprintf("  J at p = %.1f %% minus J at 0, paired: %+.4f ± %.4f; steps down %d, up %d", p[end], mean(dl),
                     std(dl) / sqrt(length(SEEDS)), count(<(0), diff(J)), count(>(0), diff(J))))
        # the first step, and the largest step against the direction of the whole curve
        rev = maximum(max.(0.0, -sign(mean(dl)) .* diff(J)))
        say(@sprintf("  first step, to p = %.2f %%: %+.4f; largest step against the curve's direction: %.4f",
                     p[2], J[2] - J[1], rev))
    end
    band!(axJ, p, J .- 2 .* se, J .+ 2 .* se; color = (cols[i], 0.18))
    scatterlines!(axJ, p, J; color = cols[i], markersize = 7, label = label)
    scatterlines!(axT, p, T; color = cols[i], markersize = 5)
    scatterlines!(axB, p, B; color = cols[i], markersize = 5)
end
Legend(fig[2, 1:3], axJ; orientation = :horizontal, framevisible = false)
for dir in ("figures",)
    save(joinpath(mkpath(joinpath(@__DIR__, "..", "..", dir)), "fig_jmix.png"), fig; px_per_unit = 2)
end
println("\nwrote figures/fig_jmix.png")   # the numbers above are in records/jmix_numbers.txt
