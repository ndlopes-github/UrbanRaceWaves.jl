#!/usr/bin/env julia
#
# The reported plan of each enriched-law run with K free, as bars: wave sizes in percent
# of the field, the gap before each next wave written above, the long gaps in red. Each
# title gives Ĵ₃₂ of the plan against its comparator's on seeds 17:48 and the margin.
# From records/r2_plans.tsv (the plans, written by scripts/r2_numbers.jl) and the
# M = 32 journals alone. A redrawing of the authors' figure of 1 December 2026, in its format.
#
#     julia --project=. scripts/paper/plans_figure.jl      # writes figures/fig_plans.pdf

using CairoMakie, Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const SEEDS = 17:48
const LONG = 30.0          # a gap above this is drawn as long (the closed ones are within 2 s of 15 s)
const RUNS = [("d3_m0", "São Silvestre, no mixing", "_row_1"), ("d3_p01", "São Silvestre, p = 0.10", ""),
              ("d3_p02", "São Silvestre, p = 0.20", ""), ("d3_p03", "São Silvestre, p = 0.30", ""),
              ("cal3", "Calibrated field, São Silvestre", "_row_1"), ("cal2", "Calibrated field, pinch course", "_row_1")]

function plan(id)
    for l in eachline(joinpath(SIMS, "r2_plans.tsv"))
        c = split(l, '\t')
        c[1] == id || continue
        p = split(replace(c[2], "wc:" => ""), '/')
        return parse.(Float64, split(p[2], ',')), parse.(Float64, split(p[3], ','))
    end
    error("no plan $id")
end
# mean J on SEEDS of the entries that are (or are not) the original's thirds
function J32(file, thirds)
    v = Dict{Int,Float64}()
    for l in eachline(joinpath(SIMS, file))
        (startswith(l, '#') || startswith(l, "K\t")) && continue
        c = split(l, '\t')
        (c[1] == "3" && c[3] in ("1.0,1.0", "300.0,300.0")) == thirds || continue
        v[parse(Int, c[4])] = parse(Float64, c[10])
    end
    return mean(v[s] for s in SEEDS)
end

# The layout is the authors': a bold title with the scores beneath it and the margin at the
# right, bars shaded from the fastest wave to the slowest, a pill above each boundary with the
# gap in seconds (red when long), a dashed line at every gap, and one height scale for all panels.
const NAVY, PALE = Makie.to_color("#1f4e79"), Makie.to_color("#9cc0e4")
shade(r, K) = K == 1 ? NAVY : Makie.RGBAf((1 - (r - 1) / (K - 1)) .* (NAVY.r, NAVY.g, NAVY.b) .+ ((r - 1) / (K - 1)) .* (PALE.r, PALE.g, PALE.b)..., 1)
const YTOP, YPILL = 54.0, 49.0     # every share is below 45 %: the pills sit above the 40 % line

fig = Figure(size = (760, 470), fontsize = 11)   # small canvas: the text prints at about 9 pt on the page
for (i, (id, title, suffix)) in enumerate(RUNS)
    q, g = plan(id)
    shares = 100 .* diff([0.0; q; 1.0])
    maximum(shares) < 45 || error("$id: a share above 45 % does not fit the common scale")
    K = length(shares)
    jp, jc = J32("journal_score_m32_$id.tsv", false), J32("journal_score_m32_$id$suffix.tsv", true)
    row, col = (i - 1) ÷ 3 + 1, (i - 1) % 3 + 1
    gl = fig[row, col] = GridLayout()
    Label(gl[1, 1:2], title; font = :bold, fontsize = 12, halign = :left, tellwidth = false)
    Label(gl[2, 1], @sprintf("J = %.4f vs %.4f", jp, jc); fontsize = 9.5, color = :gray35, halign = :left, tellwidth = false)
    Label(gl[2, 2], replace(@sprintf("%+.1f%%", 100 * (jp - jc) / jc), "-" => "−"); font = :bold, fontsize = 11,
          color = Makie.to_color("#1b6e4b"), halign = :right, tellwidth = false)
    ax = Axis(gl[3, 1:2]; xticks = 1:K, yticks = 0:10:40, xlabel = row == 2 ? "wave (fastest first)" : "",
              ylabel = col == 1 ? "wave size (% of field)" : "", xgridvisible = false, ygridcolor = (:gray, 0.25),
              topspinevisible = false, rightspinevisible = false, leftspinevisible = false, bottomspinecolor = :gray50,
              xticksize = 0, yticksize = 0, xticklabelsize = 9, yticklabelsize = 9, xlabelsize = 10, ylabelsize = 10,
              xticklabelcolor = :gray30, yticklabelcolor = :gray30, xlabelcolor = :gray30, ylabelcolor = :gray30)
    for r in 1:K-1
        long = g[r] > LONG
        lines!(ax, [r + 0.5, r + 0.5], [0, YPILL - 4]; color = long ? :firebrick : :gray55, linestyle = :dash, linewidth = long ? 1.3 : 0.9)
        textlabel!(ax, r + 0.5, YPILL; text = long ? @sprintf("%.0f s", g[r]) : @sprintf("%.0f", g[r]), fontsize = long ? 9.5 : 8,
                   font = long ? :bold : :regular, text_color = long ? :white : :gray30,
                   background_color = long ? Makie.to_color("#b5372c") : Makie.to_color("#e6e6e6"), strokewidth = 0,
                   cornerradius = 4, padding = long ? 3.5 : 3)
    end
    barplot!(ax, 1:K, shares; color = [shade(r, K) for r in 1:K], gap = 0.2)
    text!(ax, 1:K, shares .+ 1.0; text = [@sprintf("%.0f", s) for s in shares], align = (:center, :bottom), fontsize = 9.5)
    ylims!(ax, 0, YTOP); xlims!(ax, 0.4, K + 0.6)
    rowgap!(gl, 1, 1); rowgap!(gl, 2, 2)
    @printf("%-32s K = %d  shares %s  gaps %s  J32 %.4f / %.4f  %+.1f %%\n", title, K, join((@sprintf("%.0f", s) for s in shares), "/"),
            join((@sprintf("%.0f", x) for x in g), "/"), jp, jc, 100 * (jp - jc) / jc)
end
Label(fig[3, 1:3], "Pills above the bars: gap before the next wave, in seconds (long gaps in red); dashed lines mark every gap. Gaps are not drawn to scale.";
      fontsize = 11, color = :gray30)
rowgap!(fig.layout, 2, 6)
save(joinpath(mkpath(joinpath(@__DIR__, "..", "..", "figures")), "fig_plans.pdf"), fig)
println("wrote figures/fig_plans.pdf")
