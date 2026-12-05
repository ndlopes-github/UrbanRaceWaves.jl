#!/usr/bin/env julia
#
# The reported plan of each enriched-law run with K free, as bars: wave sizes in percent
# of the field, the gap before each next wave written above, the long gaps in red. Each
# title gives Ĵ₃₂ of the plan against its comparator's on the confirmation seeds 49:80 and
# the margin. From records/selection_summary.tsv alone, which
# scripts/paper/selection_numbers.jl writes from the journals: the plan reported is the
# candidate with the lowest mean J on seeds 9:48 (the protocol of 4 December 2026).
# A redrawing of the authors' figure of 1 December 2026, in its format.
# It stops unless every selection is final and confirmed; PROVISIONAL=1 draws what there
# is, with the scores of seeds 9:48 where seeds 49:80 are missing, and says so.
#
#     julia --project=. scripts/paper/plans_figure.jl      # writes figures/fig_plans.pdf

using CairoMakie, Statistics, Printf

const SIMS = joinpath(@__DIR__, "..", "..", "records")
const LONG = 30.0          # a gap above this is drawn as long (the closed ones are within 2 s of 15 s)
const RUNS = [("d3_m0", "São Silvestre, no mixing"), ("d3_p01", "São Silvestre, p = 0.10"),
              ("d3_p02", "São Silvestre, p = 0.20"), ("d3_p03", "São Silvestre, p = 0.30"),
              ("cen3", "Calibrated field, São Silvestre"), ("cen2", "Calibrated field, pinch course")]
const PROVISIONAL = get(ENV, "PROVISIONAL", "") == "1"

# The plan of a scenario and the scores of its title: the first line of the scenario in
# the summary, which is its first comparator (row 1, or the thirds at 300 s with mixing).
function plan(id)
    for l in eachline(joinpath(SIMS, "selection_summary.tsv"))
        c = split(l, '\t')
        c[1] == id || continue
        w = split(replace(c[3], "wc:" => ""), '/')
        final, conf = c[2] == "1", c[6] != "NaN"
        (final && conf) || PROVISIONAL || error("$id: the selection is not final or not confirmed on seeds 49:80")
        (final && conf) || println("PROVISIONAL $id: ", final ? "" : "selection not final; ", conf ? "" : "scores of seeds 9:48")
        jp, jc = conf ? (parse(Float64, c[6]), parse(Float64, c[7])) : (parse(Float64, c[8]), parse(Float64, c[9]))
        return parse.(Float64, split(w[2], ',')), parse.(Float64, split(w[3], ',')), jp, jc
    end
    PROVISIONAL || error("no plan $id in records/selection_summary.tsv")
    return nothing
end

# The layout is the authors': a bold title with the scores beneath it and the margin at the
# right, bars shaded from the fastest wave to the slowest, a pill above each boundary with the
# gap in seconds (red when long), a dashed line at every gap, and one height scale for all panels.
const NAVY, PALE = Makie.to_color("#1f4e79"), Makie.to_color("#9cc0e4")
shade(r, K) = K == 1 ? NAVY : Makie.RGBAf((1 - (r - 1) / (K - 1)) .* (NAVY.r, NAVY.g, NAVY.b) .+ ((r - 1) / (K - 1)) .* (PALE.r, PALE.g, PALE.b)..., 1)
const YTOP, YPILL = 54.0, 49.0     # every share is below 45 %: the pills sit above the 40 % line

fig = Figure(size = (760, 470), fontsize = 11)   # small canvas: the text prints at about 9 pt on the page
for (i, (id, title)) in enumerate(RUNS)
    pl = plan(id)
    pl === nothing && (println("PROVISIONAL $id: no plan yet, panel left empty"); continue)
    q, g, jp, jc = pl
    shares = 100 .* diff([0.0; q; 1.0])
    maximum(shares) < 45 || error("$id: a share above 45 % does not fit the common scale")
    K = length(shares)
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
const FIGNAME = PROVISIONAL ? "fig_plans_provisional.pdf" : "fig_plans.pdf"
save(joinpath(mkpath(joinpath(@__DIR__, "..", "..", "figures")), FIGNAME), fig)
println("wrote figures/", FIGNAME)
