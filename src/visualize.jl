# Figures for race organisers.
#
# Three views that need no simulation output: the course as it will be run, the
# field as it lines up behind the line, and the field's speed distribution
# against the published data it is sampled from.
#
# Every function returns the `Figure` and none of them saves. The caller decides
# where a figure goes, which is what lets the same code serve a script, a
# notebook and a test. `figure_kwargs` is splatted *after* the defaults, so a
# caller can override `size`, `fontsize` or `backgroundcolor` without losing the
# rest.
#
# Colour policy. Wave identity uses Wong's colourblind-safe palette (Wong 2011,
# Nat. Methods 8:441), which Makie ships as `wong_colors()`. Its weakest pair
# under deuteranopia is pink/green (ΔE ≈ 7.6 in OKLab×100, below the ΔE ≥ 8
# comfort threshold), so identity is never carried by colour alone: every wave
# also gets its own panel and a written label. Wong's yellow is dropped — it
# has a contrast ratio of 1.6:1 against white and is unreadable as a small dot.

"""
    wave_palette(K)

`K` colours for wave identity, in a fixed order — wave `r` always gets colour
`r`, so a figure recoloured for a different `K` does not repaint the waves it
keeps.

Up to six waves this is Wong's colourblind-safe palette (blue, orange, green,
vermillion, sky, pink); beyond six no categorical palette stays separable, so
the colours are sampled from `:viridis` instead, which at least keeps wave
order legible as a ramp.

Not exported: it is an implementation detail of the figures below.
"""
function wave_palette(K::Integer)
    K ≥ 1 || throw(ArgumentError("need at least one wave, got K = $K"))
    base = Makie.wong_colors()[[1, 2, 3, 6, 5, 4]]   # yellow (index 7) dropped
    K ≤ length(base) && return base[1:K]
    return Makie.resample_cmap(:viridis, K)
end

"Format `t` seconds as `m:ss`, the form a race clock shows."
function _clock(t::Real)
    ts = round(Int, t)
    return @sprintf("%d:%02d", div(ts, 60), mod(ts, 60))
end

"""
    _padded_limits(lo, hi; pad = 0.08, minspan = 2.0)

Axis limits for data spanning `[lo, hi]`, with `pad` of the span as margin and
a floor of `minspan` on the span itself.

The floor matters for a flat course: `lo == hi == 0` would otherwise give a
degenerate axis, and any span smaller than `minspan` would magnify sub-metre
spline wiggle into an apparent hill. Two metres over ten kilometres is flat.
"""
function _padded_limits(lo::Real, hi::Real; pad::Real = 0.08, minspan::Real = 2.0)
    lo, hi = float(lo), float(hi)
    span = hi - lo
    if span < minspan
        mid = (lo + hi) / 2
        lo, hi = mid - minspan / 2, mid + minspan / 2
        span = minspan
    end
    return (lo - pad * span, hi + pad * span)
end

# Muted ink for annotations: readable, but never competing with the data.
const _MUTED = :gray35

"""
    _km_ticks(len_km)

Tick positions in km for a course of length `len_km`, at the round spacing an
organiser thinks in (a kilometre on a road race, finer on a short lap). Makie's
automatic ticks give 0/5/10 on a 10 km course, which hides the km markers that
matter for placing marshals.
"""
function _km_ticks(len_km::Real)
    step = len_km ≤ 2 ? 0.25 : len_km ≤ 6 ? 0.5 : len_km ≤ 15 ? 1.0 : 5.0
    return 0.0:step:len_km
end

"""
    plot_course(course; npoints = 1001, figure_kwargs = (;))

Elevation and road width along **one lap** of `course`, stacked on a shared
distance axis in kilometres. Returns the `Figure`; does not save it.

The two panels are what an organiser needs to see together: where the climbs
are and where the road pinches. The narrowest point is marked, since that is
where a queue forms.

For a multi-lap course the figure shows one lap and says so in the title — the
geometry is identical on every lap by construction.

# Accuracy of the annotations

Total climb and drop are `Σ (Δelev)⁺` and `Σ (Δelev)⁻` over the `npoints`
plotting samples. They are *estimates* of `∫ (e')^± dx`, exact only in the
limit of a fine grid, and they can only under-report (a coarse grid cannot see
a bump it steps over). At the default 1001 samples the grid is 10 m on a 10 km
course, well below the length scale of any real course feature. The narrowest
width and its location are likewise the minimum *over the sampled grid*, not
the analytic minimum of the spline.
"""
function plot_course(course::Course; npoints::Integer = 1001, figure_kwargs = (;))
    npoints ≥ 2 || throw(ArgumentError("npoints must be at least 2, got $npoints"))

    x = collect(range(0.0, course.lap_length; length = npoints))
    # The interpolants are read directly rather than through `elevation`/`width`:
    # those accessors wrap, and at exactly x = lap_length wrapping returns the
    # *start* of the lap. Here we want the geometry of the closed interval.
    elev = course.elev_itp.(x)
    wid  = course.width_itp.(x)
    xk   = x ./ 1000

    de = diff(elev)
    climb = sum(d for d in de if d > 0; init = 0.0)
    drop  = -sum(d for d in de if d < 0; init = 0.0)
    wmin, imin = findmin(wid)
    wmax = maximum(wid)
    flat_elev  = maximum(elev) - minimum(elev) < 2.0
    const_wide = wmax - wmin < 0.05

    fig = Figure(; size = (900, 560), fontsize = 13, figure_kwargs...)

    title = if course.nlaps > 1
        @sprintf("%s — one lap of %.2f km, run %d times (%.2f km total)",
                 course.name, course.lap_length / 1000, course.nlaps,
                 racedistance(course) / 1000)
    else
        @sprintf("%s — %.2f km", course.name, racedistance(course) / 1000)
    end

    ticks = _km_ticks(course.lap_length / 1000)
    axe = Axis(fig[1, 1]; title = title, titlealign = :left, titlesize = 15,
               ylabel = "elevation (m)", xticks = ticks)
    axw = Axis(fig[2, 1]; ylabel = "road width (m)", xticks = ticks,
               xlabel = course.nlaps > 1 ? "distance along the lap (km)" : "distance (km)")

    elo, ehi = _padded_limits(minimum(elev), maximum(elev))
    band!(axe, xk, fill(elo, length(xk)), elev; color = (Makie.wong_colors()[1], 0.25))
    lines!(axe, xk, elev; color = Makie.wong_colors()[1], linewidth = 2)
    ylims!(axe, elo, ehi)

    band!(axw, xk, zeros(length(xk)), wid; color = (Makie.wong_colors()[3], 0.25))
    lines!(axw, xk, wid; color = Makie.wong_colors()[3], linewidth = 2)
    ylims!(axw, 0, wmax * 1.25)

    text!(axe, 0.01, 0.94;
          text = flat_elev ? "flat — no significant elevation change" :
                 @sprintf("climbs %.0f m in total, drops %.0f m", climb, drop),
          space = :relative, align = (:left, :top), color = _MUTED, fontsize = 11)

    if const_wide
        text!(axw, 0.01, 0.94; text = @sprintf("constant width, %.1f m", wmin),
              space = :relative, align = (:left, :top), color = _MUTED, fontsize = 11)
    else
        scatter!(axw, [xk[imin]], [wmin]; color = Makie.wong_colors()[6], markersize = 10)
        text!(axw, xk[imin], wmin;
              text = @sprintf(" narrowest: %.1f m at %.2f km", wmin, xk[imin]),
              align = (:left, :bottom), color = _MUTED, fontsize = 11, offset = (2, 4))
    end

    hidexdecorations!(axe; grid = false)
    linkxaxes!(axe, axw)
    xlims!(axw, 0, last(xk))
    rowgap!(fig.layout, 8)
    return fig
end

"""
    plot_start(course, pop, start; markersize = nothing, figure_kwargs = (;))

The field as it lines up: one panel per wave, every runner a dot at the
position and lateral slot they occupy in the pen. Returns the `Figure`; does
not save it.

Each panel is titled with what an organiser asks for — how many runners, when
the wave is released, how deep its block is, and the range of finishing times
its members would run unobstructed.

# Why one panel per wave rather than one picture

Every wave forms *at the line*: [`assign_start`](@ref) gives every wave a
runner at `start_pos = 0`, because wave `r+1` closes up to the line only after
wave `r` has gone. Drawn in a single axis the blocks would sit on top of one
another. Separate panels on a shared axis keep the picture literal — no
position is invented — while making the depths directly comparable.

# Lateral slots are reconstructed, not stored

`StartAssignment` records `start_pos` but not the lateral slot, so the slot is
recovered here: runners sharing a wave *and* an exact `start_pos` are one row,
and are laid across the road in ascending runner index. For any assignment
built by [`assign_start`](@ref) this is exact rather than approximate — that
function writes `-row * row_spacing` for every member of a row, one
deterministic `Float64` product, so members of a row share the value bit for
bit, and it fills rows in ascending index order.

A hand-built `StartAssignment` with more runners in a row than the start width
allows will draw dots outside the road edges; that is a faithful picture of
the assignment, not a plotting error.
"""
function plot_start(course::Course, pop::Population, start::StartAssignment;
                    markersize::Union{Nothing,Real} = nothing, figure_kwargs = (;))
    N = length(start)
    N == pop.N ||
        throw(ArgumentError("population has $(pop.N) runners but the start assignment has $N"))
    N ≥ 1 || throw(ArgumentError("nothing to plot: empty start assignment"))
    K = maximum(start.wave)

    road_w  = width(course, 0.0)
    per_row = max(1, floor(Int, road_w))
    lane_w  = road_w / per_row

    # Slot within the row, reconstructed; see the docstring for why this is exact
    # for assignments produced by `assign_start`.
    slot = Vector{Int}(undef, N)
    seen = Dict{Tuple{Int,Float64},Int}()
    @inbounds for i in 1:N
        key = (start.wave[i], start.start_pos[i])
        c = get(seen, key, 0)
        slot[i] = c
        seen[key] = c + 1
    end
    # Lanes fill the road from one edge to the other; a partial last row is
    # left-aligned, which is how the runners are actually placed.
    y = @. (slot + 0.5) * lane_w - road_w / 2

    ms = markersize === nothing ? (N ≤ 500 ? 7.0 : N ≤ 2_000 ? 5.0 : N ≤ 10_000 ? 3.5 : 2.5) :
         Float64(markersize)
    cols = wave_palette(K)
    dist = racedistance(course)

    fig = Figure(; size = (960, 150 + 115 * K), fontsize = 13, figure_kwargs...)
    # `tellwidth = false` is load-bearing: a Label defaults to telling its width
    # to the column, which then sizes to the *text*, and the axes — which do not
    # tell width — shrink to match. Verified by rendering both ways.
    Label(fig[0, 1],
          @sprintf("Start pen — %s — %d runners in %d wave%s, road %.1f m wide (%d abreast)",
                   course.name, N, K, K == 1 ? "" : "s", road_w, per_row);
          fontsize = 15, font = :bold, halign = :left, tellwidth = false,
          padding = (0, 0, 4, 0))

    axs = Vector{Axis}(undef, K)
    for r in 1:K
        idx = findall(==(r), start.wave)
        ax = Axis(fig[r, 1]; ylabel = "across the road (m)",
                  titlealign = :left, titlesize = 12)
        axs[r] = ax
        hlines!(ax, [-road_w / 2, road_w / 2]; color = :gray70, linestyle = :dash,
                linewidth = 1)
        vlines!(ax, [0.0]; color = :black, linewidth = 1.5)
        if isempty(idx)
            ax.title = @sprintf("Wave %d  ·  empty", r)
        else
            scatter!(ax, start.start_pos[idx], y[idx]; color = cols[r], markersize = ms)
            depth = -minimum(start.start_pos[idx])
            t_lo  = dist / (60 * maximum(pop.baseline_speed[idx]))
            t_hi  = dist / (60 * minimum(pop.baseline_speed[idx]))
            # A wave whose departure is timed from its predecessor clearing the
            # line has no release time until a race has been run, so there is
            # nothing to put on a clock here. Say that rather than invent one.
            lo = minimum(start.release_time[idx])
            when = isfinite(lo) ?
                @sprintf("released %s (last row %s)", _clock(lo),
                         _clock(maximum(start.release_time[idx]))) :
                @sprintf("released %.0f s after wave %d clears", start.gap[r - 1], r - 1)
            ax.title = @sprintf(
                "Wave %d  ·  %d runners  ·  %s  ·  %.0f m deep  ·  unobstructed finish %.0f–%.0f min",
                r, length(idx), when, depth, t_lo, t_hi)
        end
        ylims!(ax, -road_w / 2 - lane_w, road_w / 2 + lane_w)
        r < K && hidexdecorations!(ax; grid = false)
    end
    axs[K].xlabel = "position relative to the start line (m) — runners face right →"
    text!(axs[1], 0.0, road_w / 2 + lane_w; text = "start line",
          align = (:right, :top), color = _MUTED, fontsize = 11, offset = (-4, 0))
    linkxaxes!(axs...)
    rowgap!(fig.layout, 6)
    return fig
end

"""
    plot_speed_distribution(pop; distance_m = 10_000.0, bin_edge = :left,
                            bins = 40, figure_kwargs = (;))

The field's free-running speeds, checked against the distribution they were
drawn from. Returns the `Figure`; does not save it.

Top panel: how many runners at each speed, with the equivalent finishing time
on the upper axis. Bottom panel: the share of the field at or below each
speed, for this field and for the published 2015 São Silvestre finishing-time
data — the two curves coincide exactly when the sampling is right, so the
figure *is* the check.

# What the published curve is, exactly

[`sample_population`](@ref) draws `v = distance_m / (60 · Q(U))` with `U`
uniform and `Q` the quantile function of [`finish_time_quantile`](@ref).
Because `Q` is non-decreasing, `P(V ≤ distance_m/(60·Q(u))) = P(U ≥ u) = 1-u`,
with equality wherever `Q` is strictly increasing. The dashed curve is that
exact statement, plotted parametrically as `(distance_m/(60·Q(u)), 1-u)`.

The one place the identity is an inequality is the flat left tail of `Q`:
under constant extrapolation `Q(u) = 30` min for `u ≤ 0.0015`, an atom holding
0.15 % of the field. Expect the two curves to part by no more than that at the
fast end.

`distance_m` and `bin_edge` must match the values `sample_population` was
called with — neither is recorded in `Population`, and both default here to
that function's own defaults. A mismatch shows up as a visible, uniform gap
between the curves, which is a feature: it makes the mistake loud.

The reported "largest gap" is a supremum over the plotted grid, hence a lower
bound on the true Kolmogorov–Smirnov distance.
"""
function plot_speed_distribution(pop::Population; distance_m::Real = 10_000.0,
                                 bin_edge::Symbol = :left, bins::Integer = 40,
                                 figure_kwargs = (;))
    distance_m > 0 || throw(ArgumentError("distance_m must be positive, got $distance_m"))
    bins ≥ 1 || throw(ArgumentError("need at least one histogram bin, got $bins"))
    v = pop.baseline_speed
    N = length(v)

    Q = finish_time_quantile(; bin_edge = bin_edge)
    u = range(0.0, 1.0; length = 601)
    v_pub = [distance_m / (60 * Q(ui)) for ui in u]     # decreasing in u
    F_pub = 1 .- u
    # Sampled CDF at the same grid points, so the gap is measured like for like.
    gap = maximum(abs(count(≤(vp), v) / N - Fp) for (vp, Fp) in zip(v_pub, F_pub))

    vs = sort(v)
    F_emp = (1:N) ./ N

    vlo, vhi = extrema(v)
    pad = 0.03 * (vhi - vlo + eps())
    xlo, xhi = vlo - pad, vhi + pad

    fig = Figure(; size = (900, 620), fontsize = 13, figure_kwargs...)
    # The title is a Label rather than an Axis title: the upper axis carries the
    # finishing-time scale, and an axis title would be drawn on top of it.
    # See the note on `tellwidth` in `plot_start`.
    Label(fig[1, 1], @sprintf("Free-running speed of the field (%d runners)", N);
          fontsize = 15, font = :bold, halign = :left, tellwidth = false,
          padding = (0, 0, 2, 0))
    axh = Axis(fig[2, 1]; ylabel = "runners")
    axc = Axis(fig[3, 1]; xlabel = "free-running speed (m/s)",
               ylabel = "share of the field (%)")

    hist!(axh, v; bins = bins, color = (Makie.wong_colors()[1], 0.75),
          strokewidth = 0.5, strokecolor = :white)

    lines!(axc, vs, 100 .* F_emp; color = Makie.wong_colors()[1], linewidth = 2.5,
           label = "this field")
    lines!(axc, reverse(v_pub), reverse(100 .* F_pub); color = :black, linewidth = 1.8,
           linestyle = :dash, label = "published São Silvestre data")
    axislegend(axc; position = :rb, framevisible = false, labelsize = 11)
    text!(axc, 0.02, 0.96;
          text = @sprintf("largest gap between the two: %.2f %% of the field", 100 * gap),
          space = :relative, align = (:left, :top), color = _MUTED, fontsize = 11)

    # Upper axis in finishing time: the same data, in the unit organisers use.
    # Ticks are placed at round finishing times, so they are unevenly spaced in
    # speed — the mapping t = distance/(60 v) is a hyperbola, not a rescaling.
    # Candidates are swept slowest-first (i.e. ascending in speed) and one is
    # kept only if it clears the last kept tick by 7 % of the axis: round times
    # crowd together at the slow end, where the hyperbola is flat.
    nice_t = (30, 35, 40, 45, 50, 55, 60, 70, 80, 90, 100, 120)
    keep = Int[]
    last_v = -Inf
    for t in reverse(nice_t)
        vt = distance_m / (60 * t)
        if xlo ≤ vt ≤ xhi && vt - last_v ≥ 0.07 * (xhi - xlo)
            push!(keep, t)
            last_v = vt
        end
    end
    axt = Axis(fig[2, 1]; xaxisposition = :top,
               xlabel = @sprintf("equivalent %.0f km finishing time (min)", distance_m / 1000),
               xticks = ([distance_m / (60 * t) for t in keep], [string(t) for t in keep]),
               xgridvisible = false)
    hideydecorations!(axt)
    hidespines!(axt, :l, :r, :b)

    hidexdecorations!(axh; grid = false)
    linkxaxes!(axh, axc, axt)
    xlims!(axc, xlo, xhi)
    ylims!(axc, 0, 100)
    ylims!(axh, 0, nothing)
    rowgap!(fig.layout, 8)
    return fig
end
