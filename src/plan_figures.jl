# Figures and an animation of a simulated plan, for race organizers.
#
# Same policy as visualize.jl: every function returns what it drew and saves
# nothing, except `animate_plan`, whose output is a file by nature. Wave identity
# is Wong's colourblind-safe palette (`wave_palette`), and never colour alone: a
# panel that tells waves apart also labels them.

"""
    plot_plan(r::PlanReport; figure_kwargs = (;)) -> Figure

The plan's kept race in five panels:
- **crowding along the course**: the worst crowding at each point, against the
  discomfort and the danger thresholds;
- **the road's width**, beneath it on the same distance axis, since a pinch point
  is usually where the road narrows;
- **runners on the course** over time, with each wave's departure marked;
- **finish-line arrivals** per minute, by wave;
- **time lost to crowding**, by wave.

Every panel shows the kept race, the seed `r.seed`. The title gives the means
over all of `r.score`'s seeds.

How crowding is measured. At each point of the course, every window of a few
seconds counts the runners crossing it and converts the count into a density
using the road's width and the runners' speed. The curves are the worst such
density at each point over the race, divided by the threshold of its tier, which
at the default [`CrossingSpec`](@ref) is:
- **discomfort**, 0.375 runners/m² sustained over 5 s;
- **danger**, 1.2 runners/m² over 2 s.

The legend gives the thresholds of the report's own `xspec`.

So a value above 1 means the tier was reached there. `B_max` in the report is
the highest point of the danger curve.
"""
function plot_plan(r::PlanReport; figure_kwargs = (;))
    K = r.plan.K
    cols = wave_palette(K)
    f = r.crossings
    xk = f.centres ./ 1000
    Lk = racedistance(r.course) / 1000
    ticks = _km_ticks(Lk)
    lostv = time_lost(r)
    wave = r.start.wave
    dep = _departures(r)
    ts = r.score.terms
    lost, span, B = (_mean_se([getfield(t, s) for t in ts]) for s in (:T_lost, :T_span, :Bmax))

    fig = Figure(; size = (1200, 980), fontsize = 13, figure_kwargs...)
    sh = join((@sprintf("%.0f", 100x) for x in wave_shares(r.plan)), "/")
    gaps = K == 1 ? "one wave" : "gaps " * join((@sprintf("%.0f", g) for g in r.plan.g), ", ") * " s"
    mixtxt = r.mixing > 0 ? @sprintf(", %.0f %% of runners in another wave", 100r.realized_mixing) : ""
    Label(fig[1, 1:3],
          @sprintf("%s: %d waves (%s %% of %d runners), %s%s", r.course.name, K, sh, r.N, gaps, mixtxt);
          fontsize = 16, font = :bold, halign = :left, tellwidth = false)
    Label(fig[2, 1:3],
          @sprintf("Mean over %d draws of the field: %.0f s lost to crowding per runner · event span %s · worst crowding %.2f × the danger threshold.   Panels: draw %d.",
                   r.score.M, lost[1], _hms(span[1]), B[1], r.seed);
          fontsize = 12, color = _MUTED, halign = :left, tellwidth = false)

    # crowding along the course, and the road beneath it
    axB = Axis(fig[3, 1:3]; ylabel = "crowding / threshold", xticks = ticks,
               title = "Crowding along the course: the worst moment at each point",
               titlealign = :left, titlesize = 13)
    lines!(axB, xk, f.peak_mild; color = Makie.wong_colors()[2], linewidth = 1.5,
           label = @sprintf("discomfort (%.3g runners/m² for %g s)", r.xspec.rho_mild, r.xspec.dt_mild))
    lines!(axB, xk, f.peak_hard; color = Makie.wong_colors()[6], linewidth = 1.5,
           label = @sprintf("danger (%.3g runners/m² for %g s)", r.xspec.rho_hard, r.xspec.dt_hard))
    hlines!(axB, [1.0]; color = :black, linestyle = :dash, linewidth = 1)
    # the start zone, where the danger level is not tested: shaded, and left out of
    # the worst point marked
    x0 = r.xspec.x_start
    x0 > 0 && vspan!(axB, [0.0], [x0 / 1000]; color = (:gray, 0.15))
    Bw, xw = bmax(f), bmax_location(f)
    isnan(xw) || scatter!(axB, [xw / 1000], [Bw]; color = Makie.wong_colors()[6], markersize = 10)
    # in the corner, not at the point, where it would sit on the curve
    text!(axB, 0.01, 0.97;
          text = (isnan(xw) ? "no danger crowding" :
                  @sprintf("worst danger crowding (dot): %.2f × the threshold, at %.2f km",
                           Bw, xw / 1000)) *
                 (x0 > 0 ? @sprintf("; not tested in the first %.0f m (shaded)", x0) : ""),
          space = :relative, align = (:left, :top), color = _MUTED, fontsize = 11)
    axislegend(axB; position = :rt, framevisible = false, labelsize = 11)
    ylims!(axB, 0, max(1.2, 1.08 * max(maximum(f.peak_mild), maximum(f.peak_hard))))

    axW = Axis(fig[4, 1:3]; ylabel = "road width (m)", xticks = ticks,
               xlabel = "distance along the course (km)")
    band!(axW, xk, zeros(length(xk)), f.widths; color = (Makie.wong_colors()[3], 0.25))
    lines!(axW, xk, f.widths; color = Makie.wong_colors()[3], linewidth = 1.5)
    ylims!(axW, 0, 1.2 * maximum(f.widths))
    hidexdecorations!(axB; grid = false)
    linkxaxes!(axB, axW)
    xlims!(axW, 0, Lk)

    # runners on the course over time
    tmin = r.race.times ./ 60
    tend = (total_time(r.race) + 60) / 60
    axT = Axis(fig[5, 1]; xlabel = "minutes after the gun", ylabel = "runners",
               title = "On the course", titlealign = :left, titlesize = 13)
    lines!(axT, tmin, r.race.n_started; color = :gray55, linewidth = 1.5, label = "started")
    lines!(axT, tmin, r.race.n_on_course; color = :black, linewidth = 2, label = "running")
    lines!(axT, tmin, r.race.n_finished; color = Makie.wong_colors()[1], linewidth = 1.5,
           label = "finished")
    for w in 1:K
        vlines!(axT, [dep[w] / 60]; color = cols[w], linewidth = 1.2, linestyle = :dot)
    end
    xlims!(axT, 0, tend)
    axislegend(axT; position = :rc, framevisible = false, labelsize = 10)

    # finish-line arrivals per minute, by wave
    axF = Axis(fig[5, 2]; xlabel = "minutes after the gun", ylabel = "finishers per minute",
               title = "Arrivals at the finish", titlealign = :left, titlesize = 13)
    fin = r.race.finish_time ./ 60
    lo, hi = floor(Int, minimum(fin)), floor(Int, maximum(fin))
    nb = hi - lo + 1
    cnt = zeros(Int, nb, K)
    for i in eachindex(fin)
        cnt[floor(Int, fin[i]) - lo + 1, wave[i]] += 1
    end
    xs = repeat(collect(lo:hi) .+ 0.5, outer = K)
    grp = repeat(1:K, inner = nb)
    barplot!(axF, xs, vec(cnt); stack = grp, color = cols[grp], gap = 0)
    xlims!(axF, 0, tend)
    ylims!(axF, 0, nothing)

    # time lost to crowding, by wave
    # Outliers are not drawn, so the limits follow the whiskers (1.5 × the
    # interquartile range, Makie's default). Each wave's mean is a diamond on its
    # box, and its value is in the wave's tick label, where nothing can cover it.
    lo_w, hi_w = 0.0, 0.0
    means = fill(NaN, K)
    for w in 1:K
        sel = lostv[wave .== w]
        isempty(sel) && continue
        q1, q3 = quantile(sel, (0.25, 0.75))
        lo_w = min(lo_w, max(minimum(sel), q1 - 1.5 * (q3 - q1)))
        hi_w = max(hi_w, min(maximum(sel), q3 + 1.5 * (q3 - q1)))
        means[w] = sum(sel) / length(sel)
    end
    axL = Axis(fig[5, 3]; xlabel = "wave, and its mean (◇)", ylabel = "time lost (s)",
               xticks = (1:K, [isnan(means[w]) ? "$w" : @sprintf("%d\n%.0f s", w, means[w])
                               for w in 1:K]),
               title = "Time lost to crowding", titlealign = :left, titlesize = 13)
    boxplot!(axL, wave, lostv; color = cols[wave], show_outliers = false, whiskerwidth = 0.5)
    scatter!(axL, collect(1:K), means; marker = :diamond, color = :white, strokecolor = :black,
             strokewidth = 1, markersize = 9)
    ylims!(axL, lo_w - 0.04 * (hi_w - lo_w), hi_w + 0.06 * (hi_w - lo_w))

    Legend(fig[6, 1:3], [PolyElement(color = cols[w]) for w in 1:K],
           [@sprintf("wave %d (starts %s)", w, _hms(dep[w])) for w in 1:K];
           orientation = :horizontal, framevisible = false, labelsize = 11,
           tellheight = true, tellwidth = false)
    rowsize!(fig.layout, 3, Relative(0.28))
    rowsize!(fig.layout, 4, Relative(0.10))
    rowgap!(fig.layout, 6)
    return fig
end

"""
    animate_plan(r::PlanReport, path; every = 4, sample_every = 5.0, framerate = 25,
                 figure_kwargs = (;)) -> String

Record the plan's kept race as a video at `path` (`.mp4`, or anything else
Makie's `record` writes), and return `path`.
- **Picture.** Every runner is a dot on the road, coloured by wave. The road is
  drawn at its own width around its elevation, so a climb and a narrowing are
  both visible.
- **Frames.** One frame every `every × sample_every` seconds of race time.

The race is simulated again, this time keeping every runner's position. It is
the same race: the sampling of positions does not enter the integration, and
the finishing times of the new run are checked against the kept race to the
last bit before anything is drawn.

Memory: positions are kept for every runner at every `sample_every`, about
`16 N T / sample_every` bytes for a race of `T` seconds, 230 MB at `N = 10⁴`.
"""
function animate_plan(r::PlanReport, path::AbstractString; every::Integer = 4,
                      sample_every::Real = 5.0, framerate::Integer = 25,
                      figure_kwargs = (;))
    every ≥ 1 || throw(ArgumentError("every must be at least 1, got $every"))
    sample_every > 0 || throw(ArgumentError("sample_every must be positive, got $sample_every"))
    T = total_time(r.race)
    c = r.cfg
    acfg = SimConfig(dt = c.dt, endtime = sample_every * ceil((T + 60) / sample_every),
                     sample_every = Float64(sample_every), finish_margin = c.finish_margin,
                     geometry_resolution = c.geometry_resolution)
    run = simulate(r.law, acfg, r.course, r.population, r.start;
                   reference_net_time = r.free.net_time, track = 1:r.N)
    isequal(run.finish_time, r.race.finish_time) ||
        error("the re-run race differs from the kept one; nothing was drawn")

    N, K, crs = r.N, r.plan.K, r.course
    L = racedistance(crs)
    cols = wave_palette(K)
    dotc = [cols[w] for w in r.start.wave]
    lat = rand(Xoshiro(99), N) .- 0.5                # a fixed place across the road, all race
    cand = collect(range(0.0, L; length = 2001))
    el = [elevation(crs, x) for x in cand]
    wd = [width(crs, x) for x in cand]
    ylo, yhi = minimum(el .- wd ./ 2), maximum(el .+ wd ./ 2)
    pad = 0.08 * (yhi - ylo)

    fig = Figure(; size = (1280, 520), fontsize = 13, figure_kwargs...)
    title = Observable("")
    Label(fig[1, 1], title; fontsize = 15, halign = :left, tellwidth = false)
    ax = Axis(fig[2, 1]; xlabel = "distance along the course (km)",
              ylabel = "elevation (m): the road drawn at its width",
              xticks = _km_ticks(L / 1000), limits = (0, L / 1000, ylo - pad, yhi + pad))
    band!(ax, cand ./ 1000, el .- wd ./ 2, el .+ wd ./ 2; color = (:gray70, 0.45))
    lines!(ax, cand ./ 1000, el .- wd ./ 2; color = (:gray25, 0.8), linewidth = 0.9)
    lines!(ax, cand ./ 1000, el .+ wd ./ 2; color = (:gray25, 0.8), linewidth = 0.9)
    pts = Observable(Point2f[])
    pcol = Observable(similar(dotc, 0))
    scatter!(ax, pts; color = pcol, markersize = N > 5_000 ? 2.0 : 3.0)
    counts = Observable("")
    text!(ax, 0.995, 0.96; text = counts, space = :relative, align = (:right, :top), fontsize = 11)
    Legend(fig[3, 1], [MarkerElement(color = cols[w], marker = :circle, markersize = 9) for w in 1:K],
           ["wave $w" for w in 1:K]; orientation = :horizontal, framevisible = false,
           labelsize = 11, tellheight = true, tellwidth = false)

    P = run.track_pos
    frames = 1:every:size(P, 2)
    record(fig, path, frames; framerate) do j
        on = findall(i -> 0.0 ≤ P[i, j] < L, 1:N)
        pts[] = [Point2f(P[i, j] / 1000, elevation(crs, P[i, j]) + lat[i] * width(crs, P[i, j]))
                 for i in on]
        pcol[] = dotc[on]
        started = count(i -> P[i, j] ≥ 0.0, 1:N)
        done = count(i -> P[i, j] ≥ L, 1:N)
        counts[] = @sprintf("started %d · running %d · finished %d", started, length(on), done)
        title[] = @sprintf("%s, %d runners in %d waves: %s after the gun", crs.name, N, K,
                           _hms(run.times[j]))
    end
    return path
end
