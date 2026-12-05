# The integrator and the published (`Baseline`) speed law.
#
# Published model: Enguiça & Lopes, J. Math. Ind. 13:8 (2023), eqs. (1)-(7).
# Every departure from those equations is marked `DEVIATION:` and justified in
# place.
#
# Layout follows the rest of the package: struct-of-arrays, Float64, and every
# buffer the time loop touches preallocated in `SimWorkspace`. The time loop is
# allocation-free per step; `test/simulate.jl` asserts it with `@allocated`.

# --------------------------------------------------------------------------
# Geometry lookup table
# --------------------------------------------------------------------------

"""
    GeometryTable

Tabulation of the two course quantities the speed law needs — the slope `s(x)`
and the vital-space area `∫_x^{x+d} w` of published eq. (7) — on a uniform grid
of total distance, read back by linear interpolation.

Purely a numerical device: it resolves the *same* geometry more or less
accurately as `SimConfig.geometry_resolution` shrinks, and reproduces it exactly
in the limit. It exists because a `DataInterpolations.CubicSpline` evaluation
costs about 40 ns here, and the speed law needs three of them per runner per
stage; at 2 stages × 20 200 steps × 10 000 runners that alone is ≈ 55 s per
race, several times the cost of everything else in the loop.

# Accuracy

Linear interpolation of a `C²` function on a grid of spacing `h` has error
`≤ h²‖f''‖_∞/8`. The published courses vary on scales of hundreds of metres, so
at the default `h = 1` m the error is of order `10⁻⁶` relative — far below the
±0.12–0.25 m digitisation error of the course fixtures themselves.

On `flat_course` the tabulation is **exact**: `slope ≡ 0` and `area ≡ 40 m²`
are affine on every cell, and the interpolation is written as `a + θ(b-a)`, so
`a == b` returns `a` bit-for-bit. That matters because `D = 15/40 = 0.375` is
exactly the lower knee of published eq. (6); a one-ulp perturbation of the area
would put the runner on the wrong side of a jump of 0.4 in the density weight.
"""
struct GeometryTable
    dx::Float64
    inv_dx::Float64
    slope::Vector{Float64}
    area::Vector{Float64}
end

"""
    GeometryTable(course, m::ModelSpec, cfg::SimConfig)

Tabulate `slope(course, ·)` and `vital_area(course, ·, m.vital_length)` over
`[0, racedistance + finish_margin + vital_length]` at spacing
`cfg.geometry_resolution`.

The table is indexed by *total distance run*, not by wrapped position, so lap
wrapping is baked in once here rather than being re-derived in the hot loop.
"""
function GeometryTable(course::Course, m::ModelSpec, cfg::SimConfig)
    cfg.geometry_resolution > 0 ||
        throw(ArgumentError("geometry_resolution must be positive, got $(cfg.geometry_resolution)"))
    dx = Float64(cfg.geometry_resolution)
    xmax = racedistance(course) + cfg.finish_margin + kernel_reach(m)
    n = ceil(Int, xmax / dx) + 2
    sl = Vector{Float64}(undef, n)
    ar = Vector{Float64}(undef, n)
    @inbounds for k in 1:n
        x = (k - 1) * dx
        sl[k] = slope(course, x)
        ar[k] = vital_area(course, x, kernel_reach(m))
    end
    return GeometryTable(dx, 1 / dx, sl, ar)
end

# Linear interpolation with constant extrapolation at both ends, written so
# that a locally constant table returns its value exactly (see the docstring).
@inline function _lookup(tab::Vector{Float64}, inv_dx::Float64, x::Float64)
    s = x * inv_dx
    @inbounds begin
        s ≤ 0 && return tab[1]
        k = unsafe_trunc(Int, s)          # floor, valid because s > 0
        n = length(tab)
        k ≥ n - 1 && return tab[n]
        a = tab[k + 1]
        b = tab[k + 2]
        return a + (s - k) * (b - a)
    end
end

@inline table_slope(g::GeometryTable, x::Float64) = _lookup(g.slope, g.inv_dx, x)
@inline table_area(g::GeometryTable, x::Float64) = _lookup(g.area, g.inv_dx, x)

# --------------------------------------------------------------------------
# Workspace
# --------------------------------------------------------------------------

"""
    SimWorkspace(m, cfg, course, N)

Every array the time loop touches, allocated once.

Fields the caller may read after a step
- `x`     : positions at the current grid time
- `v1`    : speeds at the current grid time, i.e. `v(tₙ)`
- `rho`   : density weight `ρᵢ` of published eq. (6)
- `dens`  : per-runner density `Dᵢ` of published eq. (7)
- `vG`    : `vᵢᴳ`, mean speed of the `n_slowest` slowest runners in the vital space

Internal
- `xp`    : predictor state of the Heun step
- `v2`    : Heun's second-stage speeds
- `vlag`  : `v(t - δₜ)`, the delay term of published eq. (5)
- `order` : positions sorted ascending, as a permutation of `1:N`
- `xs`    : `x[order]`, gathered so the neighbour sweep reads contiguously
- `vls`   : `vlag[order]`, likewise
- `rls`   : `release[order]`, gathered only by the enriched pass with a kernel
            ramp, and only while some runner is unreleased (see `src/enriched.jl`)
- `evl`   : `exp.(-vls ./ τ_v)`, the enriched weights' slowness factor, gathered
            once per runner instead of computed once per pair
- `sel`   : selection buffer for the `n_slowest` smallest neighbour speeds

# Why the order is kept between steps

`order` is re-established by insertion sort on every right-hand-side evaluation.
That is a full sort — correct whatever state the array is in — but its cost is
`O(N + I)` with `I` the number of inversions, and between two evaluations a
runner moves at most `v·δₜ ≈ 2 m`, so `I` is the number of overtakes in that
window, not `O(N log N)`. The initial order is built once with `sortperm!`,
outside the loop, because at `t = 0` the field is laid out by wave and row and
is genuinely unsorted.
"""
struct SimWorkspace
    N::Int
    x::Vector{Float64}
    xp::Vector{Float64}
    v1::Vector{Float64}
    v2::Vector{Float64}
    vlag::Vector{Float64}
    rho::Vector{Float64}
    dens::Vector{Float64}
    vG::Vector{Float64}
    order::Vector{Int}
    xs::Vector{Float64}
    vls::Vector{Float64}
    rls::Vector{Float64}
    evl::Vector{Float64}
    sel::Vector{Float64}
    # The departures the integrator resolves. `release` is a mutable copy of the
    # assignment's release times, so simulating twice from one StartAssignment
    # gives the same answer twice; `n_behind` counts each wave's runners still
    # short of the line, and `departure` records when each wave actually went.
    release::Vector{Float64}
    n_behind::Vector{Int}
    # Enriched state: the carried free speed, its update, the free speed each
    # runner would hold alone, and the step size psi needs.
    u::Vector{Float64}
    unew::Vector{Float64}
    vfree::Vector{Float64}
    dt::Float64
    cross_time::Vector{Float64}
    departure::Vector{Float64}
    geo::GeometryTable
    # Courses of several laps (§9 of the follow-up paper), read only when
    # `nlaps > 1`: the lap, and the loop sweep's own order of the runners by their
    # position on the road (`porder`, with the sorted positions `ps` and laps
    # `plap`), kept apart from `order`, which sorts by distance run. `loopdiag`
    # accumulates, over a run, the cross-lap share of the density and the tallies
    # of the test of Proposition 3; see `loop_diagnostics`.
    lap_length::Float64
    nlaps::Int
    porder::Vector{Int}
    ps::Vector{Float64}
    plap::Vector{Int}
    loopdiag::Vector{Float64}
end

function SimWorkspace(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer)
    N ≥ 1 || throw(ArgumentError("need at least one runner, got N = $N"))
    # A runner frozen past the finish keeps a stale speed of 0 in `vlag`; if he
    # could still sit inside a racing runner's vital space he would drag that
    # runner's delaying speed to zero. `finish_margin ≥ vital_length` makes that
    # impossible by construction, since density is only ever computed for
    # runners strictly before the finish line.
    _check_continuity(m)
    cfg.finish_margin ≥ kernel_reach(m) ||
        throw(ArgumentError("finish_margin ($(cfg.finish_margin)) must be at least " *
                            "the kernel reach ($(kernel_reach(m))), so that frozen finishers " *
                            "cannot appear in a racing runner's vital space"))
    course.nlaps > 1 && _check_loop_model(m, course)
    n = Int(N)
    z() = zeros(Float64, n)
    return SimWorkspace(n, z(), z(), z(), z(), z(), z(), z(), z(),
                        collect(1:n), z(), z(), z(), z(), z(),
                        z(), Int[],                      # release, n_behind
                        z(), z(), z(), cfg.dt,           # u, unew, vfree, dt
                        Float64[], Float64[],            # cross_time, departure
                        GeometryTable(course, m, cfg),
                        course.lap_length, course.nlaps, # the loop sweep's
                        collect(1:n), z(), zeros(Int, n),
                        zeros(Float64, _LOOPDIAG_LEN))
end

# The loop-aware density is that of the enriched law with its continuous kernel:
# the published law defines no interaction across laps (the original left loop
# races to future work), and the hard-edged kernel's one-way ties have no
# counterpart on a loop.
_check_loop_model(m::ModelSpec{Baseline}, course::Course) =
    throw(ArgumentError("course $(course.name) has $(course.nlaps) laps: the loop-aware " *
                        "density of §9 is the enriched law's, and the published law has none"))
function _check_loop_model(m::ModelSpec{Enriched}, course::Course)
    m.kernel_ramp > 0 ||
        throw(ArgumentError("course $(course.name) has $(course.nlaps) laps: the loop-aware " *
                            "density needs the continuous kernel, kernel_ramp > 0"))
    # The loop sweep's three windows are disjoint only if the kernel's support is
    # shorter than half a lap; see the notes above `_loop_sweep!`.
    m.kernel_ramp + kernel_reach(m) < course.lap_length / 2 ||
        throw(ArgumentError("the kernel's support, $(m.kernel_ramp + kernel_reach(m)) m, " *
                            "must be shorter than half the lap of $(course.name)"))
    return true
end

# --------------------------------------------------------------------------
# Sorting and selection primitives
# --------------------------------------------------------------------------

"""
    _resort!(order, xs, x)

Re-establish `order` as the ascending-by-position permutation of `x`, and leave
`xs[k] == x[order[k]]`.

Straight insertion sort on the pair `(xs, order)`. Correct for any starting
permutation — it is a complete sort, not an update — and `O(N + I)` where `I`
is the number of inversions of the incoming `order`. Stable, so runners at
exactly equal positions keep their previous relative order.
"""
@inline function _resort!(order::Vector{Int}, xs::Vector{Float64}, x::Vector{Float64})
    n = length(order)
    @inbounds for k in 1:n
        xs[k] = x[order[k]]
    end
    @inbounds for k in 2:n
        xk = xs[k]
        ok = order[k]
        j = k - 1
        while j ≥ 1 && xs[j] > xk
            xs[j + 1] = xs[j]
            order[j + 1] = order[j]
            j -= 1
        end
        xs[j + 1] = xk
        order[j + 1] = ok
    end
    return nothing
end

"""
    _mean_n_smallest(v, lo, hi, n, buf)

Mean of the `min(n, hi-lo+1)` smallest entries of `v[lo:hi]`, using `buf[1:n]`
as scratch. Allocation-free; `buf` must have length at least `n`.

Equivalent to `mean(partialsort(v[lo:hi], 1:n))` and cross-checked against it in
`test/simulate.jl` on random inputs. Implemented as a scan that keeps the `n`
smallest seen so far in sorted order: one comparison per element rejects the
common case, and no copy of the window is made. Measured at 113 ns against
494 ns for `partialsort!` plus the copy, on a 40-element window with `n = 5`;
that difference is ≈ 9 s per race at N = 10 000, so it is worth the 15 lines.
"""
@inline function _mean_n_smallest(v::Vector{Float64}, lo::Int, hi::Int, n::Int,
                                  buf::Vector{Float64})
    cnt = 0
    @inbounds for q in lo:hi
        y = v[q]
        if cnt < n
            j = cnt
            while j ≥ 1 && buf[j] > y
                buf[j + 1] = buf[j]
                j -= 1
            end
            buf[j + 1] = y
            cnt += 1
        elseif y < buf[n]
            j = n - 1
            while j ≥ 1 && buf[j] > y
                buf[j + 1] = buf[j]
                j -= 1
            end
            buf[j + 1] = y
        end
    end
    cnt == 0 && return 0.0
    s = 0.0
    @inbounds for q in 1:cnt
        s += buf[q]
    end
    return s / cnt
end

# --------------------------------------------------------------------------
# Density pass (published eqs. 5-7)
# --------------------------------------------------------------------------

"""
    _density_pass!(ws, m, x, vlag, finishline)

Fill `ws.dens`, `ws.rho` and `ws.vG` for the state `x` with delay speeds `vlag`.
Returns `(maxD, n_empty, n_congested, n_oncourse)`.

For every runner `i` with `0 ≤ xᵢ < L`:

- `Dᵢ = #{j ≠ i : xᵢ ≤ x_j ≤ xᵢ + d} / ∫_{xᵢ}^{xᵢ+d} w`  (published eq. 7)
- `ρᵢ = congestion_weight(m, Dᵢ)`                           (published eq. 6)
- `vᵢᴳ` = mean of the `m.n_slowest` smallest `vlag` among those neighbours.

Computed by a two-pointer sweep over the position-sorted field, so the whole
pass is `O(N)` plus the cost of the selections, which are only performed for
runners with `ρᵢ > 0`.

DEVIATION (reading of eq. 7): the count **excludes the runner himself**, though
`xᵢ ≤ xᵢ ≤ xᵢ+d` makes eq. (7) literally include him. Three reasons. (i) §2.2
states the trigger as "at least `1.5w` runners in the vital space", which on the
10 m flat course is 15 *other* runners, and `15/40 = 0.375` is exactly the knee
of eq. (6); including the runner would move the trigger to 14 others. (ii) `vᵢᴳ`
is "the average speed of the 5 slowest of `Gᵢ`", the *delaying* runners, which
cannot sensibly include the delayed runner. (iii) Both published implementations
(the C++ that produced the tables and the superseded Julia notebook) trigger on
15 runners ahead. The alternative reading shifts every `D` up by `1/40 = 0.025`
and every `ρ` on the ramp up by `0.04`.

DEVIATION (ties): neighbours are taken as the runners *after* `i` in the sorted
order, so two runners at bit-identical positions each see the other only if the
other sorts later. Positions coincide exactly only for runners in the same
starting row, who are all at `x < 0` and carry no density.

DEVIATION (diagnostic switch): `window = Val(:positional)` restores the
superseded implementations' rule — average over the next `⌊ρ_hi·area⌋` runners in
sorted order *whatever their distance*, rather than over the vital space. It
exists only so that the gap between this implementation and the published tables
can be attributed; the paper's rule, `Val(:vital_space)`, is the default and the
only one `Baseline` should be run with.
"""
function _density_pass!(ws::SimWorkspace, m::ModelSpec{Baseline},
                        x::Vector{Float64}, vlag::Vector{Float64},
                        finishline::Float64, window::Val{W} = Val(:vital_space)) where {W}
    N = ws.N
    order = ws.order
    xs = ws.xs
    vls = ws.vls
    _resort!(order, xs, x)
    @inbounds for k in 1:N
        vls[k] = vlag[order[k]]
    end

    fill!(ws.dens, 0.0)
    fill!(ws.rho, 0.0)
    fill!(ws.vG, 0.0)

    d = m.vital_length
    nslow = m.n_slowest
    geo = ws.geo
    sel = ws.sel

    maxD = 0.0
    n_empty = 0
    n_congested = 0
    n_oncourse = 0
    hi = 1
    @inbounds for k in 1:N
        xi = xs[k]
        # Before the start line there is no density (eq. 2 gives v₀ there), and
        # past the finish line the runner has completed the course.
        (xi < 0.0 || xi ≥ finishline) && continue
        n_oncourse += 1
        hi < k && (hi = k)
        lim = xi + d
        while hi < N && xs[hi + 1] ≤ lim
            hi += 1
        end
        cnt = hi - k
        if cnt == 0
            n_empty += 1
            continue
        end
        i = order[k]
        area = table_area(geo, xi)
        D = cnt / area
        ws.dens[i] = D
        D > maxD && (maxD = D)
        ρ = congestion_weight(m, D)
        ρ == 0.0 && continue
        n_congested += 1
        ws.rho[i] = ρ
        last = if W === :positional
            min(N, k + floor(Int, m.rho_hi * area))
        else
            hi
        end
        ws.vG[i] = _mean_n_smallest(vls, k + 1, last, nslow, sel)
    end
    return maxD, n_empty, n_congested, n_oncourse
end

# --------------------------------------------------------------------------
# The speed law (published eqs. 2-5)
# --------------------------------------------------------------------------

"""
    _speeds!(v, ws, m, pop, start, t, x, vlag, finishline, freeze, density)

Evaluate published eq. (2) into `v` for state `x` at time `t`:

    vᵢ(t) = 0                                       if t < d̄ᵢ^w
          = min(v̄ᵢ, v̄₀^{wᵢ})                        if t ≥ d̄ᵢ^w and xᵢ < 0   (eq. 3)
          = (1-ρᵢ)·vᵢᴾ(xᵢ) + ρᵢ·vᵢˡ(t,x)             otherwise

with `vᵢᴾ(x) = v̄ᵢ + mᵢ s(x)` (eq. 4) and `vᵢˡ = min(vᵢ(t-δₜ), vᵢᴳ)` (eq. 5).

`density = false` forces `ρ ≡ 0`, which is the published "same race without the
density delay factor" used as the reference for time lost per runner. It also
makes the `N` equations independent, so the neighbour sweep is skipped entirely.

DEVIATION (freeze): a runner is stopped once `xᵢ ≥ L + finish_margin`. The paper
integrates to a fixed end time with no such rule, but finishers must stop
contributing to the density of runners still on course. `finish_margin ≥ d`
(checked in the workspace constructor) guarantees the frozen runners are out of
every racing runner's vital space, so the rule cannot change any modelled speed
— it only bounds the state.
"""
function _speeds!(v::Vector{Float64}, ws::SimWorkspace, m::ModelSpec{Baseline},
                  pop::Population, start::StartAssignment,
                  t::Float64, x::Vector{Float64}, vlag::Vector{Float64},
                  finishline::Float64, freeze::Float64, density::Bool,
                  window::Val)
    stats = if density
        _density_pass!(ws, m, x, vlag, finishline, window)
    else
        (0.0, 0, 0, 0)
    end

    geo = ws.geo
    rho = ws.rho
    vG = ws.vG
    vbar = pop.baseline_speed
    mslope = pop.slope_up_lin
    rel = ws.release
    wms = start.max_start_speed

    @inbounds for i in 1:ws.N
        xi = x[i]
        if t < rel[i] || xi ≥ freeze
            v[i] = 0.0
        elseif xi < 0.0
            v[i] = min(vbar[i], wms[i])
        else
            vP = vbar[i] + mslope[i] * table_slope(geo, xi)
            if density
                ρ = rho[i]
                if ρ == 0.0
                    v[i] = vP
                else
                    vl = min(vlag[i], vG[i])
                    v[i] = (1.0 - ρ) * vP + ρ * vl
                end
            else
                v[i] = vP
            end
        end
    end
    return stats
end

# --------------------------------------------------------------------------
# Result container
# --------------------------------------------------------------------------

"""
    RaceRun

Everything one integration produces. Per-sample series are recorded on the
`SimConfig.sample_every` grid; per-runner times are resolved at the integrator
step and linearly interpolated inside it, so they are not quantised to the
sample grid.

Per sample (length `nsamples(cfg)`)
- `times`             : the sample times `j·Δ`, `j = 0, 1, …`
- `max_density`       : `maxᵢ Dᵢ(t)`, the largest per-runner density at that sample
- `n_empty_vital`     : how many runners on course have nobody in their vital space
- `n_congested`       : how many have `ρᵢ > 0`
- `n_on_course`       : how many are between the start and finish lines
- `n_started`, `n_finished`
- `lost_time_partial` : running sum of `net - net_reference` over finishers
- `span_partial`      : the latest finish time so far

Per runner (length `N`)
- `start_time`, `finish_time` : when `x` crosses `0` and `racedistance`, `NaN` if never
- `net_time`                  : `finish_time - start_time`, the official time

Tracked trajectories (`length(track) × nsamples`)
- `track_pos`, `track_speed`

Bookkeeping: `nsteps`, `wall_time` (seconds), `n_unfinished`.
"""
struct RaceRun
    times::Vector{Float64}
    max_density::Vector{Float64}
    n_empty_vital::Vector{Int}
    n_congested::Vector{Int}
    n_on_course::Vector{Int}
    n_started::Vector{Int}
    n_finished::Vector{Int}
    lost_time_partial::Vector{Float64}
    span_partial::Vector{Float64}

    start_time::Vector{Float64}
    finish_time::Vector{Float64}
    net_time::Vector{Float64}

    track::Vector{Int}
    track_pos::Matrix{Float64}
    track_speed::Matrix{Float64}

    nsteps::Int
    wall_time::Float64
    n_unfinished::Int
    # When each wave actually departed. Wave 1 is 0; every later entry is the
    # moment its predecessor finished crossing the line plus that gap, which is
    # an OUTPUT of the race under the paper's definition of g. Empty for a
    # fully scheduled assignment, whose departures were inputs.
    wave_departure::Vector{Float64}
end

"""
    total_time(run::RaceRun)

Total time of the race: the absolute time at which the last runner crosses the
finish line. `NaN` if anybody failed to finish inside `SimConfig.endtime`.
"""
function total_time(run::RaceRun)
    run.n_unfinished > 0 && return NaN
    return maximum(run.finish_time)
end

"""
    time_lost_per_runner(race::RaceRun, reference::RaceRun)

Mean over runners of `|net_race - net_reference|`, in seconds: the published
"time lost per runner", the `tlpr` column of Tables 2-9.

Both runs must have the same field and the same start assignment; only the
density coupling differs. The absolute value reproduces the published
post-processing (an `ℓ¹` norm divided by `N`); with `Baseline` the difference is
non-negative anyway, since removing the density term can only make a runner
faster.
"""
function time_lost_per_runner(race::RaceRun, reference::RaceRun)
    n = length(race.net_time)
    n == length(reference.net_time) ||
        throw(ArgumentError("race and reference have different field sizes"))
    s = 0.0
    @inbounds for i in 1:n
        s += abs(race.net_time[i] - reference.net_time[i])
    end
    return s / n
end

# --------------------------------------------------------------------------
# The integrator
# --------------------------------------------------------------------------

# Schedule every wave whose predecessor has finished crossing the start line.
#
# Called once per step, AFTER every crossing in that step has been resolved. It
# cannot be called from inside the crossing loop: that loop runs in index order,
# not time order, so the runner who takes `n_behind` to zero need not be the
# last of their wave to cross within the step, and scheduling on their crossing
# time would put the next wave out by up to one step.
#
# Cheap when there is nothing to do: the loop over waves is K long and exits on
# the first wave still holding runners behind the line. A wave is scheduled
# exactly once, which `isnan(ws.departure[w])` records.
@inline function _release_cleared!(ws::SimWorkspace, start::StartAssignment, K::Int)
    @inbounds for w in 1:(K - 1)
        isnan(ws.departure[w]) && break          # wave w has not departed yet
        ws.n_behind[w] == 0 || break             # wave w is still crossing
        isnan(ws.departure[w + 1]) || continue   # already scheduled
        d = ws.cross_time[w] + start.gap[w]
        ws.departure[w + 1] = d
        for i in eachindex(ws.release)
            start.wave[i] == w + 1 && (ws.release[i] = d + start.row_offset[i])
        end
    end
    return nothing
end

function _integrate!(ws::SimWorkspace, m::ModelSpec, cfg::SimConfig,
                     pop::Population, start::StartAssignment,
                     finishline::Float64, nsteps::Int, nsamp::Int,
                     density::Bool, window::Val,
                     ref_net::Vector{Float64},
                     state::Vector{Int8},
                     start_time::Vector{Float64}, finish_time::Vector{Float64},
                     times::Vector{Float64}, max_density::Vector{Float64},
                     n_empty_vital::Vector{Int}, n_congested::Vector{Int},
                     n_on_course::Vector{Int}, n_started::Vector{Int},
                     n_finished::Vector{Int}, lost_time_partial::Vector{Float64},
                     span_partial::Vector{Float64},
                     track::Vector{Int}, track_pos::Matrix{Float64},
                     track_speed::Matrix{Float64},
                     xf::Union{Nothing,CrossingField})
    h = cfg.dt
    Δ = cfg.sample_every
    freeze = finishline + cfg.finish_margin
    N = ws.N
    x = ws.x
    xp = ws.xp
    v1 = ws.v1
    v2 = ws.v2
    vlag = ws.vlag
    have_ref = length(ref_net) == N

    # --- departure state --------------------------------------------------
    # `ws.release` is a copy, so simulating twice from one StartAssignment gives
    # the same answer twice. When the assignment is already scheduled there is
    # nothing to resolve and the loop below never touches any of this.
    copyto!(ws.release, start.release_time)
    online = !scheduled(start)
    # Zero-length when the schedule was an input: an empty `wave_departure` on
    # the run is what tells the metric to read the departures off the
    # assignment instead.
    K = online ? length(start.gap) + 1 : 0
    resize!(ws.n_behind, K)
    resize!(ws.cross_time, K)
    resize!(ws.departure, K)
    fill!(ws.n_behind, 0)
    fill!(ws.cross_time, 0.0)
    fill!(ws.departure, NaN)
    if online
        ws.departure[1] = 0.0
        # EVERY runner starts in state 0, including the front row, which begins
        # exactly ON the line at x = 0 and still has to cross it. Counting only
        # those behind the line would let the decrement in the loop run negative
        # and release the next wave early.
        @inbounds for i in 1:N
            ws.n_behind[start.wave[i]] += 1
        end
    end

    nstart = 0
    nfin = 0
    lost = 0.0
    span = 0.0

    # --- sample j = 0, at t = 0 exactly -----------------------------------
    maxD, nempty, ncong, nonc = _speeds!(v1, ws, m, pop, start, 0.0, x, vlag,
                                         finishline, freeze, density, window)
    j = 0
    @inbounds begin
        times[1] = 0.0
        max_density[1] = maxD
        n_empty_vital[1] = nempty
        n_congested[1] = ncong
        n_on_course[1] = nonc
        n_started[1] = 0
        n_finished[1] = 0
        lost_time_partial[1] = 0.0
        span_partial[1] = 0.0
        for q in eachindex(track)
            track_pos[q, 1] = x[track[q]]
            track_speed[q, 1] = v1[track[q]]
        end
    end

    for n in 0:(nsteps - 1)
        tn = n * h
        tnp = tn + h

        # Heun (explicit trapezoid). Stage 1 is the speed AT the grid time tₙ,
        # so it is what the observer reports and what the next evaluation uses
        # as the delay term: every right-hand side at time τ sees v(τ - δₜ),
        # exactly as published eq. (5) asks.
        if n > 0
            maxD, nempty, ncong, nonc = _speeds!(v1, ws, m, pop, start, tn, x, vlag,
                                                 finishline, freeze, density, window)
        end
        @inbounds for i in 1:N
            xp[i] = x[i] + h * v1[i]
        end
        _speeds!(v2, ws, m, pop, start, tnp, xp, v1, finishline, freeze, density, window)

        # --- crossings, resolved inside the step ---------------------------
        @inbounds for i in 1:N
            xi = x[i]
            xnew = xi + 0.5 * h * (v1[i] + v2[i])
            xp[i] = xnew                       # reuse xp as the new state
            # Every candidate location this runner passed during the step, at the
            # time it passed, by the same in-step interpolation the start and
            # finish lines already use -- so a crossing time never depends on the
            # diagnostic sampling rate.
            xf === nothing || sweep_crossings!(xf, xi, xnew, tn, h)
            st = state[i]
            if st == Int8(0)
                if xnew > 0.0
                    dx = xnew - xi
                    tc = dx > 0.0 ? tn + h * (0.0 - xi) / dx : tn
                    start_time[i] = tc
                    state[i] = Int8(1)
                    nstart += 1
                    # The paper times the next wave from the moment THIS
                    # wave finishes crossing, so a crossing can release a wave.
                    if online
                        w = start.wave[i]
                        ws.n_behind[w] -= 1
                        tc > ws.cross_time[w] && (ws.cross_time[w] = tc)
                    end
                end
            elseif st == Int8(1)
                if xnew ≥ finishline
                    dx = xnew - xi
                    tc = dx > 0.0 ? tn + h * (finishline - xi) / dx : tn
                    finish_time[i] = tc
                    state[i] = Int8(2)
                    nfin += 1
                    tc > span && (span = tc)
                    if have_ref
                        lost += abs((tc - start_time[i]) - ref_net[i])
                    end
                end
            end
        end
        # The time-ordered recorder evaluates the step's windows now that it holds
        # every crossing of the step; a no-op under the default recorder.
        xf === nothing || flush_crossings!(xf)
        # Every crossing in this step is now resolved, so a wave that finished
        # crossing during it can release its successor -- timed on the LAST
        # crossing of that wave, not on whichever one zeroed the counter.
        online && _release_cleared!(ws, start, K)

        # Momentum is step-level, not stage-level: _speeds! runs twice per Heun
        # step and must not advance it, or pace would relax twice per step. A
        # no-op under Baseline.
        advance_state!(ws, m, pop, xp, v2, h, finishline)

        # --- observer: every sample time in (tₙ, tₙ₊₁] ---------------------
        # Emitted before `x` is advanced, so the interpolation has both ends of
        # the step: `x` still holds the state at tₙ and `xp` the state at tₙ₊₁.
        # `times[j+1] == j·Δ` is exactly the time θ targets — the off-by-one the
        # superseded observer had (it labelled the state at j·Δ as (j+1)·Δ).
        @inbounds while j + 1 ≤ nsamp - 1 && (j + 1) * Δ ≤ tnp + 1e-9
            j += 1
            tj = j * Δ
            θ = (tj - tn) / h
            θ < 0.0 && (θ = 0.0)
            θ > 1.0 && (θ = 1.0)
            times[j + 1] = tj
            max_density[j + 1] = maxD
            n_empty_vital[j + 1] = nempty
            n_congested[j + 1] = ncong
            n_on_course[j + 1] = nonc
            n_started[j + 1] = nstart
            n_finished[j + 1] = nfin
            lost_time_partial[j + 1] = lost
            span_partial[j + 1] = span
            for q in eachindex(track)
                i = track[q]
                track_pos[q, j + 1] = x[i] + θ * (xp[i] - x[i])
                track_speed[q, j + 1] = v1[i] + θ * (v2[i] - v1[i])
            end
        end

        @inbounds for i in 1:N
            x[i] = xp[i]
            vlag[i] = v1[i]
        end
        j ≥ nsamp - 1 && nfin == N && break

        # Once every runner is frozen past the finish the state is a fixed point:
        # every speed is 0 (xᵢ ≥ freeze), so positions never change again, and
        # with every runner past the finish line the density pass has no subject.
        # Every remaining sample is then the current state, so it is written here
        # rather than stepped to `endtime`. Stage 1 is evaluated once, at that
        # state, so the counters are the ones the loop would have recorded; the
        # outputs are bit-identical to running on. Only the momentum state `u`,
        # which no output reads, stops relaxing at the exit instead of at `endtime`.
        if nfin == N && _all_frozen(x, freeze)
            maxD, nempty, ncong, nonc = _speeds!(v1, ws, m, pop, start, tnp, x, vlag,
                                                 finishline, freeze, density, window)
            @inbounds while j < nsamp - 1
                j += 1
                times[j + 1] = j * Δ
                max_density[j + 1] = maxD
                n_empty_vital[j + 1] = nempty
                n_congested[j + 1] = ncong
                n_on_course[j + 1] = nonc
                n_started[j + 1] = nstart
                n_finished[j + 1] = nfin
                lost_time_partial[j + 1] = lost
                span_partial[j + 1] = span
                for q in eachindex(track)
                    i = track[q]
                    track_pos[q, j + 1] = x[i]
                    track_speed[q, j + 1] = v1[i]
                end
            end
            break
        end
    end
    return nstart, nfin
end

@inline function _all_frozen(x::Vector{Float64}, freeze::Float64)
    @inbounds for xi in x
        xi < freeze && return false
    end
    return true
end

"""
    simulate(m::ModelSpec{Baseline}, cfg, course, pop, start; kwargs...)

Integrate published eq. (1) for the field `pop` released by `start` on `course`.

Keyword arguments
- `density = true`           : include the density coupling. `false` runs the
                               published density-free reference race.
- `reference_net_time = Float64[]` : the reference run's `net_time`, so that the
                               running partial value of the time lost can be
                               accumulated as runners finish.
- `track = Int[]`            : runner indices whose trajectories are recorded.
- `workspace = nothing`      : reuse a `SimWorkspace` across runs.
- `delaying_window = :vital_space` : which runners the delaying speed `vᵢᴳ`
                               averages over. `:vital_space` is the paper;
                               `:positional` is the superseded rule (the next
                               `⌊ρ_hi·area⌋` runners by position, however far
                               ahead) and exists only as a diagnostic.

# Integrator

Heun (explicit trapezoid), second order, fixed step `cfg.dt`.

**Recorded discrepancy, not a choice made here:** the published paper (its §2)
says it integrates with a 2nd-order Adams–Bashforth–Moulton method, and the
published C++ does use `odeint`'s `adams_bashforth_moulton<2>`; the superseded
Julia notebook used Heun. Both are second order. Heun is used here, and
the choice of integrator is the authors'.

# The delay term

Published eq. (5) evaluates `vᵢ(t - δₜ)`. Here `δₜ` is the integrator step, and
the right-hand side at time `τ` is given the speeds computed at `τ - h`:
stage 1 of step `n` (at `tₙ`) sees `v(tₙ₋₁)`, and stage 2 (at `tₙ₊₁`) sees the
stage-1 speeds `v(tₙ)`. `vlag` is initialised to zero, which is immaterial:
at `t = 0` every runner is either unreleased or behind the start line, where
eq. (2) does not consult the delay term.

The superseded implementations instead fed each stage whatever the *previous*
right-hand-side evaluation left behind, which gives stage 1 a lag of zero and
stage 2 a lag of `δₜ`. The version here applies the same lag `δₜ` at every
evaluation.

# Correctness

Provably correct, given the above readings, for: the branch structure of
eq. (2); the neighbour set (a two-pointer sweep over a sorted array returns
exactly `{j : xᵢ < x_j ≤ xᵢ + d}`); the selection of the `n_slowest` smallest;
and the observer times (`times[j+1] == j·Δ` is the time the interpolation
targets, asserted in the tests). Verified by test, not by proof: the tabulated
geometry is exact on `flat_course`, and the whole time loop allocates nothing.
"""
function simulate(m::ModelSpec, cfg::SimConfig, course::Course,
                  pop::Population, start::StartAssignment;
                  density::Bool = true,
                  delaying_window::Symbol = :vital_space,
                  reference_net_time::AbstractVector{<:Real} = Float64[],
                  track::AbstractVector{<:Integer} = Int[],
                  workspace::Union{Nothing,SimWorkspace} = nothing,
                  crossings::Union{Nothing,CrossingField} = nothing)
    N = pop.N
    length(start) == N ||
        throw(ArgumentError("start assignment covers $(length(start)) runners, population has $N"))
    isempty(reference_net_time) || length(reference_net_time) == N ||
        throw(ArgumentError("reference_net_time must have length $N, got $(length(reference_net_time))"))
    trk = collect(Int, track)
    all(i -> 1 ≤ i ≤ N, trk) || throw(ArgumentError("track indices must lie in 1:$N"))
    delaying_window in (:vital_space, :positional) ||
        throw(ArgumentError("delaying_window must be :vital_space (the paper) or " *
                            ":positional (the superseded rule), got $(repr(delaying_window))"))
    window = delaying_window === :vital_space ? Val(:vital_space) : Val(:positional)

    _check_continuity(m)              # a supplied workspace was checked against its own m
    ws = workspace === nothing ? SimWorkspace(m, cfg, course, N) : workspace
    ws.N == N || throw(ArgumentError("workspace is sized for $(ws.N) runners, population has $N"))

    copyto!(ws.x, start.start_pos)
    fill!(ws.v1, 0.0)
    fill!(ws.v2, 0.0)
    fill!(ws.vlag, 0.0)
    fill!(ws.rho, 0.0)
    fill!(ws.dens, 0.0)
    fill!(ws.vG, 0.0)
    # The carried pace starts every run where a new workspace starts it, so a
    # reused workspace cannot hand on the previous run's state; under the line
    # start the pace starts at each runner's start speed instead.
    fill!(ws.u, 0.0)
    fill!(ws.unew, 0.0)
    fill!(ws.vfree, 0.0)
    _init_pace!(ws, m, pop, start)
    sortperm!(ws.order, ws.x)          # once, outside the loop; see SimWorkspace

    nsamp = nsamples(cfg)
    nsteps = max(1, ceil(Int, cfg.endtime / cfg.dt - 1e-9))
    finishline = racedistance(course)
    if ws.nlaps > 1 || course.nlaps > 1
        (course.lap_length == ws.lap_length && course.nlaps == ws.nlaps) ||
            throw(ArgumentError("the workspace was built for a course of $(ws.nlaps) laps of " *
                                "$(ws.lap_length) m, not for $(course.name)"))
        _check_loop_model(m, course)
        _init_loop_order!(ws, finishline)
    end

    times = zeros(Float64, nsamp)
    max_density = zeros(Float64, nsamp)
    n_empty_vital = zeros(Int, nsamp)
    n_congested = zeros(Int, nsamp)
    n_on_course = zeros(Int, nsamp)
    n_started = zeros(Int, nsamp)
    n_finished = zeros(Int, nsamp)
    lost_time_partial = zeros(Float64, nsamp)
    span_partial = zeros(Float64, nsamp)

    state = zeros(Int8, N)
    start_time = fill(NaN, N)
    finish_time = fill(NaN, N)
    track_pos = zeros(Float64, length(trk), nsamp)
    track_speed = zeros(Float64, length(trk), nsamp)
    ref_net = collect(Float64, reference_net_time)

    t0 = time_ns()
    _, nfin = _integrate!(ws, m, cfg, pop, start, finishline, nsteps, nsamp, density,
                          window, ref_net, state, start_time, finish_time,
                          times, max_density, n_empty_vital, n_congested,
                          n_on_course, n_started, n_finished,
                          lost_time_partial, span_partial,
                          trk, track_pos, track_speed, crossings)
    wall = (time_ns() - t0) / 1e9

    net = finish_time .- start_time
    return RaceRun(times, max_density, n_empty_vital, n_congested, n_on_course,
                   n_started, n_finished, lost_time_partial, span_partial,
                   start_time, finish_time, net,
                   trk, track_pos, track_speed,
                   nsteps, wall, N - nfin, copy(ws.departure))
end


"""
    reference_run(m, cfg, course, pop, start; kwargs...)

The published "same race without the density delay factor": identical field,
identical start assignment, `ρᵢ ≡ 0`. This is the baseline against which time
lost per runner is measured.

With `ρ ≡ 0` the `N` equations are independent scalar ODEs — no neighbour
search, no sorting — which is the fully decoupled limit,
so the wall time of this run is also the measurement of
how cheap a fully decoupled race is.

Note that the start-line speed cap of eq. (3) is *kept*: it is a branch of
eq. (2) about the start, not a density effect. It cannot change any runner's
official time (net of the start-line crossing) in this run, because after
crossing the line the runner's speed is `vᵢᴾ` regardless; it only shifts when he
crosses. The superseded notebook dropped the cap in its reference run.
"""
reference_run(m::ModelSpec, cfg::SimConfig, course::Course, pop::Population,
              start::StartAssignment; kwargs...) =
    simulate(m, cfg, course, pop, start; density = false, kwargs...)

# --------------------------------------------------------------------------
# Published-scenario start assignment
# --------------------------------------------------------------------------

"""
    mixture_start(rng, pop, mixture, wdt, wms, course; row_spacing = 0.5,
                  reaction_time = 0.4)

Build the `StartAssignment` of a published Tables 2–9 scenario.

- `mixture[w, g]` : how many runners of **ability group** `g` start in wave `w`,
  the published "mixture" column. Column sums define the ability groups: group
  `g` is the `sum(mixture[:, g])` next-fastest runners of the field.
- `wdt[w]`        : wave departure time in seconds (`wdt[1] == 0`).
- `wms[w]`        : maximum speed of that wave's runners before the start line.

Runners are placed in rows of `⌊w(0)⌋` people spaced `row_spacing` apart and row
`r` is released `r · reaction_time` after its wave's departure, as in
[`assign_start`](@ref). Membership of a wave is shuffled before rows are filled,
so ability and row depth are independent within a wave — the published code does
the same, and it matters: the wave's start-line crossing span is set by whoever
lands in the deepest rows.

`wdt` should be derived from the published `gap`, not read off the `wdt` column:
two rows of published Table 6 carry the next gap's departure times (see
`data/published_tables/README.md`).
"""
function mixture_start(rng::AbstractRNG, pop::Population,
                       mixture::AbstractMatrix{<:Integer},
                       wdt::AbstractVector{<:Real}, wms::AbstractVector{<:Real},
                       course::Course;
                       row_spacing::Real = 0.5, reaction_time::Real = 0.4)
    K, G = size(mixture)
    all(≥(0), mixture) || throw(ArgumentError("mixture entries must be non-negative"))
    sum(mixture) == pop.N ||
        throw(ArgumentError("mixture totals $(sum(mixture)) runners, population has $(pop.N)"))
    length(wdt) == K || throw(ArgumentError("expected $K departure times, got $(length(wdt))"))
    length(wms) == K || throw(ArgumentError("expected $K wave max speeds, got $(length(wms))"))
    wdt[1] == 0 || throw(ArgumentError("wave 1 must depart at t = 0, got $(wdt[1])"))
    issorted(wdt) || throw(ArgumentError("departure times must be non-decreasing, got $wdt"))

    N = pop.N
    # Ability groups: fastest first, cut at the column sums of the mixture.
    rank = sortperm(pop.baseline_speed; rev = true)
    group_members = Vector{Vector{Int}}(undef, G)
    lo = 1
    for g in 1:G
        sz = sum(@view mixture[:, g])
        group_members[g] = shuffle(rng, rank[lo:(lo + sz - 1)])
        lo += sz
    end

    wave = Vector{Int}(undef, N)
    members = [Int[] for _ in 1:K]
    cursor = ones(Int, G)
    for w in 1:K, g in 1:G
        take = mixture[w, g]
        take == 0 && continue
        for q in 0:(take - 1)
            i = group_members[g][cursor[g] + q]
            wave[i] = w
            push!(members[w], i)
        end
        cursor[g] += take
    end

    start_pos = Vector{Float64}(undef, N)
    release_time = Vector{Float64}(undef, N)
    max_start_speed = Vector{Float64}(undef, N)
    per_row = max(1, floor(Int, width(course, 0.0)))
    for w in 1:K
        shuffle!(rng, members[w])
        for (k, i) in pairs(members[w])
            row = (k - 1) ÷ per_row
            start_pos[i] = -row * row_spacing
            release_time[i] = wdt[w] + row * reaction_time
            max_start_speed[i] = wms[w]
        end
    end
    return StartAssignment(wave, start_pos, release_time, max_start_speed)
end

mixture_start(pop::Population, mixture::AbstractMatrix{<:Integer},
              wdt::AbstractVector{<:Real}, wms::AbstractVector{<:Real},
              course::Course; kwargs...) =
    mixture_start(Random.default_rng(), pop, mixture, wdt, wms, course; kwargs...)

# A run with no resolved departures: built by hand in a test, or produced from a
# fully scheduled assignment where the departures were inputs rather than
# outputs. Keeps every existing eighteen-argument call site working.
RaceRun(times, max_density, n_empty_vital, n_congested, n_on_course, n_started,
        n_finished, lost_time_partial, span_partial, start_time, finish_time,
        net_time, track, track_pos, track_speed, nsteps, wall_time, n_unfinished) =
    RaceRun(times, max_density, n_empty_vital, n_congested, n_on_course, n_started,
            n_finished, lost_time_partial, span_partial, start_time, finish_time,
            net_time, track, track_pos, track_speed, nsteps, wall_time,
            n_unfinished, Float64[])

Base.show(io::IO, r::RaceRun) = print(io, "RaceRun(N=", length(r.net_time),
    ", steps=", r.nsteps, ", ", round(r.wall_time; digits = 2), " s",
    r.n_unfinished > 0 ? ", $(r.n_unfinished) unfinished" : "", ")")
