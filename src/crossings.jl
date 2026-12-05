# §5 of the follow-up paper: congestion as a CROSSING COUNT, not a density field.
#
# A location is congested at a level when some window of length Δt_level sees at
# least n_level(x) runners cross it:
#
#     n_level(x) = ⌈ ρ_crit^level · w(x) · v̄ · Δt_min^level ⌉,
#
# which converts the already-calibrated density thresholds into counts through
# flow = density × width × speed.
#
# WHY THIS IS A DIFFERENT TEST, not a reparameterisation of the old one. The
# superseded criterion asked whether ρ stayed above a threshold for at least
# Δt — a run-length property of a sampled field. This one asks whether any
# window of length Δt contains enough crossings. The two disagree in both
# directions: a brief, very dense burst passes this test and failed that one; a
# long, mild plateau fails this and passed that. Results from the two are not
# comparable and nothing here tries to reconcile them.
#
# WHY IT IS ALSO MUCH CHEAPER. The field stored ρ on a 2500 × 3001 spacetime
# grid, 60 MB per race, and the kernel had to be evaluated for every runner at
# every sample. Crossing times already exist in the trajectory: the integrator
# resolves them by the same linear interpolation it already uses for the start
# and finish lines. What is kept per candidate is a short window buffer and one
# running peak, about 1 MB for a whole 10 km course.

"""
    CrossingSpec

The congestion criterion: two levels, each a (density anchor, window) pair, plus
the reference speed that converts density to flow.

- `spacing`  : distance between candidate locations (m). **Must not exceed half
  the vital-space length** — `d/2` — so that no pinch point of the model's own
  characteristic scale can fall entirely between two candidates. The constructor
  cannot check this alone (it does not see the `ModelSpec`); [`CrossingField`](@ref) does.
- `rho_mild`, `dt_mild` : the discomfort level. `0.375` is the original model's
  own ramp-onset density. Feeds `R_safety` and nothing else.
- `rho_hard`, `dt_hard` : the danger level, anchored outside the model to
  pedestrian flow-breakdown density shaded down for runners. Feeds `g*_sim`,
  both chance constraints, and the proximity ratio `B`.
- `vbar` : the reference speed in the flow conversion, m/s.

  **`vbar` is a known approximation, not a measurement.** The conversion uses a
  free-running speed, but a runner at the threshold density is already slowed —
  at `rho_hard` the density weight is about `0.73` — so `n_hard` is probably set
  too high and the hard level is correspondingly conservative. The paper
  lists this under what to calibrate once the simulator runs; it is a parameter
  here so that recalibrating it is a one-line change rather than a rewrite.
- `tau` : the sub-critical tolerance in the proximity penalty, `τ < 1`.
- `x_start` : the start zone (m). No candidate closer than this to the start line
  is tested for bottlenecks, at either level: [`bmax`](@ref) and [`congested`](@ref)
  read only the candidates at `x ≥ x_start`. [`safety_excess`](@ref) reads every
  candidate, start zone included.

# Note on `x_start`

The start grid holds one runner per metre across the road in rows 0.5 m apart, about
2 runners per m², above `rho_hard`. So the crossing counts at and just past the line
exceed the danger level for any plan and any gap: they measure departure queueing,
which `T_lost` and `R_safety` already price and which no gap can remove, since a gap
acts downstream. The zone keeps that out of `B_max`. Its length follows from the
pack's: a wave of `n` runners stands `n/(2w(0))` m deep, about 312 m for 10⁴ runners
on 16 m, and the speed spread of the runners then needs room to stretch the pack.
The authors fixed `x_start = 500` m for the paper's courses on 2026-11-02. The
mild level is not restricted, because the crowding of the start is what rewards
smaller waves in `R_safety`.

The default `0` excludes nothing (the first candidate sits at `spacing/2`), which is
every run before 2026-11-03, bit for bit.

# Courses of several laps (§9)

- The candidates lie on one lap, and a candidate counts the crossings of every lap,
  since runners of different laps share its road.
- The start zone applies to the first lap only (the authors' decision of
  2026-11-02). Inside the zone, `B_max` reads only the windows that hold at least one
  crossing of a later lap: congestion where the loop's later laps meet the start is
  the loop's, not the start's.
- `kappa_loop`, `κ_loop ∈ (0, 1]`, is the loop-closure zone's capacity factor. It
  multiplies both density anchors at the candidates within one vital-space length
  `d` of the line, on either side, so the ratios there are divided by it.
- The default `1` changes nothing, and a course of one lap refuses any other value.

# Note on `harmonic_speed`

`false`: the window's speed is the arithmetic mean of its crossing speeds, as in
every run before version 11.14. `true`: the harmonic mean, the space-mean speed
that `flow = density × width × speed` calls for (the authors, 2026-11-18). The
ratio is then at least the arithmetic one, window by window.

# Note on `time_ordered`

The criterion is a maximum over sliding windows: at a candidate, over every window
of length `Δt` that ends at a crossing.

`false` (the default, and every record of the paper's tables): each crossing is
handed to the window as the integrator meets it, runner by runner within a step, and
the one window evaluated is the one that ends at the latest crossing seen so far. A
crossing that arrives after a later one of the same step never ends a complete
window, because the crossings it would need were dropped when the later one arrived.
So the recorded peak is a lower bound of the maximum, exact when crossings arrive in
time order (for the harmonic ratio, which is monotone in the window's set; see
`_window_ratio!`).

`true`: a step's crossings are kept until the step is complete, and
[`flush_crossings!`](@ref) then evaluates the window that ends at each of them, in
time order. The peaks are the maximum itself (the argument is above
`flush_crossings!`). The peaks are current only after the flush; the integrator
flushes once per step.
"""
Base.@kwdef struct CrossingSpec
    spacing::Float64  = 2.0
    rho_mild::Float64 = 0.375
    dt_mild::Float64  = 5.0
    rho_hard::Float64 = 1.2
    dt_hard::Float64  = 2.0
    vbar::Float64     = 3.0
    tau::Float64      = 0.8
    x_start::Float64  = 0.0
    kappa_loop::Float64 = 1.0
    harmonic_speed::Bool = false
    time_ordered::Bool = false

    function CrossingSpec(spacing, rho_mild, dt_mild, rho_hard, dt_hard, vbar, tau, x_start,
                          kappa_loop, harmonic_speed, time_ordered = false)
        spacing > 0 || throw(ArgumentError("spacing must be positive, got $spacing"))
        rho_mild > 0 || throw(ArgumentError("rho_mild must be positive, got $rho_mild"))
        rho_hard > 0 || throw(ArgumentError("rho_hard must be positive, got $rho_hard"))
        rho_mild < rho_hard ||
            throw(ArgumentError("need rho_mild < rho_hard (discomfort below danger), " *
                                "got $rho_mild and $rho_hard"))
        dt_mild > 0 || throw(ArgumentError("dt_mild must be positive, got $dt_mild"))
        dt_hard > 0 || throw(ArgumentError("dt_hard must be positive, got $dt_hard"))
        vbar > 0 || throw(ArgumentError("vbar must be positive, got $vbar"))
        0 < tau ≤ 1 || throw(ArgumentError("tau must lie in (0,1], got $tau"))
        isfinite(x_start) && x_start ≥ 0 ||
            throw(ArgumentError("x_start must be finite and non-negative, got $x_start"))
        0 < kappa_loop ≤ 1 || throw(ArgumentError("kappa_loop must lie in (0,1], got $kappa_loop"))
        return new(Float64(spacing), Float64(rho_mild), Float64(dt_mild),
                   Float64(rho_hard), Float64(dt_hard), Float64(vbar), Float64(tau),
                   Float64(x_start), Float64(kappa_loop), Bool(harmonic_speed),
                   Bool(time_ordered))
    end
end

"""
    crossing_threshold(course, x, rho, dt, vbar) -> Int

`n_level(x) = ⌈ρ·w(x)·v̄·Δt⌉`, the number of crossings in a window of length `Δt`
that marks the location congested at that level.

Units check: `(runners/m²)·(m)·(m/s)·(s)` is a count. At a 4 m pinch width with
`v̄ = 3` m/s this gives `n_hard = ⌈1.2·4·3·2⌉ = 29` and `n_mild = ⌈0.375·4·3·5⌉ = 23`,
the two values the paper quotes.
"""
crossing_threshold(course::Course, x::Real, rho::Real, dt::Real, vbar::Real) =
    max(1, ceil(Int, rho * width(course, x) * vbar * dt))

"""
    CrossingField(m, course, spec)

The candidate grid and the online counters that run alongside a race.

Per candidate and level the counter holds the crossing times currently inside
its window, the speeds of those same crossings, and the largest proximity ratio
the window has ever reached.

WHY SPEEDS ARE CARRIED. The criterion converts a density threshold to a crossing
count through `flow = density × width × speed`. Done with a FIXED reference
speed, that conflates the two: an ability-sorted wave moving faster than `v̄`
registers more crossings at the same density and reads as more congested, which
inverts the paper's own premise that the `K = 1` mass start is the worst
case any split can produce — measured, `K = 3` at 300 s gaps came out at
`B = 5.40` against the mass start's `3.60`. Inverting the relation per window
instead, `density = count / (width · mean crossing speed · Δt)`, removes the
artefact, and it is what the paper's own parameter codebox asks for:
"Replace `v̄` by the simulated mean crossing speed near the threshold."
`spec.vbar` survives as the fallback for a window with no crossings and as the
value the published `n ≈ 29` and `n ≈ 23` are quoted at.
"""
struct CrossingField
    centres::Vector{Float64}
    spacing::Float64
    widths::Vector{Float64}
    peak_mild::Vector{Float64}
    peak_hard::Vector{Float64}
    tmild::Vector{Vector{Float64}}
    vmild::Vector{Vector{Float64}}
    thard::Vector{Vector{Float64}}
    vhard::Vector{Vector{Float64}}
    tmax::Vector{Float64}
    # Running totals, for the mean density a runner is exposed to. The peak
    # above answers "is it dangerous"; this answers "how crowded was it on
    # average", which the peak cannot give.
    ncross::Vector{Int}
    vsum::Vector{Float64}
    tfirst::Vector{Float64}
    tlast::Vector{Float64}
    spec::CrossingSpec
    # Courses of several laps (§9), empty on a course of one lap: the lap, each
    # candidate's anchor factor (κ_loop in the loop-closure zone, 1 elsewhere), the
    # peaks over the windows that hold a crossing of a later lap, and the lap of
    # each crossing in the windows.
    lap_length::Float64
    nlaps::Int
    anchor::Vector{Float64}
    peak_mild_late::Vector{Float64}
    peak_hard_late::Vector{Float64}
    lmild::Vector{Vector{Int}}
    lhard::Vector{Vector{Int}}
    # The time-ordered recorder (`spec.time_ordered`), unused otherwise: per candidate
    # the earliest crossing time received since the last flush (`Inf` when none), and
    # the candidates that received one.
    tnew::Vector{Float64}
    touched::Vector{Int}
end

function CrossingField(m::ModelSpec, course::Course, spec::CrossingSpec)
    spec.spacing ≤ m.vital_length / 2 + 1e-12 ||
        throw(ArgumentError("candidate spacing $(spec.spacing) m exceeds half the " *
                            "vital-space length ($(m.vital_length / 2) m); a pinch point " *
                            "of the model's own characteristic scale could fall entirely " *
                            "between two candidates"))
    if course.nlaps == 1
        spec.kappa_loop == 1 ||
            throw(ArgumentError("kappa_loop is the loop-closure zone's factor, and " *
                                "$(course.name) has one lap"))
        L = racedistance(course)
        nb = max(1, floor(Int, L / spec.spacing))
        centres = [(k - 0.5) * spec.spacing for k in 1:nb]
        widths = [width(course, x) for x in centres]
        v() = [Float64[] for _ in 1:nb]
        return CrossingField(centres, spec.spacing, widths,
                             zeros(Float64, nb), zeros(Float64, nb),
                             v(), v(), v(), v(), fill(-Inf, nb),
                             zeros(Int, nb), zeros(Float64, nb),
                             fill(Inf, nb), fill(-Inf, nb), spec,
                             L, 1, Float64[], Float64[], Float64[], Vector{Int}[], Vector{Int}[],
                             fill(Inf, nb), Int[])
    end
    # A loop: the candidates lie on one lap, each counting the crossings of every lap.
    L = course.lap_length
    nb = max(1, floor(Int, L / spec.spacing))
    centres = [(k - 0.5) * spec.spacing for k in 1:nb]
    widths = [width(course, x) for x in centres]
    d = m.vital_length
    anchor = [(c < d || c > L - d) ? spec.kappa_loop : 1.0 for c in centres]
    vf() = [Float64[] for _ in 1:nb]
    vi() = [Int[] for _ in 1:nb]
    return CrossingField(centres, spec.spacing, widths,
                         zeros(Float64, nb), zeros(Float64, nb),
                         vf(), vf(), vf(), vf(), fill(-Inf, nb),
                         zeros(Int, nb), zeros(Float64, nb),
                         fill(Inf, nb), fill(-Inf, nb), spec,
                         L, course.nlaps, anchor, zeros(Float64, nb), zeros(Float64, nb), vi(), vi(),
                         fill(Inf, nb), Int[])
end

ncandidates(f::CrossingField) = length(f.centres)

Base.show(io::IO, f::CrossingField) =
    print(io, "CrossingField(", ncandidates(f), " candidates every ",
          round(f.spacing; digits = 2), " m, Bmax ", round(bmax(f); digits = 2), ")")

# The ratio with the SPACE-mean speed of the window, the harmonic mean of its
# crossing speeds, u = n / Σ 1/v_j, so that B = n / (ρ w u Δt) = Σ_j (1/v_j) / (ρ w Δt).
# The flow through a point is ρ·w·u with u the space-mean speed, and the speeds of
# the runners crossing a point are a flux-weighted sample, whose harmonic mean is
# the space mean; their arithmetic mean is the time mean, which is at least as
# large (equal only when the speeds are), and so gives a ratio at most as large.
# Every crossing speed is positive, since a crossing is recorded only for x1 > x0.
@inline function _harmonic_ratio(vs::Vector{Float64}, n::Int, rho::Float64, w::Float64,
                                 dt::Float64)
    s = 0.0
    @inbounds for j in 1:n
        s += 1.0 / vs[j]
    end
    return s / (rho * w * dt)
end

# One level's window: insert (t, v) in time order, trim to the window, and return
# the proximity ratio the window now shows.
#
# B = count / (rho_crit * w * vmean * dt): the count a window of this length
# would hold exactly at the threshold density, given the speed its runners are
# actually travelling at. B > 1 is the event the gap must avoid.
@inline function _window_ratio!(ts::Vector{Float64}, vs::Vector{Float64},
                                t::Float64, v::Float64, tmax::Float64,
                                dt::Float64, rho::Float64, w::Float64, vbar::Float64,
                                harmonic::Bool)
    i = length(ts)
    push!(ts, t); push!(vs, v)
    @inbounds while i ≥ 1 && ts[i] > t
        ts[i + 1] = ts[i]; vs[i + 1] = vs[i]
        ts[i] = t;         vs[i] = v
        i -= 1
    end
    # Sorted, so trimming is a front-pop rather than a scan: amortised O(1), which
    # matters at 5e7 crossings per race.
    cutoff = tmax - dt
    drop = 0
    @inbounds while drop < length(ts) && ts[drop + 1] ≤ cutoff
        drop += 1
    end
    if drop > 0
        deleteat!(ts, 1:drop); deleteat!(vs, 1:drop)
    end
    n = length(ts)
    n == 0 && return 0.0
    harmonic && return _harmonic_ratio(vs, n, rho, w, dt)
    s = 0.0
    @inbounds for j in 1:n
        s += vs[j]
    end
    vm = s / n
    vm > 0 || (vm = vbar)
    return n / (rho * w * vm * dt)
end

"""
    record_crossing!(f, k, t, v)

One runner crossing candidate `k` at time `t` travelling at speed `v`.
"""
@inline function record_crossing!(f::CrossingField, k::Int, t::Float64, v::Float64)
    @inbounds begin
        tm = max(f.tmax[k], t); f.tmax[k] = tm
        f.ncross[k] += 1; f.vsum[k] += v
        t < f.tfirst[k] && (f.tfirst[k] = t)
        t > f.tlast[k]  && (f.tlast[k]  = t)
        if f.spec.time_ordered
            # Kept, in time order, until `flush_crossings!` evaluates the windows.
            _insert_sorted!(f.tmild[k], f.vmild[k], t, v)
            _insert_sorted!(f.thard[k], f.vhard[k], t, v)
            _mark_new!(f, k, t)
            return nothing
        end
        w = f.widths[k]
        b = _window_ratio!(f.tmild[k], f.vmild[k], t, v, tm,
                           f.spec.dt_mild, f.spec.rho_mild, w, f.spec.vbar,
                           f.spec.harmonic_speed)
        b > f.peak_mild[k] && (f.peak_mild[k] = b)
        b = _window_ratio!(f.thard[k], f.vhard[k], t, v, tm,
                           f.spec.dt_hard, f.spec.rho_hard, w, f.spec.vbar,
                           f.spec.harmonic_speed)
        b > f.peak_hard[k] && (f.peak_hard[k] = b)
    end
    return nothing
end

# `_window_ratio!` on a course of several laps: the lap of each crossing travels
# with it through the insertion and the trimming, and the second value returned
# says whether the window, as it now stands, holds a crossing of a lap after the
# first (0-based lap ≥ 1).
@inline function _window_ratio_laps!(ts::Vector{Float64}, vs::Vector{Float64}, ls::Vector{Int},
                                     t::Float64, v::Float64, lap::Int, tmax::Float64,
                                     dt::Float64, rho::Float64, w::Float64, vbar::Float64,
                                     harmonic::Bool)
    i = length(ts)
    push!(ts, t); push!(vs, v); push!(ls, lap)
    @inbounds while i ≥ 1 && ts[i] > t
        ts[i + 1] = ts[i]; vs[i + 1] = vs[i]; ls[i + 1] = ls[i]
        ts[i] = t;         vs[i] = v;         ls[i] = lap
        i -= 1
    end
    cutoff = tmax - dt
    drop = 0
    @inbounds while drop < length(ts) && ts[drop + 1] ≤ cutoff
        drop += 1
    end
    if drop > 0
        deleteat!(ts, 1:drop); deleteat!(vs, 1:drop); deleteat!(ls, 1:drop)
    end
    n = length(ts)
    n == 0 && return 0.0, false
    s = 0.0
    late = false
    @inbounds for j in 1:n
        s += vs[j]
        ls[j] ≥ 1 && (late = true)
    end
    harmonic && return _harmonic_ratio(vs, n, rho, w, dt), late
    vm = s / n
    vm > 0 || (vm = vbar)
    return n / (rho * w * vm * dt), late
end

# `record_crossing!` on a course of several laps: one runner on lap `lap` (0-based)
# crossing candidate `k`. The anchors are scaled by the candidate's factor, κ_loop
# in the loop-closure zone, and the peaks of the windows holding a later lap's
# crossing are kept apart, for the start zone's rule.
@inline function _record_crossing_loop!(f::CrossingField, k::Int, t::Float64, v::Float64,
                                        lap::Int)
    @inbounds begin
        tm = max(f.tmax[k], t); f.tmax[k] = tm
        f.ncross[k] += 1; f.vsum[k] += v
        t < f.tfirst[k] && (f.tfirst[k] = t)
        t > f.tlast[k]  && (f.tlast[k]  = t)
        if f.spec.time_ordered
            _insert_sorted!(f.tmild[k], f.vmild[k], f.lmild[k], t, v, lap)
            _insert_sorted!(f.thard[k], f.vhard[k], f.lhard[k], t, v, lap)
            _mark_new!(f, k, t)
            return nothing
        end
        w = f.widths[k]
        a = f.anchor[k]
        b, late = _window_ratio_laps!(f.tmild[k], f.vmild[k], f.lmild[k], t, v, lap, tm,
                                      f.spec.dt_mild, a * f.spec.rho_mild, w, f.spec.vbar,
                           f.spec.harmonic_speed)
        b > f.peak_mild[k] && (f.peak_mild[k] = b)
        late && b > f.peak_mild_late[k] && (f.peak_mild_late[k] = b)
        b, late = _window_ratio_laps!(f.thard[k], f.vhard[k], f.lhard[k], t, v, lap, tm,
                                      f.spec.dt_hard, a * f.spec.rho_hard, w, f.spec.vbar,
                           f.spec.harmonic_speed)
        b > f.peak_hard[k] && (f.peak_hard[k] = b)
        late && b > f.peak_hard_late[k] && (f.peak_hard_late[k] = b)
    end
    return nothing
end

# `sweep_crossings!` on a course of several laps. The step from x0 to x1, in
# distance run, is cut at the lap lines: on lap ℓ, the candidate at c on the lap is
# at distance ℓL + c, and it is crossed when that lies in the step, with the
# conventions of the one-lap sweep (a candidate at the step's end counts, as one
# at its start does). Nothing is crossed behind the start line or past the finish.
@inline function _sweep_crossings_loop!(f::CrossingField, x0::Float64, x1::Float64,
                                        t0::Float64, h::Float64)
    L = f.lap_length
    s = f.spacing
    nb = length(f.centres)
    dx = x1 - x0
    v = dx / h
    llo = x0 ≤ 0.0 ? 0 : floor(Int, x0 / L)
    lhi = min(f.nlaps - 1, floor(Int, x1 / L))
    @inbounds for lap in llo:lhi
        base = lap * L
        klo = max(1, ceil(Int, ((x0 - base) / s) + 0.5))
        khi = min(nb, floor(Int, ((x1 - base) / s) + 0.5))
        for k in klo:khi
            c = base + f.centres[k]
            _record_crossing_loop!(f, k, t0 + h * (c - x0) / dx, v, lap)
        end
    end
    return nothing
end

"""
    sweep_crossings!(f, x0, x1, t0, h)

Every candidate a runner passed while moving from `x0` to `x1` over a step of
length `h` from `t0`, with the crossing time by linear interpolation inside the
step — the same resolution the start and finish lines already use, so a crossing
time never depends on the diagnostic sampling rate. The step's mean speed
`(x1-x0)/h` is the crossing speed. On a course of several laps a candidate counts
the crossings of every lap.
"""
@inline function sweep_crossings!(f::CrossingField, x0::Float64, x1::Float64,
                                  t0::Float64, h::Float64)
    x1 > x0 || return nothing
    f.nlaps > 1 && return _sweep_crossings_loop!(f, x0, x1, t0, h)
    s = f.spacing
    klo = max(1, ceil(Int, (x0 / s) + 0.5))
    khi = min(ncandidates(f), floor(Int, (x1 / s) + 0.5))
    klo > khi && return nothing
    dx = x1 - x0
    v = dx / h
    @inbounds for k in klo:khi
        record_crossing!(f, k, t0 + h * (f.centres[k] - x0) / dx, v)
    end
    return nothing
end

# --------------------------------------------------------------------------
# The time-ordered recorder (`CrossingSpec.time_ordered`)
# --------------------------------------------------------------------------

# Insert (t, v) into a window kept in ascending time, after any crossing of the
# same time: the insertion of `_window_ratio!`, without its trimming.
@inline function _insert_sorted!(ts::Vector{Float64}, vs::Vector{Float64}, t::Float64, v::Float64)
    i = length(ts)
    push!(ts, t); push!(vs, v)
    @inbounds while i ≥ 1 && ts[i] > t
        ts[i + 1] = ts[i]; vs[i + 1] = vs[i]
        ts[i] = t;         vs[i] = v
        i -= 1
    end
    return nothing
end

@inline function _insert_sorted!(ts::Vector{Float64}, vs::Vector{Float64}, ls::Vector{Int},
                                 t::Float64, v::Float64, lap::Int)
    i = length(ts)
    push!(ts, t); push!(vs, v); push!(ls, lap)
    @inbounds while i ≥ 1 && ts[i] > t
        ts[i + 1] = ts[i]; vs[i + 1] = vs[i]; ls[i + 1] = ls[i]
        ts[i] = t;         vs[i] = v;         ls[i] = lap
        i -= 1
    end
    return nothing
end

@inline function _mark_new!(f::CrossingField, k::Int, t::Float64)
    @inbounds begin
        isfinite(f.tnew[k]) || push!(f.touched, k)
        t < f.tnew[k] && (f.tnew[k] = t)
    end
    return nothing
end

# The ratio of the crossings lo:j of a window kept in time order, with the
# arithmetic of `_window_ratio!` and `_harmonic_ratio`, in the same order of
# summation.
@inline function _range_ratio(vs::Vector{Float64}, lo::Int, j::Int, dt::Float64,
                              rho::Float64, w::Float64, vbar::Float64, harmonic::Bool)
    s = 0.0
    if harmonic
        @inbounds for i in lo:j
            s += 1.0 / vs[i]
        end
        return s / (rho * w * dt)
    end
    @inbounds for i in lo:j
        s += vs[i]
    end
    n = j - lo + 1
    vm = s / n
    vm > 0 || (vm = vbar)
    return n / (rho * w * vm * dt)
end

# One level of one candidate at a flush: the largest ratio over the windows that end
# at the crossings of time ≥ tnew, and, on a course of several laps (`ls` not
# `nothing`), the largest over those of them that hold a crossing of a later lap.
# The window is then cut to the crossings later than `T − 2Δt`, T its latest.
function _flush_level!(ts::Vector{Float64}, vs::Vector{Float64},
                       ls::Union{Nothing,Vector{Int}}, tnew::Float64, dt::Float64,
                       rho::Float64, w::Float64, vbar::Float64, harmonic::Bool)
    n = length(ts)
    best = 0.0
    bestlate = 0.0
    @inbounds begin
        j0 = n
        while j0 > 1 && ts[j0 - 1] ≥ tnew
            j0 -= 1
        end
        # the first crossing later than ts[j0] − dt; `lo` then only moves forward
        lo = searchsortedlast(ts, ts[j0] - dt) + 1
        for j in j0:n
            tj = ts[j]
            # crossings of one time share one window, evaluated at the last of them
            j < n && ts[j + 1] == tj && continue
            cut = tj - dt
            while ts[lo] ≤ cut
                lo += 1
            end
            b = _range_ratio(vs, lo, j, dt, rho, w, vbar, harmonic)
            b > best && (best = b)
            if ls !== nothing && b > bestlate
                for i in lo:j
                    if ls[i] ≥ 1
                        bestlate = b
                        break
                    end
                end
            end
        end
        cut = ts[n] - 2 * dt
        drop = 0
        while drop < n && ts[drop + 1] ≤ cut
            drop += 1
        end
        if drop > 0
            deleteat!(ts, 1:drop); deleteat!(vs, 1:drop)
            ls === nothing || deleteat!(ls, 1:drop)
        end
    end
    return best, bestlate
end

"""
    flush_crossings!(f)

Under `CrossingSpec(time_ordered = true)`: evaluate the windows of the crossings
received since the last flush, and update the peaks. The integrator calls it once per
step, after every runner's crossings of the step are recorded. It does nothing under
the default recorder.

# What it computes, and why it is the maximum

At one candidate and one level, write the crossings as `(t_i, v_i)`, the window of
crossing `j` as `W_j = {i : t_j − Δt < t_i ≤ t_j}`, and `R(W)` for the ratio of a set
of crossings. The criterion's peak is `max_j R(W_j)`: a window of length `Δt` can be
slid until it ends at its last crossing without losing one.

The windows are kept in time order, and cut after a flush to the crossings later than
`T − 2Δt`, `T` being the latest time at the candidate. At a flush, with `t_new` the
earliest time received since the previous one, every crossing `j` with `t_j ≥ t_new`
has its window evaluated on what the candidate holds.

**Hypothesis.** No crossing is received with a time earlier than `T − Δt`, `T` the
latest time at its candidate at the previous flush. The integrator meets it with room
to spare: the crossings of a step lie in the step, and the steps follow one another.

**Claim.** Under the hypothesis, the last evaluation of every crossing `j` is on
exactly `W_j`.

*Nothing of `W_j` arrives after it.* Let `i ∈ W_j` be received after a flush that
evaluated `j`. Then `t_i ≤ t_j`, so at the flush that follows, `t_new ≤ t_j`, and `j`
is evaluated again provided it is still held. It is: a cut drops times `≤ T' − 2Δt`,
and `t_j ≥ t_i ≥ T' − Δt` by the hypothesis.

*Nothing of `W_j` has been cut before it.* The members of `W_j` are later than
`t_j − Δt`, and an earlier cut dropped times `≤ T_e − 2Δt`. If `j` was received after
that cut, `t_j ≥ T_e − Δt` by the hypothesis. If not, it is being evaluated again
because some crossing `i*`, received after the cut, has `t_{i*} = t_new ≤ t_j`, and
`t_{i*} ≥ T_e − Δt`. Either way `t_j − Δt ≥ T_e − 2Δt`.

*Ties.* Crossings of one time have one window; it is evaluated once, at the last of
them, and so holds them all.

**Consequences.** The peak is at least `max_j R(W_j)`, for either ratio. Every set
evaluated is a `W_j` restricted to the crossings received so far, so for the harmonic
ratio, which only grows with the set, the peak is at most `max_j R(W_j)`: it is equal
to it. For the arithmetic ratio it is equal unless a crossing arrives, in a later
step, with a time not later than one already evaluated, which in the integrator needs
two crossing times of different steps to coincide to rounding.

The default recorder evaluates, per crossing received, the window that ends at the
latest time seen, on the crossings received so far: a subset of a `W_j`. Its peak is
therefore at most this one for the harmonic ratio (tested).

# Courses of several laps

The peaks over the windows that hold a crossing of a later lap are kept apart, as by
the default recorder, and the anchors carry `κ_loop` in the loop-closure zone.
"""
function flush_crossings!(f::CrossingField)
    isempty(f.touched) && return nothing
    sp = f.spec
    loop = f.nlaps > 1
    @inbounds for k in f.touched
        tn = f.tnew[k]
        f.tnew[k] = Inf
        w = f.widths[k]
        a = loop ? f.anchor[k] : 1.0
        b, bl = _flush_level!(f.tmild[k], f.vmild[k], loop ? f.lmild[k] : nothing, tn,
                              sp.dt_mild, a * sp.rho_mild, w, sp.vbar, sp.harmonic_speed)
        b > f.peak_mild[k] && (f.peak_mild[k] = b)
        loop && bl > f.peak_mild_late[k] && (f.peak_mild_late[k] = bl)
        b, bl = _flush_level!(f.thard[k], f.vhard[k], loop ? f.lhard[k] : nothing, tn,
                              sp.dt_hard, a * sp.rho_hard, w, sp.vbar, sp.harmonic_speed)
        b > f.peak_hard[k] && (f.peak_hard[k] = b)
        loop && bl > f.peak_hard_late[k] && (f.peak_hard_late[k] = bl)
    end
    empty!(f.touched)
    return nothing
end

"""
    congested(f; level = :hard) -> Vector{Int}

Candidates beyond the start zone, `x ≥ spec.x_start`, whose window ever reached the
level's threshold density, `B ≥ 1`.
"""
function congested(f::CrossingField; level::Symbol = :hard)
    peak = level === :hard ? f.peak_hard :
           level === :mild ? f.peak_mild :
           throw(ArgumentError("level must be :mild or :hard, got $(repr(level))"))
    x0 = f.spec.x_start
    f.nlaps > 1 || return [k for k in eachindex(peak) if f.centres[k] ≥ x0 && peak[k] ≥ 1.0]
    # A loop: inside the start zone, only the windows holding a later lap's crossing.
    late = level === :hard ? f.peak_hard_late : f.peak_mild_late
    return [k for k in eachindex(peak) if (f.centres[k] ≥ x0 ? peak[k] : late[k]) ≥ 1.0]
end

"""
    bottleneck_positions(f) -> Vector{Float64}

The locations `x_b` reaching the hard threshold, the ones needing remediation.
Mild exceedances are never flagged: they enter `R_safety` directly.
"""
bottleneck_positions(f::CrossingField) = f.centres[congested(f; level = :hard)]

proximity_ratio(f::CrossingField) = copy(f.peak_hard)

"""
    bmax(f) -> Float64

`B_max`, the worst proximity ratio on the course beyond the start zone: the largest
`peak_hard` over the candidates at `x ≥ spec.x_start`, and 0 when there is none.
[`bmax_location`](@ref) says where it falls and [`bmax_zone`](@ref) what the zone
left out.
"""
bmax(f::CrossingField) = _max_ratio(f, true)[1]

"""
    bmax_location(f) -> Float64

The candidate at which [`bmax`](@ref) is reached, the first of them on a tie; `NaN`
when `B_max` is 0, where there is no maximum to locate. Recorded with every
evaluation, so that the start zone can be checked against where the maximum falls.
"""
function bmax_location(f::CrossingField)
    b, k = _max_ratio(f, true)
    return b > 0 ? f.centres[k] : NaN
end

"""
    bmax_zone(f) -> Float64

The largest `peak_hard` inside the start zone, over the candidates at
`x < spec.x_start`: what [`bmax`](@ref) leaves out. It is 0 when the zone is empty.
`bmax_zone(f) ≤ bmax(f)` means that the zone changed nothing.
"""
bmax_zone(f::CrossingField) = _max_ratio(f, false)[1]

# The largest peak_hard, and its first index, beyond the start zone (`beyond`) or
# inside it. With x_start = 0 every candidate lies beyond it, and the value is
# `maximum(peak_hard)` exactly, as `bmax` returned before the zone existed: a max
# is exact in floating point, whatever the order it is taken in.
function _max_ratio(f::CrossingField, beyond::Bool)
    x0 = f.spec.x_start
    b = 0.0
    kb = 0
    if f.nlaps > 1 && beyond
        # A loop: B_max reads every candidate, those in the start zone through the
        # windows that hold a later lap's crossing only (the zone is the first lap's).
        @inbounds for k in eachindex(f.peak_hard)
            p = f.centres[k] ≥ x0 ? f.peak_hard[k] : f.peak_hard_late[k]
            if kb == 0 || p > b
                b = p
                kb = k
            end
        end
        return kb == 0 ? (0.0, 0) : (b, kb)
    end
    @inbounds for k in eachindex(f.peak_hard)
        (f.centres[k] ≥ x0) == beyond || continue
        p = f.peak_hard[k]
        if kb == 0 || p > b
            b = p
            kb = k
        end
    end
    return kb == 0 ? (0.0, 0) : (b, kb)
end

"""
    safety_excess(f) -> Float64

`R_safety`, the total excess over the mild threshold across the candidate grid,
`Σ_x max(0, B_mild(x) − 1)`.

A SUM, as the paper says, so it scales with course length and with how
finely the grid is laid out. That would be a defect if it entered `J` raw; it
does not. Every term is divided by its value at the `K = 1` reference computed
on the same grid, so the ratio is invariant to the spacing and the term means the
same thing on a 5 km course as on a 50 km one. The paper fixes the summand
but not that normalisation; it is stated here rather than buried.
"""
function safety_excess(f::CrossingField)
    s = 0.0
    @inbounds for b in f.peak_mild
        b > 1.0 && (s += b - 1.0)
    end
    return s
end

"""
    mean_density(f) -> Float64

The mean density a runner was exposed to, averaged over the candidates that saw
traffic: at each, `n / (w · v̄ · span)` with `n` the crossings, `v̄` their mean
speed and `span` the time from first to last.

This is the counterpart of what the superseded field computed as the mean of
`ρ` over occupied cells. Its one consumer, the depletion budget of the energy
equation, was removed with fatigue on 2026-11-03; it stays as a diagnostic of
average exposure, which the peak cannot give. It is an approximation in the same
way that one was: a runner's own exposure is the density along their trajectory,
not a course average.
"""
function mean_density(f::CrossingField)
    s = 0.0; n = 0
    @inbounds for k in eachindex(f.ncross)
        f.ncross[k] ≥ 2 || continue
        span = f.tlast[k] - f.tfirst[k]
        span > 0 || continue
        vm = f.vsum[k] / f.ncross[k]
        vm > 0 || continue
        s += f.ncross[k] / (f.widths[k] * vm * span); n += 1
    end
    return n == 0 ? 0.0 : s / n
end
