# §5 of the follow-up paper, the two things built ON TOP of the crossing field of
# `crossings.jl`: the remediation sweep that produces g*_sim, and the chance
# constraints of §6 that are what the optimiser actually enforces.
#
# The division of labour matters and is the paper's own. `crossings.jl`
# answers "was this one race congested, and where" — a deterministic function of
# a realisation ω. This file answers the two questions the organiser asks about
# the DISTRIBUTION of that answer:
#
#   1. g*_sim(x_b; ω) — at a fixed reference configuration and a fixed ω, how
#      large must the gap be before no window reaches the hard threshold? A
#      bisection over g at a FIXED population: the gap is the only thing varying.
#      Used as a warm start and a diagnostic, NEVER as a constraint.
#   2. P(B_max > 1) — across random fields and random wave assignments, how often
#      is the race unsafe at all? A Monte-Carlo fraction over independent ω.
#      This IS the constraint, enforced at every evaluated θ.
#
# They differ in what is held fixed, and getting that backwards breaks both: a
# sweep that redraws the field per gap measures noise rather than the gap, and a
# chance constraint that fixes the field returns the same number for every seed.

"""
    proximity_at(f::CrossingField, x) -> Float64

The peak hard-level proximity ratio `B_max` at the candidate nearest `x`.

The course-wide [`bmax`](@ref) is the maximum of this over every candidate, so
`proximity_at(f, x) ≤ bmax(f)` always. The two correspond to the two chance
constraints of §6: the course-wide one reads `bmax`, the pinch-point one
`P(B_max(x_b) > 1) ≤ ε_b` reads this.

`x` is snapped to the nearest candidate centre, which is exact when it came from
[`bottleneck_positions`](@ref) and otherwise rounds by at most `spacing/2`. That
is the right reading: `x_b` IS a candidate in the paper's formulation, and
the grid is required to be fine enough (`spacing ≤ d/2`) that no pinch point
falls between two of them.
"""
function proximity_at(f::CrossingField, x::Real)
    n = ncandidates(f)
    # centres[k] = (k - 1/2)·spacing, so k = x/spacing + 1/2 inverts it exactly.
    k = clamp(round(Int, x / f.spacing + 0.5), 1, n)
    return @inbounds f.peak_hard[k]
end

# Which scalar a race is reduced to: the whole course, or one pinch point.
_peak(f::CrossingField, ::Nothing) = bmax(f)
_peak(f::CrossingField, x::Real)   = proximity_at(f, x)

# One race, reduced to (B_max, runners still on course at cfg.endtime).
#
# NOT two races. `evaluate` in objective.jl also runs the density-free twin,
# because T_lost is measured against it; nothing here needs T_lost, so the
# reference run is skipped and every sweep below costs half what an objective
# evaluation would.
function _race_peak(m::ModelSpec, cfg::SimConfig, course::Course, pop::Population,
                    st::StartAssignment, spec::CrossingSpec,
                    at::Union{Nothing,Real}, delaying_window::Symbol)
    f = CrossingField(m, course, spec)
    race = simulate(m, cfg, course, pop, st; crossings = f, delaying_window)
    return _peak(f, at), race.n_unfinished
end

"""
    bmax_at_gap(m, cfg, course, pop, wc, spec, g; seed, at = nothing, kwargs...) -> Float64

`B_max` for one race run at configuration `wc` with **every** inter-wave gap set
to `g`.

This is the inner evaluation of the paper's remediation sweep:

> For each detected `x_b`, the simulator is rerun under a seed `ω` at a fixed
> reference configuration (two waves split at the median, `K = 2`, `q₁ = 0.5`)
> and checked against `n_hard(x_b)`. Varying the gap `g`, a bisection search
> yields a seed-specific threshold […]

**The population is an argument, not a draw.** `pop` is passed in and used
unchanged, so across a sweep the field is identical and `g` is the only thing
that varies. Redrawing it per gap would make the sweep measure the variance
between fields rather than the effect of the gap, and the bisection would then
be chasing noise. `seed` governs only the remaining randomness inside
[`assign_start`](@ref) — the mixing draw and the within-wave shuffle — which is
also held fixed across the sweep for the same reason.

`at = nothing` reads the whole course; `at = x_b` reads one pinch point
([`proximity_at`](@ref)). Extra keywords go to [`assign_start`](@ref).

Throws for `K = 1`: a single-wave configuration has no gap, so a gap sweep over
it would silently ignore `g` and return the same number at every point.
"""
function bmax_at_gap(m::ModelSpec, cfg::SimConfig, course::Course, pop::Population,
                     wc::WaveConfig, spec::CrossingSpec, g::Real;
                     seed::Integer = 1234, at::Union{Nothing,Real} = nothing,
                     delaying_window::Symbol = :vital_space, kwargs...)
    return first(_bmax_at_gap(m, cfg, course, pop, wc, spec, g;
                              seed, at, delaying_window, kwargs...))
end

function _bmax_at_gap(m::ModelSpec, cfg::SimConfig, course::Course, pop::Population,
                      wc::WaveConfig, spec::CrossingSpec, g::Real;
                      seed::Integer = 1234, at::Union{Nothing,Real} = nothing,
                      delaying_window::Symbol = :vital_space, kwargs...)
    wc.K ≥ 2 ||
        throw(ArgumentError("a gap sweep needs at least two waves; K = 1 has no gap, " *
                            "so every value of g would give the same race"))
    g ≥ 0 || throw(ArgumentError("gaps are non-negative, got g = $g"))
    uniform = WaveConfig(wc.K, wc.q, fill(Float64(g), wc.K - 1))
    st = assign_start(Xoshiro(seed), pop, uniform, course; kwargs...)
    return _race_peak(m, cfg, course, pop, st, spec, at, delaying_window)
end

"""
    ThresholdGap

The result of one seed-specific remediation sweep: the paper's
`g*_sim(x_b; ω)`, together with everything needed to judge whether to believe it.

- `g`           : the reported threshold — the smallest gap **observed** safe,
                  `NaN` when no gap in `[gmin, gmax]` was
- `found`       : whether such a gap exists in the searched range
- `lo`, `hi`    : the final bracket. `B(lo) > 1 ≥ B(hi)` and `hi - lo ≤ tol`;
                  `lo` is `NaN` when `gmin` was already safe, `hi` when nothing was
- `bmax_lo`, `bmax_hi` : the two bracket endpoints' `B_max`
- `monotone`    : whether the evaluation history is consistent with the
                  monotone-predicate assumption the bisection rests on
- `violation`   : the witnessing pair `(g₁, g₂)` with `g₁ < g₂`, safe at `g₁` and
                  unsafe at `g₂`; `(NaN, NaN)` when none was seen
- `nevals`      : races run
- `tol`         : the bisection tolerance used
- `n_truncated` : runners still on course at `cfg.endtime`, summed over the
                  sweep. **Non-zero invalidates the answer**: a truncated race
                  loses crossings and therefore reads as SAFER, and since large
                  gaps are the ones at risk of truncation the bias runs in
                  exactly the direction that would fake a threshold
- `gaps`, `bmaxes` : the full evaluation history, in evaluation order
"""
struct ThresholdGap
    g::Float64
    found::Bool
    lo::Float64
    hi::Float64
    bmax_lo::Float64
    bmax_hi::Float64
    monotone::Bool
    violation::Tuple{Float64,Float64}
    nevals::Int
    tol::Float64
    n_truncated::Int
    gaps::Vector{Float64}
    bmaxes::Vector{Float64}
end

Base.show(io::IO, r::ThresholdGap) =
    print(io, "ThresholdGap(",
          r.found ? "g* = $(round(r.g; digits = 2)) s ∈ ($(round(r.lo; digits = 2)), " *
                    "$(round(r.hi; digits = 2))]" : "no safe gap in range",
          ", ", r.nevals, " races",
          r.monotone ? "" : ", NON-MONOTONE", ")")

# The one check bisection cannot make on itself.
#
# Scanning the history in increasing g: if any gap was safe and a LARGER gap was
# not, the predicate "B(g) ≤ 1" is not monotone and the bracket the bisection
# converged on is one switching point among several, not the threshold.
#
# This is deliberately tolerance-free. The quantity compared is the predicate,
# not B itself, so there is no noise floor to absorb: either a larger gap was
# observed unsafe after a smaller one was observed safe, or it was not.
function _predicate_violation(gaps::Vector{Float64}, bs::Vector{Float64})
    @assert length(gaps) == length(bs)
    first_safe = NaN
    @inbounds for i in sortperm(gaps)
        if bs[i] ≤ 1.0
            isnan(first_safe) && (first_safe = gaps[i])
        elseif !isnan(first_safe)
            return (first_safe, gaps[i])
        end
    end
    return (NaN, NaN)
end

"""
    threshold_gap(race_bmax; gmin, gmax, tol, nprobe) -> ThresholdGap

The numerical core: bisection for the smallest `g ∈ [gmin, gmax]` at which
`race_bmax(g)` is at most 1, where `race_bmax(g)` returns the pair
`(B_max, n_unfinished)`.

Exposed separately from the simulator method below so that the search itself can
be tested against a predicate whose switching points are known analytically,
rather than inferred from a race.

# What is being bisected

**A monotone predicate, not a continuous root.** There is no equation `B(g) = 1`
to solve: `B` is a maximum over sliding windows of a counting process and jumps
by about `1/n_hard` whenever one crossing moves across a window edge, so it is a
step function of `g` and a secant or Newton step on it is meaningless. The
object with a well-defined location is the switch of the predicate `B(g) ≤ 1`,
and bisection on a boolean is the right tool for it.

# Correctness

*Invariant* (established before the loop, preserved by it): `lo < hi`, both have
been evaluated, `B(lo) > 1` and `B(hi) ≤ 1`.

*Termination*: `hi - lo` halves exactly each iteration, so the loop runs at most
`⌈log₂((hi₀-lo₀)/tol)⌉` times; the explicit iteration cap is a guard against a
`tol` so small that the midpoint ceases to be strictly interior in floating
point, and is never reached for any `tol` above a few `eps`.

*What is returned*: `g = hi`, a gap at which the race was **observed** safe —
never an interpolated one. If the predicate is monotone on `[lo, hi]` then the
true threshold lies in `(lo, hi]` and `|g - g*| < tol`; the error is therefore
one-sided and conservative, which is the right side for a safety quantity.

*What is NOT proved*: monotonicity itself. It is checked, per run, by
`monotone` — see below.

# Why `nprobe` points before the bisection

A bisection cannot detect a non-monotone predicate from its own history. Its
invariant places every safe evaluation at or above `hi` and every unsafe one at
or below `lo` with `lo < hi`, so the recorded history is monotone **by
construction** no matter what the underlying predicate does. The only evidence
that can contradict the assumption must come from outside the bracket.

`nprobe` evenly spaced points spanning `[gmin, gmax]` are therefore evaluated
first. They cost `nprobe - 2` races beyond the two endpoints a plain bisection
needs anyway, they narrow the starting bracket (the paper's own role for
the closed-form warm start `g_heur`, "retained only as a warm start narrowing
the bisection's bracket"), and they test the assumption at `(gmax-gmin)/(nprobe-1)`
resolution. The default `5` is the smallest grid that probes the interior at all
on both sides of the midpoint; raise it where the predicate is suspect.

When the probe grid shows several switches, the bracket is taken at the **last**
one — the smallest gap above which every evaluated gap was safe. That is the
conservative reading, and `monotone = false` says not to read it as a threshold.
"""
function threshold_gap(race_bmax::F; gmin::Real = 0.0, gmax::Real = 600.0,
                       tol::Real = 1.0, nprobe::Integer = 5) where {F<:Function}
    # `where {F<:Function}` rather than a bare `::Function`: Julia does not
    # specialise on an argument declared `::Function`, and the closure is called
    # once per race. The bound keeps the method from matching a non-callable.
    gmin ≥ 0 || throw(ArgumentError("gaps are non-negative, got gmin = $gmin"))
    gmin < gmax || throw(ArgumentError("need gmin < gmax, got $gmin and $gmax"))
    tol > 0 || throw(ArgumentError("tol must be positive, got $tol"))
    nprobe ≥ 2 || throw(ArgumentError("need at least the two endpoints, got nprobe = $nprobe"))

    gaps    = Float64[]
    bs      = Float64[]
    ntrunc  = Ref(0)                    # a Ref, not a captured local: no boxing
    function probe!(g::Float64)
        b, u = race_bmax(g)
        push!(gaps, g); push!(bs, Float64(b)); ntrunc[] += Int(u)
        return Float64(b)
    end

    G = collect(range(Float64(gmin), Float64(gmax); length = Int(nprobe)))
    P = map(probe!, G)
    safe = P .≤ 1.0

    function done(g, found, lo, hi, blo, bhi)
        v = _predicate_violation(gaps, bs)
        return ThresholdGap(g, found, lo, hi, blo, bhi,
                            isnan(v[1]), v, length(gaps), Float64(tol),
                            ntrunc[], gaps, bs)
    end

    # The ceiling is unsafe: no gap in range avoids the hard threshold. Under a
    # monotone predicate this is final; under a non-monotone one there is no
    # threshold to report either, which `monotone` records.
    safe[end] || return done(NaN, false, G[end], NaN, P[end], NaN)
    # The floor is already safe: g*_sim ≤ gmin, and the bracket is open below.
    all(safe) && return done(G[1], true, NaN, G[1], NaN, P[1])

    # `something`, not the bare `findlast`: `all(safe)` has already returned, so
    # the index exists, and saying so keeps `j` an `Int` rather than a Union.
    j = something(findlast(!, safe))    # last unsafe probe; safe from j+1 up
    lo, hi = G[j], G[j + 1]
    blo, bhi = P[j], P[j + 1]

    maxiter = ceil(Int, log2((hi - lo) / tol)) + 2
    for _ in 1:maxiter
        hi - lo > tol || break
        mid = lo + (hi - lo) / 2        # not (lo+hi)/2: no cancellation at large g
        b = probe!(mid)
        if b ≤ 1.0
            hi, bhi = mid, b
        else
            lo, blo = mid, b
        end
    end
    return done(hi, true, lo, hi, blo, bhi)
end

"""
    threshold_gap(m, cfg, course, pop, wc, spec; gmin, gmax, tol, nprobe, seed, at, kwargs...)

The paper's seed-specific remediation threshold,

> `g*_sim(x_b; ω) = min{ g : no window of length Δt_min^hard sees ≥ n_hard(x_b)
> crossings, under gap g }`,

computed by bisection on the predicate `B_max(g) ≤ 1` with the population `pop`
and the assignment seed held fixed, so that `g` is the only thing that varies.

`at = nothing` reads the whole course (the general constraint's event);
`at = x_b` reads one pinch point, which is what the displayed definition above
actually says. Extra keywords go to [`assign_start`](@ref).

# What this is for, and what it is not

> `g*_sim(x_b)` is computed once, before the optimization, and is used in
> Section 6 as the starting gap and as a diagnostic, **not as a constraint**:
> whether a given pair of waves meets at `x_b` depends on `K`, `q` and `g`
> together, so no single scalar from one reference configuration is a valid
> floor for all of them. The enforcement at each evaluated `θ` is the chance
> constraint [`exceedance_probability`](@ref).

The paper then takes an upper quantile over seeds,
`g*_sim(x_b) = inf{g : P_ω[g*_sim(x_b;ω) ≤ g] ≥ 1 - ε_h}`, which is this
function run over a batch of seeds and reduced by `quantile(gs, 1 - ε_h)`. That
reduction is one line at the call site and is deliberately not wrapped here: the
batch is also where a caller must decide what to do with the seeds that return
`found = false`, and a wrapper that silently dropped them would report a
quantile of a conditional distribution as if it were the unconditional one.

# Defaults

- `gmin = 0`, not `ObjectiveSpec.gmin`. `g*_sim` is a pre-optimisation
  diagnostic and must be able to report that no gap at all is needed.
- `gmax = 600` s, wider than the `ObjectiveSpec` envelope's 400 s, so that the
  sweep reports "no gap in range works" rather than silently clipping at the
  optimiser's own bound.
- `tol = 1` s. `g` is continuous in this formulation, but it configures a start
  schedule an organiser sets to the second, so resolving below 1 s refines a
  number below the granularity of the decision it feeds — and below
  `SimConfig.dt` (0.4 s by default) the predicate is not resolved by the
  integrator either.
"""
function threshold_gap(m::ModelSpec, cfg::SimConfig, course::Course, pop::Population,
                       wc::WaveConfig, spec::CrossingSpec;
                       gmin::Real = 0.0, gmax::Real = 600.0,
                       tol::Real = 1.0, nprobe::Integer = 5,
                       seed::Integer = 1234, at::Union{Nothing,Real} = nothing,
                       delaying_window::Symbol = :vital_space, kwargs...)
    wc.K ≥ 2 ||
        throw(ArgumentError("a gap sweep needs at least two waves; K = 1 has no gap, " *
                            "so every value of g would give the same race"))
    return threshold_gap(g -> _bmax_at_gap(m, cfg, course, pop, wc, spec, g;
                                           seed, at, delaying_window, kwargs...);
                         gmin, gmax, tol, nprobe)
end

"""
    wilson_interval(k, n; level = 0.95) -> (lower, upper)

The Wilson score interval for a binomial proportion `k/n`.

**Not the normal (Wald) interval**, and the difference is not academic here. The
quantity estimated is `P(B_max > 1)`, which an organiser wants to be small; the
runs that matter most are therefore exactly those with `k = 0`, where the Wald
interval is `0 ± 1.96·√(0/n) = [0, 0]` — it claims the probability is known to
be exactly zero from any number of clean races, which is false for every finite
`n`. The same degeneracy occurs at `k = n`.

The Wilson interval inverts the score test instead of the Wald test, giving

    centre = (k + z²/2)/(n + z²),   half = z/(n + z²) · √(k(n-k)/n + z²/4),

which at `k = 0` returns `[0, z²/(n+z²)]` and at `k = n` returns
`[n/(n+z²), 1]`: both degenerate at the right endpoint only, and both carry the
`O(1/n)` width they should.

# Two properties, proved rather than asserted

*The interval always contains `p̂ = k/n`.* Writing `w = z²/(n+z²) ∈ (0,1)`, the
centre is the convex combination `centre = (1-w)·p̂ + w·(1/2)`, so
`|centre - p̂| = w·|1/2 - p̂| ≤ w/2`. The half-width obeys
`half = (z/(n+z²))·√(n p̂(1-p̂) + z²/4) ≥ (z/(n+z²))·(z/2) = w/2`. Hence
`|centre - p̂| ≤ half`, which is the claim. ∎

*It is contained in `[0,1]`.* At the extremes this is the computation above; in
between, `centre ± half` is monotone in `p̂` and attains its extremes there. The
`clamp` in the code is therefore a guard against floating-point drift at the
endpoints, not a correction.

`level` is the two-sided confidence level; `z` is the corresponding normal
quantile, computed rather than hard-coded, so that `level` is a real parameter
and `1.96` never appears as a magic number.
"""
function wilson_interval(k::Integer, n::Integer; level::Real = 0.95)
    n ≥ 1 || throw(ArgumentError("need at least one trial, got n = $n"))
    0 ≤ k ≤ n || throw(ArgumentError("need 0 ≤ k ≤ n, got k = $k and n = $n"))
    0 < level < 1 || throw(ArgumentError("level must lie in (0,1), got $level"))
    z = quantile(Normal(), 1 - (1 - level) / 2)
    z2 = z^2
    denom = n + z2
    centre = (k + z2 / 2) / denom
    half = (z / denom) * sqrt(k * (n - k) / n + z2 / 4)
    # The two endpoint identities are exact in real arithmetic — at `k = 0`,
    # `centre = half = z²/(2(n+z²))`, and at `k = n`, `centre + half = 1` — but
    # the floating-point evaluation misses them by an ulp at small `n` (at
    # `n = 1` the upper limit came out `1 - eps/2`). They are enforced rather
    # than rounded to, because "this interval reaches 1" is a statement the
    # caller may test, and an ulp of drift would make it false.
    return (lower = k == 0 ? 0.0 : clamp(centre - half, 0.0, 1.0),
            upper = k == n ? 1.0 : clamp(centre + half, 0.0, 1.0))
end

"""
    ExceedanceEstimate

A Monte-Carlo estimate of one of §6's two chance constraints, with its interval.

- `p`              : the point estimate `k/n`
- `lower`, `upper` : the Wilson score interval at `level`
- `nexceed`, `nseeds` : `k` and `n`
- `level`          : the confidence level of the interval
- `n_truncated`    : runners still on course at `cfg.endtime`, summed over
                     replicates. **Non-zero invalidates the estimate**: a
                     truncated race loses crossings and reads as safer
- `seeds`          : the realisations `ω` used, so the estimate is reproducible
                     and so two configurations can be compared on the same block
- `bmaxes`         : each replicate's `B_max`, kept so that the constraint can be
                     re-read at another threshold, and so that a degenerate
                     sweep (every replicate identical) is visible rather than
                     hidden behind a proportion

A constraint `P(B_max > 1) ≤ ε` is met at confidence `level` when
`upper ≤ ε`, and violated when `lower > ε`; between the two the replicate count
does not resolve it. Reporting `p` alone against `ε` is the mistake the interval
exists to prevent.
"""
struct ExceedanceEstimate
    p::Float64
    lower::Float64
    upper::Float64
    nexceed::Int
    nseeds::Int
    level::Float64
    n_truncated::Int
    seeds::Vector{Int}
    bmaxes::Vector{Float64}
end

Base.show(io::IO, e::ExceedanceEstimate) =
    print(io, "ExceedanceEstimate(P(Bmax>1) = ", round(e.p; digits = 3),
          ", ", Int(round(100 * e.level)), "% CI [", round(e.lower; digits = 3),
          ", ", round(e.upper; digits = 3), "], ", e.nexceed, "/", e.nseeds, ")")

"""
    exceedance_probability(m, cfg, course, N, wc, spec; nseeds, seed0, at, level, kwargs...)

The chance constraints of §6, estimated by Monte-Carlo replication:

> `P(∃ x,t : a Δt_min^hard window at candidate x sees ≥ n_hard(x) crossings) ≤ ε`,
> `P(B_max(x_b) > 1) ≤ ε_b`,
>
> at tolerances `ε, ε_b` the organizer is willing to accept; both are estimated
> via Monte-Carlo replication and handled probabilistically, since they concern
> the probability of an event across random runner profiles and mixing
> assignments, not a single worst-case configuration.

`at = nothing` gives the first (the event anywhere on the course, `B_max > 1`);
`at = x_b` gives the second (that event at one pinch point). They are the same
estimator over a different reduction of the same race, which is why one function
serves both.

# The field is redrawn per replicate, and that is the whole point

> Each Monte-Carlo replicate must redraw the full set of trajectories: `ω`
> governs the runner profiles as well as the wave assignment, so varying only
> the assignment seed at zero mixing returns the same race every time.

This takes the field **size** `N`, not a `Population`, precisely so that a fixed
field cannot be passed in. Each replicate draws both the population and the
start assignment from `Xoshiro(ω)`. Fixing the population instead makes the
replicates deterministic copies of one another at `mixing = 0` — `assign_start`
consumes no randomness there — so `p` collapses to `0` or `1`, the interval
becomes a statement about `n` identical observations, and nothing warns that it
happened. `bmaxes` is retained so that the degeneracy is visible if it ever
recurs.

Contrast [`bmax_at_gap`](@ref) and [`threshold_gap`](@ref), which take a
`Population` and hold it fixed on purpose: there the gap is the variable and the
field is nuisance; here the field IS the variable.

# Defaults

- `nseeds = 100`. With `k = 0` the Wilson upper limit is `z²/(n+z²)`, so
  certifying `ε = 0.05` at 95 % confidence from a clean run needs
  `n ≥ 19z² ≈ 73`; `100` is the round number above that, and anything much
  smaller cannot certify the paper's own tolerance however many clean races
  it sees.
- `seed0 = 1`, so replicates are `1:nseeds` for every configuration — common
  random numbers, matching [`saa`](@ref). Across configurations this is what
  makes the paired difference in exceedance the low-variance statistic; passing
  a different block per configuration discards that.
"""
function exceedance_probability(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer,
                                wc::WaveConfig, spec::CrossingSpec;
                                nseeds::Integer = 100, seed0::Integer = 1,
                                at::Union{Nothing,Real} = nothing, level::Real = 0.95,
                                delaying_window::Symbol = :vital_space, kwargs...)
    nseeds ≥ 1 || throw(ArgumentError("need at least one replicate, got nseeds = $nseeds"))
    N ≥ 1 || throw(ArgumentError("need at least one runner, got N = $N"))
    seeds = collect(Int, seed0:(seed0 + nseeds - 1))
    bs = Vector{Float64}(undef, length(seeds))
    ntrunc = 0
    @inbounds for (j, s) in enumerate(seeds)
        pop = sample_population(Xoshiro(s), N)
        st  = assign_start(Xoshiro(s), pop, wc, course; kwargs...)
        b, u = _race_peak(m, cfg, course, pop, st, spec, at, delaying_window)
        bs[j] = b
        ntrunc += u
    end
    # Strictly `> 1`, matching the paper's own statement of the event. B is
    # a ratio with a mean crossing speed in its denominator, so {B = 1} exactly
    # is a floating-point coincidence of measure zero; `congested` uses `≥ 1`
    # because a detector should flag a candidate that reaches its threshold.
    k = count(>(1.0), bs)
    ci = wilson_interval(k, length(seeds); level)
    return ExceedanceEstimate(k / length(seeds), ci.lower, ci.upper,
                              k, length(seeds), Float64(level), ntrunc, seeds, bs)
end
