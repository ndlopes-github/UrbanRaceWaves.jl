# The two uses of this package for a race organizer, one function each:
#
#   simulate_plan   score a given departure plan, and keep the race it ran so it
#                   can be drawn (the forward problem of the paper);
#   compute_plan    compute a plan by simulated annealing run from several starts
#                   (the inverse problem: the method of §6, as run in §7).
#
# Nothing here is a new model or a new numerical method. Both are thin layers
# over `evaluate`, `saa` and `anneal`, and their defaults are the settings of the
# paper's runs: the law as stated, the published field, N = 10⁴, the K = 1
# reference on seed 1, scoring on seeds 1:8 and on fresh seeds 9:16, and
# annealing chains of 200 proposals on the schedule of §7. What they add is what
# an organizer needs and a research script does not supply: inputs read from
# plain files, a law that no default can silently change, and reports that say
# in words what each number is.

# --------------------------------------------------------------------------
# The law, the numerics and the field
# --------------------------------------------------------------------------

"""
    stated_law() -> ModelSpec{Enriched}

The enriched law as the paper states it: the continuous kernel (ramp
`ℓ_b = 0.5` m), the delay fade (`W = 0.01` m/s), the momentum taking over at the
start line, and each wave's start speed the median speed of its runners.

`ModelSpec(Enriched())` on its own defaults is **not** this law: it is the
hard-edged law with the earlier start, which every run before 14 October 2026
used, kept bit for bit so that old journals replay. The two entry points
therefore take their law from here, never from the defaults.
"""
stated_law() = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01,
                         pace_from_line = true, wave_start_median = true)

"""
    paper_law() -> ModelSpec{Enriched}

The speed law of the paper, and the default of [`simulate_plan`](@ref) and
[`compute_plan`](@ref): the plateau kernel (reach `d_K = 5.5` m, front taper
`ℓ_f = 2.5` m, back ramp `ℓ_b = 0.5` m), the delay fade (`W = 0.01` m/s), no
momentum, the start speed acting up to the start line, and each wave's start
speed the median speed of its runners.

`ModelSpec(Enriched())` on its own defaults is **not** this law: the field
defaults of `ModelSpec` are those of earlier versions of the model, kept so that
their records replay. Take the law from here.
"""
paper_law() = ModelSpec(Enriched(); kernel_ramp = 0.5, delay_fade = 0.01,
                        pace_from_line = true, wave_start_median = true,
                        memory_length = 0.0, kernel_reach = 5.5, kernel_taper = 2.5)

"""
    paper_objective() -> ObjectiveSpec

The objective of the paper: weights `α = (0.25, 0.15, 0.30, 0.10, 0.20)` on time
lost, span, safety, wave count and proximity, at most `K_max = 7` waves, a
horizon `T_max = 10 800` s and gaps in `[15, 400]` s. `K_max` bounds the number
of waves and is also the denominator of the wave term, `(K − 1)/(K_max − 1)`.
"""
paper_objective() = ObjectiveSpec(alpha = (0.25, 0.15, 0.30, 0.10, 0.20), Kmax = 7, Tmax = 10_800.0)

"""
    paper_crossings() -> CrossingSpec

The crowding criterion of the paper: a start zone of 500 m, inside which the
peak crossing intensity is not read, and the window speed taken as the harmonic
mean of the crossing speeds. The 500 m suit the paper's 10 km courses; for a
much shorter course pass `CrossingSpec(x_start = ..., harmonic_speed = true)`.
"""
paper_crossings() = CrossingSpec(x_start = 500.0, harmonic_speed = true)

"""
    organizer_config(spec = ObjectiveSpec()) -> SimConfig

The numerics of the paper's runs (step 0.4 s, diagnostics every 4 s), with
the integrator's horizon at `spec.Tmax + (spec.Kmax - 1) * spec.gmax`, 18 000 s
at the defaults.

The horizon is a numerical limit, so it must never decide anything.
`within_horizon` refuses a plan whose gaps plus the one-wave span would overrun
it, and the gaps sum to at most `(Kmax - 1) * gmax`. With this horizon that
guard can bind only if the field started as one wave already overruns the
organizer's own closure window `Tmax`. The runs used 12 000 s, enough on their
10 km course. A race that finishes inside both horizons gives the same numbers
under either: the time loop stops once every runner has finished.
"""
organizer_config(spec::ObjectiveSpec = ObjectiveSpec()) =
    SimConfig(endtime = spec.Tmax + (spec.Kmax - 1) * spec.gmax, sample_every = 4.0)

"""
    FinishTimeField(counts, first_bin, distance_m; bin_edge = :left)

A runner field drawn the way the paper draws its own.
- **Speeds.** Each runner's flat speed comes by inverse-transform sampling from a
  histogram of finishing times over `distance_m` metres: `counts[k]` runners in
  `[first_bin + k - 1, first_bin + k)` minutes (see
  [`finish_time_quantile`](@ref) for `bin_edge`).
- **Slopes.** Each runner's slope sensitivity is uniform on `[-13, -3]`, and it
  serves climbs and descents alike.
- **Steady pacing.** Every runner holds a steady pace: wrap the field in a
  [`PacedField`](@ref) to draw the paper's pacing types.

Called as `field(rng, n)`, it returns a [`Population`](@ref) of `n` runners. That
is the sampler form `evaluate` and `saa` take, and their seeds then give
different fields.

[`published_field`](@ref) is this with the published histogram;
[`finish_time_field`](@ref) builds one from a list of finishing times.
"""
struct FinishTimeField
    counts::Vector{Int}
    first_bin::Float64
    distance_m::Float64
    bin_edge::Symbol

    function FinishTimeField(counts::AbstractVector{<:Integer}, first_bin::Real,
                             distance_m::Real; bin_edge::Symbol = :left)
        isfinite(distance_m) && distance_m > 0 ||
            throw(ArgumentError("the distance the finishing times are for must be positive, " *
                                "got $distance_m m"))
        # validates the histogram and the convention, as sampling would
        finish_time_quantile(; bin_edge, counts, first_bin)
        return new(collect(Int, counts), Float64(first_bin), Float64(distance_m), bin_edge)
    end
end

function (f::FinishTimeField)(rng::AbstractRNG, n::Integer)
    p = sample_population(rng, n; distance_m = f.distance_m, bin_edge = f.bin_edge,
                          counts = f.counts, first_bin = f.first_bin)
    # One slope coefficient for climbs and descents, as in five of the paper's six
    # runs: sample_population leaves the downhill one at zero, and under the
    # enriched law a runner would then never speed up downhill.
    p.slope_down_lin .= p.slope_up_lin
    return p
end

"""
    speed_moments(f::FinishTimeField) -> (mean, sd)

The moments of the flat speeds `f` draws, the standardisation of its pacing types:
`μ, s = speed_moments(f); PacedField(f, PacingSpec(mean_speed = μ, sd_speed = s))`
draws `f` with the paper's pacing types.
"""
speed_moments(f::FinishTimeField) =
    speed_moments(; distance_m = f.distance_m, bin_edge = f.bin_edge, counts = f.counts,
                  first_bin = f.first_bin)

Base.show(io::IO, f::FinishTimeField) =
    print(io, "FinishTimeField(", sum(f.counts), " finishing times over ",
          round(f.distance_m / 1000; digits = 3), " km, ", length(f.counts),
          " one-minute bins from ", f.first_bin, " min, bin_edge = :", f.bin_edge, ")")

"""
    published_field() -> FinishTimeField

The field of the paper's runs: the published finishing-time histogram of the
2015 São Silvestre de Lisboa (10 000 runners over 10 km), sampled under the
published `:left` convention. It draws, seed for seed, the same field as the
`eqpop` sampler of `scripts/paper/populations.jl`.
"""
published_field() = FinishTimeField(FINISH_TIME_COUNTS, FINISH_TIME_FIRST_BIN, 10_000.0;
                                    bin_edge = :left)

"""
    paper_field(base = published_field()) -> PacedField

The field of the paper's runs: `base` with the pacing types, drift scale
`σ_δ = 0.031`, the pace of each runner standardized by the moments of the
speeds `base` draws. With the default it draws, seed for seed, the field
`paced0.031:eqpop` of `scripts/paper/populations.jl`.
"""
function paper_field(base::FinishTimeField = published_field())
    μ, s = speed_moments(base)
    return PacedField(base, PacingSpec(mean_speed = μ, sd_speed = s, sigma = 0.031))
end

"""
    finish_time_field(times_s; distance_m, bin_edge = :mid) -> FinishTimeField

A field from a list of finishing times in seconds over `distance_m` metres, for
example a previous edition's results.
- **Binning.** The times are counted in one-minute bins, the resolution of the
  published histogram, from the first minute anyone finished to the last.
- **Sampling.** Speeds are then drawn exactly as the published field's are.
  An empty bin inside the range is allowed.

`bin_edge` defaults to `:mid`, the better estimator of the underlying
distribution (see [`finish_time_quantile`](@ref)). `:left`, the published
convention, reads every finishing time up to a minute early. Use it only to
reproduce results made with the published field.
"""
function finish_time_field(times_s::AbstractVector{<:Real}; distance_m::Real,
                           bin_edge::Symbol = :mid)
    isempty(times_s) && throw(ArgumentError("no finishing times given"))
    all(t -> isfinite(t) && t ≥ 60, times_s) ||
        throw(ArgumentError("finishing times must be finite and at least one minute, in " *
                            "seconds; the smallest given is $(minimum(times_s))"))
    minutes = [floor(Int, t / 60) for t in times_s]
    lo, hi = extrema(minutes)
    counts = zeros(Int, hi - lo + 1)
    for mm in minutes
        counts[mm - lo + 1] += 1
    end
    return FinishTimeField(counts, Float64(lo), distance_m; bin_edge)
end

"""
    equal_waves(K, gap) -> WaveConfig

`K` waves of equal shares of the field, with every gap `gap` seconds. The
original paper's plans are of this form, three waves at 1, 120 or 300 s on
design 3.

For unequal waves use [`from_fractions`](@ref), which takes the shares in any
units, e.g. `from_fractions([40, 35, 25], [60, 60])`.
"""
function equal_waves(K::Integer, gap::Real)
    K ≥ 1 || throw(ArgumentError("need at least one wave, got K = $K"))
    K == 1 && return WaveConfig(1)
    return WaveConfig(K, [r / K for r in 1:(K - 1)], fill(Float64(gap), K - 1))
end

"""
    paired_difference(a::SAAEstimate, b::SAAEstimate) -> (Δ, se)

The mean of `J_a − J_b` over the seeds both were scored on, and its standard
error. Under common random numbers this is the right test of whether two plans
differ; the standard errors of `a` and `b` separately are not.

Two plans are told apart in this package's reports when `|Δ| > 2 se`, the
paper's criterion.
"""
function paired_difference(a::SAAEstimate, b::SAAEstimate)
    a.seeds == b.seeds ||
        throw(ArgumentError("paired differences need the same seeds; got $(a.seeds) and $(b.seeds)"))
    d = [x.J - y.J for (x, y) in zip(a.terms, b.terms)]
    M = length(d)
    μ = sum(d) / M
    se = M < 2 ? 0.0 : sqrt(sum((x - μ)^2 for x in d) / (M * (M - 1)))
    return (μ, se)
end

# Run `f` on every item, on separate tasks when asked. The items handed to the
# tasks share nothing mutable (callers pass each its own copy of the course and
# the field), so a parallel run computes what a serial one does.
function _map_tasks(f, xs, parallel::Bool)
    parallel || return map(f, xs)
    tasks = [Threads.@spawn f(x) for x in xs]
    return map(fetch, tasks)
end

_slug(s::AbstractString) = (t = lowercase(replace(s, r"[^A-Za-z0-9]+" => "_"));
                            strip(t, '_') |> String)

# --------------------------------------------------------------------------
# Use 1: simulate a given plan
# --------------------------------------------------------------------------

"""
    PlanReport

What [`simulate_plan`](@ref) returns: a plan's score over several seeds, and one
of its races kept whole for the figures.

- `plan`, `course`, `N`, `mixing`: what was simulated. `mixing` is the share of
  runners asked to start in a wave other than their own.
- `exchange`, `realized_mixing`: how that scenario lands on this plan, as the
  number of runners exchanged between every pair of waves and the share then
  actually displaced. The exchange is a multiple of 5 and is capped by the
  smallest wave, so the realized share can fall short of the one asked for.
- `feasibility`: whether the plan lies inside the paper's search domain.
  A plan outside it is simulated all the same.
- `score`: the objective's terms on every seed, its mean `J` and the standard
  error. `reference` holds the denominators: the same field started as one wave.
- `seed`, `population`, `start`, `race`, `free`, `crossings`: one race in full,
  identical to the one scored on that seed. `free` is the same race with no
  crowding, so `race.net_time .- free.net_time` is each runner's time lost.
- `law`, `cfg`, `spec`, `xspec`, `field`: the settings, so the race can be
  re-run, for example by [`animate_plan`](@ref).
"""
struct PlanReport
    plan::WaveConfig
    course::Course
    N::Int
    mixing::Float64
    exchange::Int
    realized_mixing::Float64
    feasibility::Feasibility
    law::ModelSpec
    cfg::SimConfig
    spec::ObjectiveSpec
    xspec::CrossingSpec
    field::Any
    reference::ObjectiveReference
    score::SAAEstimate
    seed::Int
    population::Population
    start::StartAssignment
    race::RaceRun
    free::RaceRun
    crossings::CrossingField
end

"""
    simulate_plan(plan; course, field, N, mixing, seeds, ...) -> PlanReport

Score a departure plan, the forward problem: simulate it on every seed in
`seeds`, each a different draw of the field, and return the objective term by
term with one race kept whole.

`plan` is a [`WaveConfig`](@ref): `K` waves, the shares of the field (fastest
first), and the gaps. A gap is timed from the last runner of one wave crossing
the start line to the next wave's start. [`equal_waves`](@ref) and
[`from_fractions`](@ref) build one.

Keywords, with the paper's settings as defaults:
- `course = silvestre_course()`: published design 3, or any [`Course`](@ref)
  ([`read_course`](@ref) reads one from a file)
- `field = paper_field()`: who runs, a sampler `(rng, n) -> Population`;
  [`finish_time_field`](@ref) builds one from finishing times
- `N = 10_000`: runners
- `mixing = 0.0`: share of runners starting in a wave other than their own
- `seeds = 1:8`: the draws of the field to average over; `detail_seed`, the one
  whose race is kept (the first by default)
- `law = paper_law()`, `spec = paper_objective()`, `cfg = organizer_config(spec)`,
  `xspec = paper_crossings()`: the law, the objective, the numerics and the
  crowding criterion
- `reference`: the one-wave reference, if already computed for this course,
  field and `N`; otherwise it is computed on `reference_seed = 1`
- `parallel = Threads.nthreads() > 1`: simulate the seeds on separate threads

Cost: two races per seed, with and without crowding, about 80 s together at
`N = 10⁴` on one core, plus as much again for the reference. With `seeds = 1:8`
that is about 12 min on one core, or under 3 min on 8 threads.
"""
function simulate_plan(plan::WaveConfig;
                       course::Course = silvestre_course(),
                       field = paper_field(),
                       N::Integer = 10_000,
                       mixing::Real = 0.0,
                       seeds::AbstractVector{<:Integer} = 1:8,
                       detail_seed::Union{Nothing,Integer} = nothing,
                       law::ModelSpec = paper_law(),
                       spec::ObjectiveSpec = paper_objective(),
                       cfg::SimConfig = organizer_config(spec),
                       xspec::CrossingSpec = paper_crossings(),
                       reference::Union{Nothing,ObjectiveReference} = nothing,
                       reference_seed::Integer = 1,
                       parallel::Bool = Threads.nthreads() > 1)
    isempty(seeds) && throw(ArgumentError("need at least one seed"))
    allunique(seeds) || throw(ArgumentError("seeds must be distinct, got $(collect(seeds))"))
    detail_seed = something(detail_seed, first(seeds))   # here, once seeds is known to be non-empty
    N ≥ 1 || throw(ArgumentError("need at least one runner, got N = $N"))
    0 ≤ mixing < 1 || throw(ArgumentError("mixing is a share of the field in [0, 1), got $mixing"))
    # Float64 always: a journal's fingerprint prints the value as given, and the
    # scripts give a Float64, so an integer 0 would refuse their journals.
    mixing = Float64(mixing)

    ref = reference === nothing ?
          objective_reference(law, cfg, course, N, xspec, spec; seed = reference_seed,
                              population = field, mixing) : reference
    ref.N == N || throw(ArgumentError("the reference was computed for N = $(ref.N), not $N"))
    isfinite(ref.T_span) ||
        throw(ArgumentError("the field started as one wave did not finish inside the " *
                            "integrator's horizon of $(cfg.endtime) s; raise spec.Tmax"))

    # The kept race is simulated with the others, never separately, so it is the
    # race that was scored on its seed.
    order = detail_seed in seeds ? collect(Int, seeds) : vcat(collect(Int, seeds), Int(detail_seed))
    runs = _map_tasks(order, parallel) do s
        _evaluate_race(law, cfg, deepcopy(course), N, plan, spec, ref, xspec;
                       seed = s, population = deepcopy(field), mixing)
    end
    nunf = sum(d.terms.n_unfinished for d in runs)
    nunf == 0 ||
        throw(ArgumentError("$nunf runner-races did not finish inside the integrator's " *
                            "horizon of $(cfg.endtime) s; raise spec.Tmax or shorten the gaps"))
    ts = [runs[i].terms for i in eachindex(seeds)]
    d = runs[findfirst(==(detail_seed), order)]
    mix = mixture_for(plan, N, mixing)
    return PlanReport(plan, course, Int(N), Float64(mixing), mix[2], mix[3],
                      feasible(plan, spec, N), law, cfg, spec, xspec, field, ref,
                      _saa_estimate(ts, seeds), Int(detail_seed), d.population, d.start,
                      d.race, d.free, d.crossings)
end

"""
    time_lost(r::PlanReport) -> Vector{Float64}

Each runner's time lost to crowding in the kept race, in seconds: their net time
in the race less their net time in the same race with no crowding.
"""
time_lost(r::PlanReport) = r.race.net_time .- r.free.net_time

# Wave sizes as started (after any mixing), start speeds and departures of the
# kept race.
_started_sizes(r::PlanReport) = [count(==(w), r.start.wave) for w in 1:r.plan.K]
_start_speeds(r::PlanReport) =
    [(i = findfirst(==(w), r.start.wave); i === nothing ? NaN : r.start.max_start_speed[i])
     for w in 1:r.plan.K]
_departures(r::PlanReport) = isempty(r.race.wave_departure) ? departure_times(r.plan) :
                             r.race.wave_departure

"""
    wave_summary(r::PlanReport) -> NamedTuple

The kept race wave by wave, as vectors of length `K`:
- `wave`;
- `share`: the plan's share of the field;
- `runners`: as started, after any mixing;
- `gap_before`: in s, `NaN` for the first wave;
- `start_speed`: the wave's cap on speed before the start line, in m/s;
- `departure`: when the wave started, in s after the gun;
- `mean_time_lost`: in s, over the wave's runners.
"""
function wave_summary(r::PlanReport)
    K = r.plan.K
    sz = _started_sizes(r)
    lost = time_lost(r)
    return (wave = collect(1:K), share = wave_shares(r.plan), runners = sz,
            gap_before = vcat(NaN, r.plan.g), start_speed = _start_speeds(r),
            departure = collect(Float64, _departures(r)),
            mean_time_lost = [sz[w] == 0 ? NaN : sum(lost[r.start.wave .== w]) / sz[w]
                              for w in 1:K])
end

function _hms(t::Real)
    isfinite(t) || return "—"
    s = round(Int, t)
    return s ≥ 3600 ? @sprintf("%d:%02d:%02d", s ÷ 3600, (s % 3600) ÷ 60, s % 60) :
                      @sprintf("%d:%02d", s ÷ 60, s % 60)
end

_mean_se(xs) = (μ = sum(xs) / length(xs);
                se = length(xs) < 2 ? 0.0 : sqrt(sum((x - μ)^2 for x in xs) / (length(xs) * (length(xs) - 1)));
                (μ, se))

Base.show(io::IO, r::PlanReport) =
    print(io, "PlanReport(", r.plan, ", J = ", round(r.score.J; digits = 4), " ± ",
          round(r.score.stderr; digits = 4), " over ", r.score.M, " seeds)")

function Base.show(io::IO, ::MIME"text/plain", r::PlanReport)
    K = r.plan.K
    println(io, "Plan of ", K, K == 1 ? " wave" : " waves", " on ", repr(r.course.name), " (",
            round(racedistance(r.course) / 1000; digits = 2), " km), ", r.N, " runners")
    if r.mixing > 0
        @printf(io, "Mixing: %.1f %% asked, %.1f %% realized (%d runners exchanged per pair of waves)\n",
                100r.mixing, 100r.realized_mixing, r.exchange)
    else
        println(io, "Mixing: none, every runner starts in their own wave")
    end
    println(io, "Inside the paper's search domain: ",
            r.feasibility.ok ? "yes" : "no (" * join(r.feasibility.reasons, "; ") * ")")
    sz, sp, dep = _started_sizes(r), _start_speeds(r), _departures(r)
    sh = wave_shares(r.plan)
    println(io, "\n  wave    share   runners   start speed   departs (seed ", r.seed, ")")
    for w in 1:K
        @printf(io, "  %-4d %6.1f %%  %8d   %6.2f m/s   %10s\n", w, 100sh[w], sz[w], sp[w], _hms(dep[w]))
    end
    K > 1 && println(io, "  gaps: ", join((@sprintf("%.0f s", g) for g in r.plan.g), ", "),
                     ", each from a wave's last runner crossing the start line to the next wave's start")
    ts = r.score.terms
    lost, span, B = (_mean_se([getfield(t, f) for t in ts]) for f in (:T_lost, :T_span, :Bmax))
    xw = bmax_location(r.crossings)
    println(io, "\nMean over ", r.score.M, " draws of the field (± standard error):")
    @printf(io, "  time lost to crowding, per runner   %7.1f ± %.1f s\n", lost...)
    @printf(io, "  event span, gun to last finisher    %7s ± %.0f s\n", _hms(span[1]), span[2])
    @printf(io, "  worst crowding B_max                %7.2f ± %.2f   (1 = the danger density; seed %d: worst at %.2f km)\n",
            B..., r.seed, xw / 1000)
    @printf(io, "  objective J                         %7.4f ± %.4f\n", r.score.J, r.score.stderr)
    tv = [_mean_se([term_vector(t)[k] for t in ts])[1] for k in 1:5]
    @printf(io, "    terms against the field started as one wave: time lost %.3f, span %.3f, safety %.3f, waves %.3f, proximity %.3f\n",
            tv...)
    @printf(io, "    weights: %.2f, %.2f, %.2f, %.2f, %.2f", r.spec.alpha...)
end

# --------------------------------------------------------------------------
# Use 2: compute the plan
# --------------------------------------------------------------------------

"""
    ChainResult

One annealing chain of [`compute_plan`](@ref): its name, its start and its own
random seed, the annealing result, and its best plan scored on the selection
seeds and on the fresh ones.
"""
struct ChainResult
    name::String
    start::WaveConfig
    seed::Int
    anneal::SAResult
    selection::SAAEstimate
    fresh::SAAEstimate
end

"""
    PlanSearch

What [`compute_plan`](@ref) returns.

- `chains`: every chain, sorted by `J` on the selection seeds, best first.
  [`best_plan`](@ref) is the first chain's plan. [`equivalent_plans`](@ref) lists
  the plans the selection seeds cannot tell apart from it.
- `comparators`: `(name, plan, selection, fresh)` for each plan the result is
  measured against: the starting plans and any passed as `compare`. Each is
  scored in the same mixing scenario.
- `reference` and the settings, as in [`PlanReport`](@ref).
"""
struct PlanSearch
    chains::Vector{ChainResult}
    comparators::Vector{Tuple{String,WaveConfig,SAAEstimate,SAAEstimate}}
    reference::ObjectiveReference
    course::Course
    N::Int
    mixing::Float64
    field::Any
    law::ModelSpec
    cfg::SimConfig
    spec::ObjectiveSpec
    xspec::CrossingSpec
end

"""
    best_plan(s::PlanSearch) -> WaveConfig

The plan to report: the best chain's plan on the selection seeds.
"""
best_plan(s::PlanSearch) = s.chains[1].anneal.best

"""
    equivalent_plans(s::PlanSearch) -> Vector{ChainResult}

The chains whose plans the selection seeds cannot tell apart from the best:
`|Δ| ≤ 2 se` in the paired difference. The objective does not pin the number of
waves down, so these can have different `K`. They are alternatives an organizer
can choose among on other grounds.
"""
function equivalent_plans(s::PlanSearch)
    b = s.chains[1].selection
    return [c for c in s.chains[2:end]
            if (d = paired_difference(c.selection, b); abs(d[1]) ≤ 2d[2])]
end

"""
    compute_plan(; course, field, N, mixing, starts, chain_seeds, ...) -> PlanSearch

Compute a departure plan, the inverse problem: minimize the objective by
simulated annealing, run as several independent chains from different starts,
and report the best chain's plan with the others for comparison. This is the
method of the paper's §6 as run in §7.

**Why several starts.** With mixing, the objective has a closed-gap basin and a
long-gap one. A chain started in one rarely crosses to the other: in the
paper's runs at 20 and 30 % mixing the best plans came only from chains
started from long gaps. One chain is not always enough even then; at 30 % one of
three long-gap chains found the best plan. More chains, from both starts, are
the remedy.

**What is reported.**
- Each chain's best plan is rescored on `selection_seeds = 1:8`, and the plan
  reported is the best there.
- It is scored again on `fresh_seeds = 9:16`, which no chain saw. Selecting on
  the first set biases its own margin; the fresh set does not.
- Plans not separated from the best are listed too (see
  [`equivalent_plans`](@ref)).

Keywords, with the paper's settings as defaults:
- `course`, `field`, `N`, `mixing`, `law`, `spec`, `cfg`, `xspec`,
  `reference_seed`: as in [`simulate_plan`](@ref)
- `starts`: name ⇒ plan pairs, one chain per start and seed. The default is
  three equal waves with closed gaps (`spec.gmin`) and with 300 s gaps, the two
  starts of the paper's runs
- `chain_seeds = [20260928]`: each chain's own random seed, the runs' seed by
  default. Add seeds for more chains
- `iterations = 200` and `anneal_options`: proposals per chain and the rest of
  the schedule, `M0 = 2, Mmax = 6, T0 = 0.05, eta = 0.97, anneal_at = 0.3`
- `compare`: further name ⇒ plan pairs to measure the result against, such as
  the plan used last year. The starting plans are measured too, unless
  `compare_starts = false`. Each comparison plan costs two races per seed
- `journal_dir`: a directory to keep one journal per chain in. A run killed
  part-way and restarted with the same arguments then resumes where it stopped,
  and the journals log every evaluation
- `parallel = Threads.nthreads() > 1`: run the chains on separate threads
  (start Julia with `-t n`); the result does not depend on it
- `progress = stdout`: where to report each chain's start and end, or `nothing`

**Cost.** At `N = 10⁴` under the stated law a chain took 14 to 23 h on one
core in the paper's runs. Chains run in parallel when Julia has the
threads.
"""
function compute_plan(; course::Course = silvestre_course(),
                      field = paper_field(),
                      N::Integer = 10_000,
                      mixing::Real = 0.0,
                      law::ModelSpec = paper_law(),
                      spec::ObjectiveSpec = paper_objective(),
                      cfg::SimConfig = organizer_config(spec),
                      xspec::CrossingSpec = paper_crossings(),
                      starts = ["closed gaps" => equal_waves(3, spec.gmin),
                                "300 s gaps" => equal_waves(3, 300.0)],
                      chain_seeds::AbstractVector{<:Integer} = [20260928],
                      iterations::Integer = 200,
                      anneal_options::NamedTuple = (M0 = 2, Mmax = 6, T0 = 0.05, eta = 0.97,
                                                    anneal_at = 0.3),
                      selection_seeds::AbstractVector{<:Integer} = 1:8,
                      fresh_seeds::AbstractVector{<:Integer} = 9:16,
                      compare = Pair{String,WaveConfig}[],
                      compare_starts::Bool = true,
                      journal_dir::Union{Nothing,AbstractString} = nothing,
                      reference_seed::Integer = 1,
                      parallel::Bool = Threads.nthreads() > 1,
                      progress::Union{Nothing,IO} = stdout)
    isempty(starts) && throw(ArgumentError("need at least one start"))
    isempty(chain_seeds) && throw(ArgumentError("need at least one chain seed"))
    0 ≤ mixing < 1 || throw(ArgumentError("mixing is a share of the field in [0, 1), got $mixing"))
    mixing = Float64(mixing)                 # as in simulate_plan, for the journals
    isempty(intersect(selection_seeds, fresh_seeds)) ||
        throw(ArgumentError("the fresh seeds must not overlap the selection seeds"))
    names = [String(first(s)) for s in starts]
    allunique(names) || throw(ArgumentError("start names must be distinct, got $names"))
    say(s) = progress === nothing || (println(progress, s); flush(progress))

    ref = objective_reference(law, cfg, course, N, xspec, spec; seed = reference_seed,
                              population = field, mixing)
    ref.T_span + (spec.Kmax - 1) * spec.gmax ≤ cfg.endtime ||
        throw(ArgumentError("the integrator's horizon of $(cfg.endtime) s would cut the " *
                            "search short: the field started as one wave takes " *
                            "$(round(ref.T_span)) s, and the gaps can add " *
                            "$((spec.Kmax - 1) * spec.gmax) s. Raise spec.Tmax or pass a " *
                            "cfg with endtime ≥ $(ceil(ref.T_span + (spec.Kmax - 1) * spec.gmax))"))
    for (nm, wc) in starts
        admissible(wc, spec, N, ref, cfg; mixing) ||
            throw(ArgumentError("the start $(repr(nm)) is not admissible: " *
                                join(vcat(feasible(wc, spec, N).reasons,
                                          cap_admissible(wc, N, mixing) ? String[] :
                                          ["a wave is too small to carry mixing $mixing"]), "; ")))
    end
    journal_dir === nothing || mkpath(journal_dir)
    jpath(stem) = journal_dir === nothing ? nothing : joinpath(journal_dir, stem * ".tsv")

    chains = [(String(nm), wc, Int(s)) for (nm, wc) in starts for s in chain_seeds]
    say("compute_plan: $(length(chains)) annealing chains of $iterations proposals, " *
        "N = $N, mixing $(mixing), on $(parallel ? Threads.nthreads() : 1) thread(s)")
    results = _map_tasks(chains, parallel) do (nm, wc, s)
        crs, fld = deepcopy(course), deepcopy(field)
        p = jpath("chain_$(_slug(nm))_s$(s)")
        jr = p === nothing ? nothing : EvalJournal(p)
        jr === nothing || (jr.tag = "SA")
        t0 = time()
        say("  chain $(repr(nm)), seed $s: started" *
            (jr === nothing || isempty(jr.entries) ? "" : ", resuming from $(length(jr.entries)) evaluations"))
        sa = anneal(law, cfg, crs, N, wc, spec, ref, xspec; population = fld, mixing,
                    journal = jr,
                    opts = SAOptions(; iterations, anneal_options..., seed = s))
        jr === nothing || (jr.tag = "FINAL")
        score(seeds) = saa(law, cfg, crs, N, sa.best, spec, ref, xspec; M = length(seeds),
                           seeds, population = fld, mixing, journal = jr)
        sel, fr = score(selection_seeds), score(fresh_seeds)
        say(@sprintf("  chain %s, seed %d: K = %d, J = %.4f on seeds %d:%d, %.1f h",
                     repr(nm), s, sa.best.K, sel.J, first(selection_seeds),
                     last(selection_seeds), (time() - t0) / 3600))
        ChainResult(nm, wc, s, sa, sel, fr)
    end
    sort!(results; by = c -> c.selection.J)

    cmps = vcat(compare_starts ? [String(nm) * " (start)" => wc for (nm, wc) in starts] :
                                 Pair{String,WaveConfig}[],
                [String(first(c)) => last(c) for c in compare])
    scored = _map_tasks(cmps, parallel) do (nm, wc)
        crs, fld = deepcopy(course), deepcopy(field)
        p = jpath("compare_$(_slug(nm))")
        jr = p === nothing ? nothing : EvalJournal(p; tag = "COMPARE")
        score(seeds) = saa(law, cfg, crs, N, wc, spec, ref, xspec; M = length(seeds),
                           seeds, population = fld, mixing, journal = jr)
        (nm, wc, score(selection_seeds), score(fresh_seeds))
    end
    return PlanSearch(results, scored, ref, course, Int(N), Float64(mixing), field, law,
                      cfg, spec, xspec)
end

_planrow(wc::WaveConfig) =
    (join((@sprintf("%.1f", 100x) for x in wave_shares(wc)), " "),
     wc.K == 1 ? "—" : join((@sprintf("%.0f", g) for g in wc.g), " "))

_pd(d) = @sprintf("%+.4f ± %.4f%s", d[1], d[2], abs(d[1]) > 2d[2] ? " *" : "  ")

Base.show(io::IO, s::PlanSearch) =
    print(io, "PlanSearch(", length(s.chains), " chains, best ", best_plan(s), ", J = ",
          round(s.chains[1].selection.J; digits = 4), ")")

function Base.show(io::IO, ::MIME"text/plain", s::PlanSearch)
    sel, fr = s.chains[1].selection.seeds, s.chains[1].fresh.seeds
    lab(x) = "$(first(x)):$(last(x))"
    println(io, "Plans computed by simulated annealing: ", length(s.chains), " chains on ",
            repr(s.course.name), ", ", s.N, " runners, ",
            s.mixing > 0 ? @sprintf("%.0f %% of runners in another wave", 100s.mixing) : "no mixing")
    println(io, "Each chain's best plan, scored on seeds ", lab(sel), " (which pick the plan) and on fresh seeds ",
            lab(fr), " (which no chain saw):\n")
    @printf(io, "  %-4s %-28s %3s  %-30s %-16s %-17s %s\n", "rank", "chain", "K",
            "shares, fastest first (%)", "gaps (s)", "J, seeds " * lab(sel), "J, fresh " * lab(fr))
    for (i, c) in enumerate(s.chains)
        sh, gs = _planrow(c.anneal.best)
        @printf(io, "  %-4d %-28s %3d  %-30s %-16s %.4f ± %.4f   %.4f ± %.4f\n", i,
                first("$(c.name), seed $(c.seed)", 28), c.anneal.best.K, first(sh, 30),
                first(gs, 16), c.selection.J, c.selection.stderr, c.fresh.J, c.fresh.stderr)
    end
    eq = equivalent_plans(s)
    println(io, "\nThe plan to use is rank 1. Not separated from it on seeds ", lab(sel),
            " (within 2 paired standard errors): ",
            isempty(eq) ? "none" : join(("rank $(findfirst(==(c), s.chains))" for c in eq), ", "), ".")
    isempty(s.comparators) && return
    println(io, "\nRank 1 against the comparison plans (Δ = rank 1 − plan, paired; * = beyond 2 standard errors):")
    b = s.chains[1]
    worse = String[]
    for (nm, wc, cs, cf) in s.comparators
        sh, gs = _planrow(wc)
        d = paired_difference(b.selection, cs)
        d[1] > 2d[2] && push!(worse, nm)
        @printf(io, "  %-34s K = %d, gaps %-12s  seeds %s: %s   fresh: %s\n", first(nm, 34), wc.K,
                first(gs, 12), lab(sel), _pd(d), _pd(paired_difference(b.fresh, cf)))
    end
    # A chain keeps the best plan it saw on its own few seeds, so with a small
    # budget its plan can lose to a plan it started from. Say so rather than
    # present the plan as an improvement.
    isempty(worse) ||
        print(io, "\nWARNING: rank 1 scores worse than ", join(worse, ", "), " on seeds ", lab(sel),
              ". The search was too short to improve on it: run more proposals or more chains.")
end

# --------------------------------------------------------------------------
# Inputs from plain files
# --------------------------------------------------------------------------

"""
    read_course(path; name, nlaps = 1, spacing = 10.0) -> Course

A course from a CSV file with the columns `distance_m`, `elevation_m` and
`width_m`: positions along one lap from the start line (the first at 0, strictly
increasing), and the elevation and the road's width there, in metres.

**The samples are joined by straight lines**, as a road between two surveyed
points, read every `spacing` metres and at every sample, and the course is the
natural cubic spline through those points. That is how the published designs
are built: smooth control functions sampled every 10 m. The spline then only
rounds the corners.

A spline through the raw samples would instead ring wherever the width steps.
Through design 3's own 16 width control points it swings from −22.7 m to
+82.0 m.

The width is still checked on a 1 m grid, because a step taken within a metre
or two can make even this spline undershoot. It must stay positive, and a dip
more than 5 % below the narrowest sample is reported, since it would be a pinch
point the road does not have.
"""
function read_course(path::AbstractString; name::AbstractString = splitext(basename(path))[1],
                     nlaps::Integer = 1, spacing::Real = 10.0)
    spacing > 0 || throw(ArgumentError("spacing must be positive, got $spacing"))
    df = CSV.read(path, DataFrame; stripwhitespace = true)
    cols = lowercase.(names(df))
    need = ("distance_m", "elevation_m", "width_m")
    all(in(cols), need) ||
        throw(ArgumentError("$path needs the columns $(join(need, ", ")); it has $(join(names(df), ", "))"))
    col(c) = Float64.(df[!, findfirst(==(c), cols)])
    x, e, w = col("distance_m"), col("elevation_m"), col("width_m")
    length(x) ≥ 2 || throw(ArgumentError("$path: need at least two samples, the start and the finish"))
    x[1] == 0 || throw(ArgumentError("$path: the first distance must be 0 m, the start line; got $(x[1])"))
    issorted(x, lt = <=) || throw(ArgumentError("$path: distances must be strictly increasing"))
    all(>(0), w) || throw(ArgumentError("$path: every width must be positive"))
    # Every sample, and the uniform points at least 1 m from any sample, so that
    # no two knots nearly coincide.
    uni = [g for g in 0.0:Float64(spacing):x[end]
           if (k = searchsortedfirst(x, g);
               (k > length(x) || x[k] - g ≥ 1.0) && (k == 1 || g - x[k - 1] ≥ 1.0))]
    xg = sort!(vcat(x, uni))
    # the straight line through the samples, exact at every sample
    lin(v) = [(k = searchsortedlast(x, g);
               x[k] == g ? v[k] : v[k] + (g - x[k]) / (x[k + 1] - x[k]) * (v[k + 1] - v[k]))
              for g in xg]
    c = Course(name, xg, lin(e), lin(w); nlaps)
    grid = 0.0:1.0:c.lap_length
    wmin, at = findmin(xx -> width(c, xx), grid)
    wmin > 0 ||
        throw(ArgumentError("$path: interpolated between the samples, the width falls to " *
                            "$(round(wmin; digits = 2)) m at $(grid[at]) m. Sample the width more " *
                            "densely where it changes"))
    wmin ≥ 0.95 * minimum(w) ||
        @warn "$path: interpolated between the samples, the width dips to " *
              "$(round(wmin; digits = 2)) m at $(grid[at]) m, below the narrowest sample " *
              "($(minimum(w)) m). That would create a pinch point the road does not have; " *
              "sample the width more densely where it changes."
    return c
end

"""
    read_finish_times(path; column = nothing) -> Vector{Float64}

Finishing times in seconds from a CSV file, such as a previous edition's
results. Each entry is either a number of seconds or a clock time, `h:mm:ss` or
`mm:ss`. Empty entries, and entries that are neither, such as "DNF", are
skipped and counted in a warning.

The column is `column` if given, the only column if there is one, and otherwise
the one named `time`, `finish_time`, `net_time` or `seconds`.
"""
function read_finish_times(path::AbstractString; column::Union{Nothing,AbstractString} = nothing)
    df = CSV.read(path, DataFrame; types = String, stripwhitespace = true)
    cols = names(df)
    c = if column !== nothing
        column in cols || throw(ArgumentError("$path has no column $(repr(column)); it has $(join(cols, ", "))"))
        column
    elseif length(cols) == 1
        only(cols)
    else
        i = findfirst(n -> lowercase(n) in ("time", "finish_time", "net_time", "seconds"), cols)
        i === nothing &&
            throw(ArgumentError("$path: say which column holds the finishing times; it has $(join(cols, ", "))"))
        cols[i]
    end
    out = Float64[]
    skipped = 0
    for v in df[!, c]
        t = v === missing ? nothing : _parse_clock(v)
        t === nothing ? (skipped += 1) : push!(out, t)
    end
    isempty(out) && throw(ArgumentError("$path: no finishing time could be read from column $(repr(c))"))
    skipped > 0 && @warn "$path: skipped $skipped entries of column $(repr(c)) that are not finishing times"
    return out
end

# Seconds from "3725", "3725.5", "1:02:05" or "62:05"; `nothing` for anything else.
function _parse_clock(s::AbstractString)
    s = strip(s)
    isempty(s) && return nothing
    parts = split(s, ':')
    length(parts) ≤ 3 || return nothing
    v = [tryparse(Float64, p) for p in parts]
    any(isnothing, v) && return nothing
    all(x -> isfinite(x) && x ≥ 0, v) || return nothing
    length(v) == 1 && return v[1]
    # every field after the first is a count of minutes or seconds below 60
    all(x -> x < 60, v[2:end]) || return nothing
    return length(v) == 2 ? 60v[1] + v[2] : 3600v[1] + 60v[2] + v[3]
end
