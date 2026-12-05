# The organiser's objective of the follow-up paper's §6, and the feasible set it
# is minimised over. Both optimisers (R2b simulated annealing, R2c Bayesian
# optimisation) sit on top of this and nothing here knows about either.
#
# WHY EVERY TERM IS A RATIO. Writing J in raw seconds makes its weights
# uninterpretable: at row 1 of published Table 2 the two time terms are
# T_lost = 82.5 s per runner against T_span = 6594 s, so equal weights would
# have the optimiser minimising the duration of the event eightyfold over the
# delay suffered by its runners. Each term is therefore divided by its value at
# a fixed reference configuration — the same field started as one unwaved mass,
# K = 1 — and with Σαₖ = 1 the weights read directly as the share of the
# objective each criterion carries. This is finding I6 of the paper.

"""
    ObjectiveSpec(; kwargs...)

The organiser's weighting and operational envelope: everything needed to turn a
race into a number, and to say which configurations are admissible at all.

Weights (dimensionless, and required to sum to 1)
- `alpha` : `(α₁,…,α₅)` on time lost, event span, the density-overshoot penalty,
  the wave count, and the bottleneck-proximity penalty.

Envelope — **organiser inputs, not model constants** (finding I8)
- `Kmax`  : largest wave count considered; also the denominator of the wave-count term
- `Tmax`  : event horizon (s). The 100 published rows realise 6460–7410 s, so the
  4 h default is inactive there, deliberately: a horizon that binds at the
  reference cannot be told apart from one that shapes the answer
- `delta_q` : the minimum wave share. There is NO upper bound on wave size: a
  large wave is penalised through the objective, not excluded from the domain.
  By Proposition 1 the condition is the deterministic linear `q_w - q_{w-1} >= delta_q`,
  checkable before any race is run
- `gmin`, `gmax` : gap floor and ceiling (s). Under the paper's definition
  `g` is the published gap -- clearance to start -- so these are the range the
  original paper actually exercised: 15 s is an organiser's floor, 300 s the
  largest gap its tables use and the one its own best configuration sits at
- `ggrid` : the gap grid, 15 s. `g` is grid-valued, not continuous, for the same
  reason `q` is: a scenario should mean one thing, and an organiser does not set
  a gap to the second
- `tau`   : the sub-critical tolerance in the proximity penalty
- `tau`   : the sub-critical tolerance in the proximity penalty, `τ < 1`

Any reported optimum must state whether it is interior to this envelope and name
any active bound: an optimum sitting on `Tmax` is a statement about the closure
window supplied, not about the race.
"""
Base.@kwdef struct ObjectiveSpec
    alpha::NTuple{5,Float64} = (0.30, 0.35, 0.15, 0.10, 0.10)
    Kmax::Int        = 10
    Tmax::Float64    = 14_400.0
    gmin::Float64    = 15.0
    gmax::Float64    = 400.0
    delta_q::Float64 = 0.05
    tau::Float64     = 0.8

    function ObjectiveSpec(alpha, Kmax, Tmax, gmin, gmax, delta_q, tau)
        all(≥(0), alpha) || throw(ArgumentError("weights must be non-negative, got $alpha"))
        isapprox(sum(alpha), 1.0; atol = 1e-12) ||
            throw(ArgumentError("weights must sum to 1 (they are shares of a " *
                                "dimensionless objective), got $(sum(alpha))"))
        Kmax ≥ 2 || throw(ArgumentError("Kmax must be at least 2, got $Kmax"))
        Tmax > 0 || throw(ArgumentError("Tmax must be positive, got $Tmax"))
        0 ≤ gmin < gmax || throw(ArgumentError("need 0 ≤ gmin < gmax, got $gmin and $gmax"))
        0 < delta_q < 1 ||
            throw(ArgumentError("delta_q is a wave share and must lie in (0,1), got $delta_q"))
        0 < tau ≤ 1 || throw(ArgumentError("tau must lie in (0,1], got $tau"))
        return new(map(Float64, alpha), Int(Kmax), Float64(Tmax),
                   Float64(gmin), Float64(gmax), Float64(delta_q), Float64(tau))
    end
end

"""
    ObjectiveReference

The denominators of the dimensionless objective: what the same field and course
produce when started as one unwaved mass. Computed once per (course, N) and
reused for every `θ`, so that a comparison between configurations is never a
comparison between two different normalisations.
"""
struct ObjectiveReference
    safety::Float64
    proximity::Float64
    T_lost::Float64
    T_span::Float64
    N::Int
    seed::Int
end

Base.show(io::IO, r::ObjectiveReference) =
    print(io, "ObjectiveReference(T_lost = ", round(r.T_lost; digits = 2),
          " s, safety = ", round(r.safety; digits = 4),
          ", prox = ", round(r.proximity; digits = 3),
          " s, T_span = ", round(r.T_span; digits = 1), " s, N = ", r.N, ")")

"""
    ObjectiveTerms

One evaluation of `j(θ,ω)`, term by term, kept **separately** rather than
collapsed to the scalar.

That is a requirement, not a convenience: §8's elasticity analysis re-scores
every logged evaluation under perturbed weights, and with the terms stored that
sweep is one matrix–vector product over the log instead of a re-simulation of
the whole study. Storing only `J` would force the sweep to re-run the optimiser.

- `lost`, `span`  : `T_lost/T_lost^ref` and `T_span/T_span^ref`
- `safety`        : mean relative density overshoot over the whole field
- `waves`         : `(K−1)/(Kmax−1)`
- `proximity`     : `max(0, B_max − τ)²` at the worst location on the course
- `J`             : `Σ αₖ · termₖ`
- `T_lost`, `T_span`, `Bmax` : the raw quantities, for reporting and constraints
- `n_unfinished` : runners still on course at `SimConfig.endtime`. **Non-zero means
  `J` is `Inf`** — the configuration could not be simulated to completion, which is
  a numerical limit, not a property of the configuration. Reject it; do not rank it
- `x_Bmax`, `Bmax_zone` : diagnostics of the start zone, `CrossingSpec.x_start`:
  where `Bmax` falls ([`bmax_location`](@ref)) and the largest ratio inside the
  zone, which `Bmax` leaves out ([`bmax_zone`](@ref)). `NaN` in an entry of a
  journal written before 2026-11-03, which did not record them
"""
struct ObjectiveTerms
    lost::Float64
    span::Float64
    safety::Float64
    waves::Float64
    proximity::Float64
    J::Float64
    T_lost::Float64
    T_span::Float64
    Bmax::Float64
    n_unfinished::Int
    x_Bmax::Float64
    Bmax_zone::Float64
end

# The ten fields of every journal written before 2026-11-03, with the two start-zone
# diagnostics not recorded.
ObjectiveTerms(lost, span, safety, waves, proximity, J, T_lost, T_span, Bmax,
               n_unfinished::Integer) =
    ObjectiveTerms(lost, span, safety, waves, proximity, J, T_lost, T_span, Bmax,
                   n_unfinished, NaN, NaN)

# Whether a recomputed evaluation reproduces one on file: every field bit for bit,
# except a start-zone diagnostic the file did not record (`NaN` there).
function _same_terms(new::ObjectiveTerms, old::ObjectiveTerms)
    for f in fieldnames(ObjectiveTerms)
        a, b = getfield(new, f), getfield(old, f)
        f in (:x_Bmax, :Bmax_zone) && b isa Float64 && isnan(b) && continue
        isequal(a, b) || return false
    end
    return true
end

Base.show(io::IO, t::ObjectiveTerms) =
    print(io, "ObjectiveTerms(J = ", round(t.J; digits = 4),
          "; lost ", round(t.lost; digits = 3), ", span ", round(t.span; digits = 3),
          ", safety ", round(t.safety; digits = 3), ", waves ", round(t.waves; digits = 3),
          ", prox ", round(t.proximity; digits = 3), ")")

"""
    term_vector(t::ObjectiveTerms) -> NTuple{5,Float64}

The five weighted-against components in the order the weights are given, so that
`J == sum(α .* term_vector(t))`. This is what §8 re-scores.
"""
term_vector(t::ObjectiveTerms) = (t.lost, t.span, t.safety, t.waves, t.proximity)

# --------------------------------------------------------------------------
# Feasibility — everything that can be decided without running a race
# --------------------------------------------------------------------------

"""
    Feasibility

Why a configuration is or is not admissible. `ok` is the conjunction; the named
fields say which condition failed, because an optimiser that only learns "no"
cannot repair a proposal.
"""
struct Feasibility
    ok::Bool
    wave_count::Bool
    min_share::Bool
    quantiles_ordered::Bool
    gaps_in_range::Bool
    reasons::Vector{String}
end

Base.show(io::IO, f::Feasibility) =
    f.ok ? print(io, "Feasibility(ok)") :
           print(io, "Feasibility(infeasible: ", join(f.reasons, "; "), ")")

"""
    feasible(wc, spec, N) -> Feasibility

The deterministic part of the feasible set: everything decidable from `θ` and
`N` alone, before any simulation.

The capacity condition is the one worth pointing at. §6 as drafted wrote it as a
constraint on an *expectation*, `E[#{i : A_i = r}] ≤ C_r`. Under the mixture
parameterisation of finding I7 the wave sizes are `N(q_w − q_{w−1})`, a function
of `q` alone — Proposition 1 — so the constraint is deterministic and linear,
costs nothing to check, and never contributes evaluation noise.

The event horizon `T_max` and the chance constraints are **not** here: they need
a race. See [`satisfies_horizon`](@ref).
"""
function feasible(wc::WaveConfig, spec::ObjectiveSpec, N::Integer)
    reasons = String[]
    kc = 1 ≤ wc.K ≤ spec.Kmax
    kc || push!(reasons, "K = $(wc.K) outside 1:$(spec.Kmax)")

    # WaveConfig already enforces strict increase; re-checked so that Feasibility
    # is a complete statement rather than one that assumes its input.
    ordered = isempty(wc.q) || issorted(wc.q, lt = <=)
    ordered || push!(reasons, "quantile cutoffs not strictly increasing")

    # The only bound on wave size is a FLOOR. There is deliberately no upper cap:
    # a large wave is penalised through the objective's time terms, not excluded
    # from the domain, so the optimiser can trade a crowded wave against a
    # shorter event instead of being forbidden the trade. By Proposition 1 wave
    # sizes are N(q_w − q_{w−1}), so this is a deterministic linear condition on
    # q alone and is checkable before any race is run.
    shares = wave_shares(wc)
    share = all(≥(spec.delta_q - 1e-12), shares)
    share || push!(reasons, "smallest wave share $(round(minimum(shares); digits = 4)) " *
                            "below the floor $(spec.delta_q)")

    # q and g are CONTINUOUS. Restricting them to a 5 % and a 15 s lattice is a
    # documented fallback, to be adopted only if the continuous search proves
    # less stable; it is not part of the model, so nothing is checked for it here.
    gaps = isempty(wc.g) || all(g -> spec.gmin ≤ g ≤ spec.gmax, wc.g)
    gaps || push!(reasons, "gaps outside [$(spec.gmin), $(spec.gmax)]: $(wc.g)")

    ok = kc && ordered && share && gaps
    return Feasibility(ok, kc, share, ordered, gaps, reasons)
end

"""
    wave_shares(wc) -> Vector{Float64}

Each wave's share of the field, `q_w − q_{w−1}` with the implicit endpoints
`q_0 = 0` and `q_K = 1`. A one-wave configuration is the whole field.
"""
function wave_shares(wc::WaveConfig)
    wc.K == 1 && return [1.0]
    edges = vcat(0.0, collect(float.(wc.q)), 1.0)
    return [edges[r + 1] - edges[r] for r in 1:wc.K]
end

"""
    satisfies_horizon(t::ObjectiveTerms, ref, spec) -> Bool

Whether the realised event span fits the closure window. Needs a race, so it is
separate from [`feasible`](@ref).
"""
satisfies_horizon(t::ObjectiveTerms, spec::ObjectiveSpec) = t.T_span ≤ spec.Tmax

# --------------------------------------------------------------------------
# Evaluation
# --------------------------------------------------------------------------

# The start-speed rule of the law, as `assign_start` keywords. A `start_speed` the
# caller passes overrides it. The enriched law reads the pacing profile, so its
# wave's median is over the speeds the runners start at, v̄ᵢ(1 + δᵢ); the published
# law has no profile and takes it over v̄ᵢ. With every δᵢ = 0 the two agree.
_start_speed_kw(m::ModelSpec{Enriched}) =
    m.wave_start_median ? (start_speed = :median, paced = true) : NamedTuple()
_start_speed_kw(m::ModelSpec{Baseline}) =
    m.wave_start_median ? (start_speed = :median,) : NamedTuple()

"""
    objective_reference(m, cfg, course, N, xspec; seed, kwargs...) -> ObjectiveReference

The `K = 1` denominators: one unwaved mass start, its density-free twin, and the
density field that start produces.

Two races, run once per (course, N, seed) and reused across every `θ`, which is
what makes `J` comparable between configurations.

**All four terms are normalised here, not just the two in seconds.** Finding I6
of the paper says the density terms are "already dimensionless by
construction", which is true and not sufficient: dimensionless is not the same as
*scaled*. Measured on the flat course, the raw proximity term `max(0, B_max − τ)²`
comes out near 15 while the time ratios are near 1, so leaving it unnormalised
would have reinstated exactly the imbalance I6 exists to remove — with the
safety term dominating the objective instead of the span term. Dividing it by its
value at the same reference puts every term on `[0, ~1]`, and the weights then
mean what they are stated to mean.
"""
function objective_reference(m::ModelSpec, cfg::SimConfig, course::Course,
                             N::Integer, xspec::CrossingSpec, spec::ObjectiveSpec;
                             seed::Integer = 1234, population = sample_population,
                             delaying_window::Symbol = :vital_space, kwargs...)
    # `population` is a SAMPLER `(rng, N) -> Population`, not a fixed field: `saa`
    # draws one per seed and common random numbers depend on that. Passing a fixed
    # Population would silently collapse the replicate variance to zero.
    pop = population(Xoshiro(seed), N)
    st = assign_start(Xoshiro(seed), pop, WaveConfig(1), course;
                      merge(_start_speed_kw(m), values(kwargs))...)
    free = simulate(m, cfg, course, pop, st; density = false, delaying_window)
    f = CrossingField(m, course, xspec)
    race = simulate(m, cfg, course, pop, st; reference_net_time = free.net_time,
                   crossings = f, delaying_window)
    B = bmax(f)
    return ObjectiveReference(safety_excess(f),
                              max(0.0, B - xspec.tau)^2,
                              time_lost_per_runner(race, free), total_time(race),
                              Int(N), Int(seed))
end

# A reference value of zero means the mass start itself was never congested on
# that axis; there is then nothing to scale against and the raw term is used,
# which is 0 too in every case that can arise. Guarding rather than dividing.
_ratio(x::Float64, ref::Float64) = ref > 0 ? x / ref : x

"""
    evaluate(m, cfg, course, N, wc, spec, ref, xspec; seed, kwargs...) -> ObjectiveTerms

`j(θ, ω)` for one realisation `ω = seed`: two races (congested and density-free)
plus the density field, reduced to the five dimensionless terms and their sum.

`ω` draws the runner profiles *and* the start assignment, so two different seeds
are two different fields — not the same field started twice, which is what
varying only the assignment seed would give at `mixing = 0`.
"""
function evaluate(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer,
                  wc::WaveConfig, spec::ObjectiveSpec, ref::ObjectiveReference,
                  xspec::CrossingSpec; kwargs...)
    return _evaluate_race(m, cfg, course, N, wc, spec, ref, xspec; kwargs...).terms
end

# `evaluate`, keeping what it simulated: the field, the start, both races, the
# crossing counts and the mixture. `evaluate` is this function's `terms` and
# nothing else, so the two cannot drift apart; `simulate_plan` reads the rest to
# draw the race it scored. `race_workspace` hands the race (not its density-free
# twin) a workspace to run in, so that a caller can read what the run left there,
# such as `loop_diagnostics`; a reused workspace runs the fresh one's race.
function _evaluate_race(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer,
                        wc::WaveConfig, spec::ObjectiveSpec, ref::ObjectiveReference,
                        xspec::CrossingSpec; seed::Integer = 1234,
                        population = sample_population, mixing::Real = 0.0,
                        delaying_window::Symbol = :vital_space,
                        race_workspace::Union{Nothing,SimWorkspace} = nothing, kwargs...)
    # A sampler, not a field -- see objective_reference. It reaches here from
    # anneal and bayesopt through saa's kwargs..., so no other signature changes.
    pop = population(Xoshiro(seed), N)
    # `mixing` is a TARGET realised misplacement, resolved to a matrix HERE rather
    # than passed in as one: wave sizes depend on theta, so a fixed matrix is wrong
    # the moment the search changes K or q. Scenario, not decision -- the optimisers
    # never vary it, they are run once per level of it.
    mix = mixing > 0 ? mixture_for(wc, N, mixing) : nothing
    mixkw = mix === nothing ? NamedTuple() : (mixture = mix[1],)
    st = assign_start(Xoshiro(seed), pop, wc, course; mixkw...,
                      merge(_start_speed_kw(m), values(kwargs))...)
    free = simulate(m, cfg, course, pop, st; density = false, delaying_window)
    f = CrossingField(m, course, xspec)
    race = simulate(m, cfg, course, pop, st; reference_net_time = free.net_time,
                   crossings = f, delaying_window, workspace = race_workspace)

    nunf = race.n_unfinished + free.n_unfinished
    T_lost = time_lost_per_runner(race, free)
    T_span = total_time(race)
    B = bmax(f)
    lost = _ratio(T_lost, ref.T_lost)
    span = _ratio(T_span, ref.T_span)
    safety = _ratio(safety_excess(f), ref.safety)
    waves = (wc.K - 1) / (spec.Kmax - 1)
    prox = _ratio(max(0.0, B - xspec.tau)^2, ref.proximity)
    terms = (lost, span, safety, waves, prox)
    # An unfinished runner makes `total_time` NaN, and a NaN objective is worse
    # than useless: it poisons everything downstream silently. A GP fitted on one
    # returns NaN for every acquisition score, `ei > best` is false for NaN, and
    # the search stops proposing anything at all while still consuming its
    # budget — which is exactly what happened on the first full run, where
    # Bayesian optimisation spent 19 of 120 evaluations and returned NaN. The
    # objective is therefore Inf here, never NaN, and `n_unfinished` records why
    # so a caller can reject the configuration rather than rank it.
    J = nunf > 0 ? Inf : sum(spec.alpha[k] * terms[k] for k in 1:5)
    return (terms = ObjectiveTerms(lost, span, safety, waves, prox, J, T_lost, T_span, B, nunf,
                                   bmax_location(f), bmax_zone(f)),
            population = pop, start = st, free = free, race = race, crossings = f,
            mixture = mix)
end

"""
    SAAEstimate

`Ĵ_M(θ)` and everything behind it: the per-replicate terms, so the estimate can
be re-weighted without re-simulating, and the standard error, so a difference
between two configurations can be judged against the noise it sits in.
"""
struct SAAEstimate
    J::Float64
    stderr::Float64
    M::Int
    seeds::Vector{Int}
    terms::Vector{ObjectiveTerms}
end

Base.show(io::IO, e::SAAEstimate) =
    print(io, "SAAEstimate(Ĵ = ", round(e.J; digits = 4), " ± ",
          round(e.stderr; digits = 4), ", M = ", e.M, ")")

"""
    saa(m, cfg, course, N, wc, spec, ref, xspec; M, seeds, kwargs...) -> SAAEstimate

Sample-average approximation of `J(θ) = E_ω[j(θ,ω)]` over `M` replicates.

**Common random numbers are the default and the point.** `seeds` defaults to
`1:M` for *every* `θ`, so two configurations are compared on the same `M`
realisations. That does not reduce the variance of `Ĵ_M(θ)` itself; it reduces
the variance of the *difference* `Ĵ_M(θ₁) − Ĵ_M(θ₂)`, which is what an optimiser
actually acts on. Passing different seeds per `θ` silently discards that, and is
the single easiest way to make a search look noisier than the problem is.

The reported `stderr` is the standard error of the mean across replicates. It
describes `Ĵ_M(θ)`, not the paired difference, which under CRN is smaller — do
not use it to test whether two configurations differ.

`journal`, an [`EvalJournal`](@ref) or `nothing`, serves any replicate already
on file and appends every new one. The estimate is unchanged either way; what a
journal adds is that a killed run, restarted on it, resumes exactly.
"""
function saa(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer,
             wc::WaveConfig, spec::ObjectiveSpec, ref::ObjectiveReference,
             xspec::CrossingSpec;
             M::Integer = 5, seeds::AbstractVector{<:Integer} = 1:M,
             journal = nothing, kwargs...)
    length(seeds) == M ||
        throw(ArgumentError("need M = $M seeds, got $(length(seeds))"))
    ts = [_journaled(journal, m, cfg, course, N, wc, spec, ref, xspec, s; kwargs...)
          for s in seeds]
    return _saa_estimate(ts, seeds)
end

# The estimate from per-replicate terms, shared by `saa` and `simulate_plan` so
# that both report the same mean and standard error.
function _saa_estimate(ts::AbstractVector{ObjectiveTerms}, seeds::AbstractVector{<:Integer})
    M = length(ts)
    M == length(seeds) || throw(ArgumentError("need one seed per replicate"))
    Js = [t.J for t in ts]
    μ = sum(Js) / M
    se = M < 2 ? 0.0 : sqrt(sum((j - μ)^2 for j in Js) / (M * (M - 1)))
    return SAAEstimate(μ, se, Int(M), collect(Int, seeds), collect(ObjectiveTerms, ts))
end

"""
    rescore(e::SAAEstimate, alpha) -> Float64

`Ĵ_M` under a different weight vector, **without re-simulating**. This is the
whole reason the per-replicate term vectors are retained: §8's elasticity sweep
over `α` is a re-scoring of an existing log, not a new study.
"""
function rescore(e::SAAEstimate, alpha::NTuple{5,<:Real})
    isapprox(sum(alpha), 1.0; atol = 1e-12) ||
        throw(ArgumentError("weights must sum to 1, got $(sum(alpha))"))
    return sum(sum(alpha[k] * term_vector(t)[k] for k in 1:5) for t in e.terms) / e.M
end

"""
    nominal_mixing(p, K) -> Float64

The re-assignment probability that realises a misplacement of `p` at `K` waves.

`assign_start` implements mixing the way finding I7 calls *nominal*: with
probability `mixing`, a runner is re-assigned to a wave drawn uniformly from
`1:K` — **including the one they were already in**. A runner re-drawn into their
own wave is not displaced, so the realised misplacement is only

    p = mixing · (1 − 1/K),

which is `mixing/2` at `K = 2` and varies with `K` throughout. Feeding a target
`p` straight in as `mixing` therefore under-mixes, and by a different factor at
every wave count — which is precisely the confounding of the comparison across
`K` that I7 identifies. This inverts it:

    mixing = p · K/(K − 1).

The relation caps `p` at `(K−1)/K`: at most that fraction can be displaced when
the re-draw is uniform over all `K` waves. Exceeding it throws rather than
silently saturating.
"""
function nominal_mixing(p::Real, K::Integer)
    K ≥ 1 || throw(ArgumentError("K must be ≥ 1, got $K"))
    0 ≤ p || throw(ArgumentError("p must be ≥ 0, got $p"))
    K == 1 && (p == 0 || throw(ArgumentError("a single wave cannot displace anyone; p = $p")))
    K == 1 && return 0.0
    cap = (K - 1) / K
    p ≤ cap + 1e-12 ||
        throw(ArgumentError("a realised misplacement of $p is unreachable at K = $K; " *
                            "a uniform re-draw over $K waves caps it at $(cap)"))
    return min(1.0, p * K / (K - 1))
end

"""
    within_horizon(wc, ref, cfg) -> Bool

Whether the configuration is expected to run to completion inside
`SimConfig.endtime`, decided **without running it**: the test is

    Σg + T_span^ref ≤ endtime,

with `T_span^ref` the `K = 1` span already computed for the objective's
denominators.

This is not the event horizon `T_max`: that is an organiser's road-closure
window and a property of `Θ`, while this is a property of the *numerics*. A
configuration can be perfectly admissible and still leave runners on course when
the integrator stops, at which point `total_time` is `NaN` and the objective is
`Inf` — two full races spent to learn nothing.

It is a screen, not a bound: `Σg + T_span^ref` is not an upper bound of the span.
A gap runs from the moment a wave has cleared the start line to the start of the
next wave, so the last wave departs later than `Σg`, by the clearance times of
the waves before it; and a waved race need not be over sooner than the mass
start. In the paper's records seven equal waves with every gap at 400 s and
20 % of misplaced runners have a mean span of 8912 s on the São Silvestre
course, where `Σg + T_span^ref` is 2400 + 6456 = 8856 s. So the test can pass a
plan that does not finish, whose objective is then `Inf`, and can refuse one
that would have finished. With the paper's settings it refuses nothing in `Θ`
(`endtime` is 12 000 s and `Σg ≤ 2400` s) and every span recorded in `Θ` is below
9200 s, so it never came into play there.
"""
within_horizon(wc::WaveConfig, ref::ObjectiveReference, cfg::SimConfig) =
    sum(wc.g; init = 0.0) + ref.T_span ≤ cfg.endtime

"""
    admissible(wc, spec, N, ref, cfg; mixing = 0) -> Bool

The conjunction an optimiser needs before spending races on a proposal: in `Θ`
by [`feasible`](@ref), simulable by [`within_horizon`](@ref), and, in a mixing
scenario, able to carry it under the cap on foreign runners
([`cap_admissible`](@ref)).
"""
admissible(wc::WaveConfig, spec::ObjectiveSpec, N::Integer,
           ref::ObjectiveReference, cfg::SimConfig; mixing::Real = 0.0) =
    feasible(wc, spec, N).ok && within_horizon(wc, ref, cfg) && cap_admissible(wc, N, mixing)

"""
    cap_admissible(wc, N, mixing) -> Bool

Whether a mixing scenario held at the target `mixing` fits `wc` under the cap on
foreign runners.

§6 makes the cap a constraint on `q`: in scenario `m`, a configuration with a wave
of fewer than `2(K−1)m` runners lies outside `Θ`. A scenario held at a target `p`
asks for the multiple of 5 nearest to `pN/[K(K−1)]` — the rounding
[`mixture_for`](@ref) applies, reproduced here operation for operation — so the
configuration is admissible exactly when that count is at most
[`m_max`](@ref)`(wc, N)`, i.e. when `mixture_for` would not have to lower it.

Until 10 October 2026 nothing checked this. `mixture_for` lowered `m` to the cap
instead, so a configuration that cannot carry the scenario was admitted and
scored under less mixing than the scenario's: at `p = 0.30` that was 80 % of the
configurations annealing scored and 93 % of Bayesian optimisation's. At
`mixing = 0`, or `K = 1`, there is nothing to cap.
"""
function cap_admissible(wc::WaveConfig, N::Integer, mixing::Real)
    (mixing == 0 || wc.K == 1) && return true
    want = 5 * round(Int, mixing * N / (wc.K * (wc.K - 1)) / 5)
    return want ≤ m_max(wc, N)
end

# The scenario an optimiser was given, read from the keywords it forwards to
# `saa`: `mixing` reaches `evaluate` that way, and the admissibility test must see
# the same value.
_scenario_mixing(kw) = Float64(get(values(kw), :mixing, 0.0))

# --------------------------------------------------------------------------
# The continuous parameterisation the optimisers move in
# --------------------------------------------------------------------------

"""
    stick_breaking(wc) -> Vector{Float64}

The wave shares as stick-breaking weights: `Δ_1 = q_1`, `Δ_r = q_r − q_{r−1}`,
`Δ_K = 1 − q_{K−1}`. A vector of `K` positive weights summing to one.

This is the coordinate the annealing chain moves in, and the reason is that a
move in it cannot produce an invalid configuration: perturbing a weight and
renormalising lands somewhere in the simplex by construction, so ordering never
has to be rejected and re-proposed. `q` itself has no such property.
"""
stick_breaking(wc::WaveConfig) = wave_shares(wc)

"""
    from_stick_breaking(Δ, g) -> WaveConfig

Invert [`stick_breaking`](@ref): cumulative sums of the weights, dropping the
last, are the cutoffs. Weights are renormalised first, so a caller that has
perturbed one of them need not renormalise itself.
"""
function from_stick_breaking(Δ::AbstractVector{<:Real}, g::AbstractVector{<:Real})
    K = length(Δ)
    K ≥ 1 || throw(ArgumentError("need at least one wave weight"))
    all(>(0), Δ) || throw(ArgumentError("stick-breaking weights must be positive, got $Δ"))
    K == 1 && return WaveConfig(1)
    s = sum(Δ)
    c = cumsum(Δ ./ s)
    return WaveConfig(K, [c[r] for r in 1:(K - 1)], collect(float.(g)))
end

"""
    gap_slack(g, spec), from_gap_slack(s, spec)

A gap as its slack above the floor, `s_r = g_r − g_min ≥ 0`, and back. The
annealing chain perturbs `log(s_r + s₀)`, which keeps the gap above its floor
for free and makes the step multiplicative where the gap is large.
"""
gap_slack(g::Real, spec::ObjectiveSpec) = max(0.0, g - spec.gmin)
from_gap_slack(s::Real, spec::ObjectiveSpec) =
    clamp(spec.gmin + max(0.0, s), spec.gmin, spec.gmax)

"""
    random_waveconfig(rng, K, spec) -> Union{WaveConfig,Nothing}

A uniformly-drawn admissible configuration at a given wave count: shares from a
flat Dirichlet, gaps uniform on `[gmin, gmax]`. Returns `nothing` when the wave
count cannot satisfy the minimum share at all (`K·δ_q > 1`), which is a property
of the spec rather than of the draw.
"""
function random_waveconfig(rng::AbstractRNG, K::Integer, spec::ObjectiveSpec)
    K ≥ 1 || throw(ArgumentError("K must be at least 1, got $K"))
    K == 1 && return WaveConfig(1)
    K * spec.delta_q > 1 + 1e-12 && return nothing
    for _ in 1:200
        # Flat Dirichlet via normalised exponentials, then reject on the floor.
        Δ = [-log(rand(rng)) for _ in 1:K]
        Δ ./= sum(Δ)
        minimum(Δ) ≥ spec.delta_q || continue
        g = [spec.gmin + rand(rng) * (spec.gmax - spec.gmin) for _ in 1:(K - 1)]
        return from_stick_breaking(Δ, g)
    end
    return nothing
end
