# Simulated annealing over wave configurations — Algorithm 2 of the follow-up
# paper's §6.
#
# SA is implemented directly rather than through a general-purpose optimiser
# because its moves are the point: they are mixed-integer, they carry
# problem-specific structure (a split is chosen in proportion to wave size), and
# they are built so that a proposal is feasible by construction rather than
# generated and then rejected.
#
# WHY THE MOVES ARE WRITTEN IN REPARAMETRISED COORDINATES, AND WHAT THAT BUYS.
# §6 does not move in `(q, g)`. The quantile cutoffs are carried as their
# stick-breaking weights `Δ_r = q_r − q_{r−1}` — `K` positive numbers summing to
# one — and each gap as its slack `s_r = g_r − g_min ≥ 0`. A quantile move
# perturbs `log Δ_r` for one randomly chosen `r` and renormalises; a gap move
# perturbs `log(s_r + ε)`; a wave-count move merges two adjacent weights or
# splits one. Both coordinates are CONTINUOUS. The 5 % / 15 s lattice is named in
# §6 only as a fallback "if continuous moves prove less effective", and is not
# part of the model, so nothing here rounds, snaps or quantises.
#
# What the reparametrisation buys is the rejection rule. A perturbed positive
# weight is still positive and renormalisation keeps the sum at one, so the
# cutoffs `q = cumsum(Δ)[1:K−1]` are strictly increasing inside `(0,1)` for
# *every* draw of the noise: an ordering violation is not improbable here, it is
# unreachable. The only inadmissible case left within `K` is a weight falling
# below the minimum share `δ_q`, which renormalisation says nothing about.
# `SAResult.rejected_infeasible` counts those, the splits refused by `δ_q` or
# `Kmax`, and the horizon guard — which is about the integrator, not about `Θ`.

"""
    SAOptions(; kwargs...)

Schedule and move mix for [`anneal`](@ref).

- `iterations`   : proposals to make
- `T0`, `eta`    : initial temperature and geometric cooling `T ← ηT`. `J` is
  dimensionless and `O(1)` by construction (§6's reference normalisation), so
  `T0` is on that scale directly and needs no problem-specific tuning
- `sigma0`       : initial step for **both** continuous perturbations — the
  log-weight of a quantile move and the log-slack of a gap move — co-scaled with
  temperature as `σ_t = σ₀√(T_t/T₀)`, which is what §6 specifies for each
- `M0`, `Mmax`   : replicate counts for the SAA estimate. **Variance annealing**:
  `M` rises to `Mmax` once `T_t` falls below `anneal_at·T0`, because a chain that
  has become exploitative must resolve smaller differences in `J`
- `anneal_at`    : the temperature fraction at which `M` steps up
- `split_prob`   : probability a proposal is a trans-dimensional split/merge
  rather than a within-`K` move
- `epsilon`      : the `ε` in `log(s + ε)`, which keeps a slack of exactly zero
  perturbable
- `seed`         : the chain's own randomness — proposals only. Evaluation seeds
  are the CRN block and are separate
"""
Base.@kwdef struct SAOptions
    iterations::Int   = 200
    T0::Float64       = 0.05
    eta::Float64      = 0.95
    sigma0::Float64   = 0.6
    M0::Int           = 2
    Mmax::Int         = 6
    anneal_at::Float64 = 0.25
    split_prob::Float64 = 0.3
    epsilon::Float64  = 1.0
    seed::Int         = 20260925

    function SAOptions(iterations, T0, eta, sigma0, M0, Mmax, anneal_at, split_prob,
                       epsilon, seed)
        iterations ≥ 1 || throw(ArgumentError("iterations must be ≥ 1, got $iterations"))
        T0 > 0 || throw(ArgumentError("T0 must be positive, got $T0"))
        0 < eta < 1 || throw(ArgumentError("eta must lie in (0,1), got $eta"))
        sigma0 > 0 || throw(ArgumentError("sigma0 must be positive, got $sigma0"))
        1 ≤ M0 ≤ Mmax || throw(ArgumentError("need 1 ≤ M0 ≤ Mmax, got $M0 and $Mmax"))
        0 < anneal_at < 1 || throw(ArgumentError("anneal_at must lie in (0,1), got $anneal_at"))
        0 ≤ split_prob ≤ 1 || throw(ArgumentError("split_prob must lie in [0,1], got $split_prob"))
        epsilon > 0 || throw(ArgumentError("epsilon must be positive, got $epsilon"))
        return new(Int(iterations), Float64(T0), Float64(eta), Float64(sigma0),
                   Int(M0), Int(Mmax), Float64(anneal_at), Float64(split_prob),
                   Float64(epsilon), Int(seed))
    end
end

"""
    SAStep

One proposal and its fate, logged so a run can be audited rather than trusted.

`term` carries the five-vector of the *accepted* state after this step, which is
what makes §8's elasticity sweep a re-scoring of this log.
"""
struct SAStep
    iter::Int
    move::Symbol                 # :quantile, :gap, :split, :merge
    K::Int
    J::Float64                   # Ĵ of the incumbent after this step
    J_prop::Float64              # Ĵ of the proposal (NaN if never evaluated)
    accepted::Bool
    feasible::Bool
    T::Float64
    M::Int
end

"""
    SAResult

What [`anneal`](@ref) found and what it cost.

- `best`, `best_J`      : the best feasible configuration seen and its `Ĵ`
- `best_terms`          : that configuration's five-term vector
- `trace`               : one [`SAStep`](@ref) per proposal
- `races`               : full simulations consumed. Each SAA evaluation is
  `M` replicates of two races, and the incumbent's estimate is cached between
  iterations, so this is far below `2·iterations·M·2`
- `rejected_infeasible` : proposals discarded before any race because they left
  the feasible set. In the stick-breaking coordinates a quantile move can fail
  only the minimum-share floor `δ_q` (ordering is unreachable as a failure
  mode), a split only `δ_q` or `Kmax`, and a merge not at all; the rest are
  horizon rejections
- `accepted`            : proposals accepted
"""
struct SAResult
    best::WaveConfig
    best_J::Float64
    best_terms::ObjectiveTerms
    trace::Vector{SAStep}
    races::Int
    rejected_infeasible::Int
    accepted::Int
end

Base.show(io::IO, r::SAResult) =
    print(io, "SAResult(K = ", r.best.K, ", Ĵ = ", round(r.best_J; digits = 4),
          ", ", r.accepted, "/", length(r.trace), " accepted, ",
          r.rejected_infeasible, " infeasible, ", r.races, " races)")

# --------------------------------------------------------------------------
# Moves
# --------------------------------------------------------------------------

# A quantile move, §6 verbatim: perturb `log Δ_r` for one randomly chosen `r` by
# additive Gaussian noise and renormalise.
#
# THE REJECTION RULE IS THE WHOLE POINT OF THE REPARAMETRISATION. `exp` keeps the
# perturbed weight strictly positive and `from_stick_breaking` renormalises, so
# the `K` weights still sum to one and the cutoffs are strictly increasing inside
# `(0,1)` — for every draw of the noise, not merely for most of them. An
# ordering violation is therefore not a thing this move can propose, and the ONLY
# reason it can be refused is the minimum wave share `δ_q`, which renormalisation
# says nothing about. That is exactly the trade §6 makes: no ordering rejections,
# one share rejection.
#
# One consequence worth stating because it is easy to mis-test: renormalisation
# moves *every* cutoff, not only the one whose weight was perturbed. The step is
# a step of the whole simplex point.
function _move_quantile(rng, wc::WaveConfig, spec::ObjectiveSpec, σ::Float64)
    wc.K == 1 && return nothing                   # one wave has no cutoff to move
    Δ = stick_breaking(wc)
    r = rand(rng, 1:wc.K)
    Δ[r] = exp(log(Δ[r]) + σ * randn(rng))
    # A guard, not a rejection rule: with Δ_r ≥ δ_q = 0.05 an under- or overflow
    # needs |σz| ≳ 700, so this cannot fire in practice. It is here so that
    # `from_stick_breaking` is never handed something it would throw on.
    all(x -> isfinite(x) && x > 0, Δ) || return nothing
    prop = from_stick_breaking(Δ, copy(wc.g))     # renormalises for us
    # Tested on the rebuilt shares, with `feasible`'s own tolerance, so that the
    # move and `feasible` can never disagree about a borderline proposal.
    all(≥(spec.delta_q - 1e-12), wave_shares(prop)) || return nothing
    return prop
end

# A gap move keeps §6's log-slack form: `s_r = g_r − floor_r ≥ 0` is perturbed in
# `log(s + ε)` space, so a gap sitting just above its floor and one far above it
# move on a comparable relative scale. `g` is continuous — nothing is rounded
# here, to whole seconds or to anything else.
#
# `floors` is §5's binding floor per wave, `max(g_min, g*_sim)`, and is `spec.gmin`
# in the default case that `gap_slack`/`from_gap_slack` encode. A floor above
# `gmin` is handled by shifting into and out of those helpers' coordinates by
# `d = floor_r − g_min`; at `d = 0` the two paths are identical expressions. The
# final `max` means a floor above `g_max` yields an out-of-range gap, which
# `admissible` then refuses — `anneal` has already refused such a start.
function _move_gap(rng, wc::WaveConfig, spec::ObjectiveSpec, floors::Vector{Float64},
                   σ::Float64, ε::Float64)
    wc.K == 1 && return nothing
    g = copy(wc.g)
    r = rand(rng, 1:length(g))
    d = max(0.0, floors[r] - spec.gmin)
    s = gap_slack(g[r] - d, spec)                 # = max(0, g_r − floor_r)
    s′ = exp(log(s + ε) + σ * randn(rng)) - ε
    isfinite(s′) || return nothing
    g[r] = max(spec.gmin + d, from_gap_slack(s′ + d, spec))
    return WaveConfig(wc.K, copy(wc.q), g)
end

# Split: the wave to divide is chosen with probability proportional to its own
# stick-breaking weight, so effort goes where the runners are — §6's
# size-informed proposal, and the reason Hajek's symmetric-neighbourhood
# assumption is assumed rather than verified there. The division is the
# deterministic even split `Δ_r → (Δ_r/2, Δ_r/2)` that §6 fixes on so that split
# and merge are exact inverses; a wave narrower than `2δ_q` therefore cannot be
# divided at all, and that proposal is refused rather than repaired. Wider
# `(K+1)`-configurations are reached by a split followed by quantile moves, not
# by the split proposing them.
#
# The new gap is inserted at the boundary the split created — index `r`, between
# the two halves — at its floor, so it enters the chain with zero slack and the
# gap move takes it from there. The other gaps stay attached to the boundaries
# they already described.
function _move_split(rng, wc::WaveConfig, spec::ObjectiveSpec,
                     floors::AbstractVector{<:Real} = Float64[])
    wc.K ≥ spec.Kmax && return nothing
    Δ = stick_breaking(wc)
    r = _sample_proportional(rng, Δ)
    half = Δ[r] / 2
    half ≥ spec.delta_q - 1e-12 || return nothing  # too narrow to divide evenly
    Δ[r] = half
    insert!(Δ, r, half)
    g = copy(wc.g)
    insert!(g, r, r ≤ length(floors) ? max(spec.gmin, Float64(floors[r])) : spec.gmin)
    return from_stick_breaking(Δ, g)
end

# Merge is the exact inverse, and unambiguous: `Δ_r, Δ_{r+1} → Δ_r + Δ_{r+1}`,
# with the gap that separated the two merged waves deleted. The boundary is
# chosen uniformly — §6 informs the split by size, not the merge. A merge can
# never be refused on the share floor: a sum of two admissible shares is at least
# either of them, so `δ_q` survives it for free. `spec` is taken for symmetry
# with the other moves.
function _move_merge(rng, wc::WaveConfig, spec::ObjectiveSpec)
    wc.K ≤ 1 && return nothing
    Δ = stick_breaking(wc)
    r = rand(rng, 1:(wc.K - 1))
    Δ[r] += Δ[r + 1]
    deleteat!(Δ, r + 1)
    g = copy(wc.g)
    deleteat!(g, r)
    return from_stick_breaking(Δ, g)              # K = 1 comes back as WaveConfig(1)
end

function _sample_proportional(rng, w::AbstractVector{<:Real})
    t = sum(w)
    x = rand(rng) * t
    acc = 0.0
    for (i, wi) in pairs(w)
        acc += wi
        x ≤ acc && return i
    end
    return length(w)
end

# --------------------------------------------------------------------------
# The chain
# --------------------------------------------------------------------------

"""
    anneal(m, cfg, course, N, wc0, spec, ref, xspec; opts, floors, kwargs...) -> SAResult

Minimise `Ĵ_M(θ)` over wave configurations by simulated annealing, starting from
`wc0`.

**Common random numbers throughout.** Incumbent and proposal are evaluated on the
same replicate seeds `1:M`, so the acceptance test sees a paired difference and
not the difference of two independent noisy estimates. Changing the seeds per
proposal is the single easiest way to make this search look noisier than the
problem is; it is not offered as an option.

**The incumbent's estimate is cached** between iterations and recomputed only
when `M` steps up or the incumbent moves, which roughly halves the number of
races against a naive two-evaluations-per-iteration loop. `SAResult.races`
reports the true count.

`floors` is the binding gap floor per wave, `max(g_min, g*_sim(x_b))` from §5.
It defaults to `spec.gmin` for every wave: computing `g*_sim` is itself a
bisection of full races, so it is supplied once by the caller rather than
recomputed inside the chain. A gap move perturbs the slack above that
floor, and a split inserts its new gap at it.
"""
function anneal(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer,
                wc0::WaveConfig, spec::ObjectiveSpec, ref::ObjectiveReference,
                xspec::CrossingSpec;
                opts::SAOptions = SAOptions(),
                floors::Union{Nothing,AbstractVector{<:Real}} = nothing,
                kwargs...)
    mix = _scenario_mixing(kwargs)
    admissible(wc0, spec, N, ref, cfg; mixing = mix) ||
        throw(ArgumentError("the starting configuration is not admissible: " *
                            join(vcat(feasible(wc0, spec, N).reasons,
                                      within_horizon(wc0, ref, cfg) ? String[] :
                                      ["its schedule cannot finish inside SimConfig.endtime"],
                                      cap_admissible(wc0, N, mix) ? String[] :
                                      ["a wave is too small to carry mixing $mix under the cap"]),
                                 "; ")))
    fl0 = floors === nothing ? fill(spec.gmin, max(0, wc0.K - 1)) :
                               collect(Float64, floors)[1:max(0, wc0.K - 1)]
    all(r -> wc0.g[r] ≥ fl0[r], eachindex(fl0)) ||
        throw(ArgumentError("the starting configuration violates its gap floors " *
                            "($(wc0.g) against $(fl0)); a move repairs only the gap " *
                            "it touches, so a violating start is never repaired"))
    rng = Xoshiro(opts.seed)
    races = 0
    nfeas = 0
    nacc = 0

    flo(wc) = floors === nothing ? fill(spec.gmin, max(0, wc.K - 1)) :
                                   collect(Float64, floors)[1:max(0, wc.K - 1)]
    # Untruncated, for the split move: it inserts a gap at a boundary index that
    # can be K, one past the K-1 gaps the current configuration has.
    flo_all = floors === nothing ? Float64[] : collect(Float64, floors)

    M = opts.M0
    cur = wc0
    curest = saa(m, cfg, course, N, cur, spec, ref, xspec; M, kwargs...)
    races += 2 * M
    isfinite(curest.J) ||
        throw(ArgumentError("the starting configuration evaluates to a non-finite objective " *
                            "(J = $(curest.J)); with $(curest.terms[1].n_unfinished) runners " *
                            "unfinished it cannot seed a chain"))
    best, bestJ, bestterms = cur, curest.J, curest.terms[1]

    trace = SAStep[]
    T = opts.T0
    for t in 1:opts.iterations
        σ = opts.sigma0 * sqrt(T / opts.T0)
        u = rand(rng)
        move, prop = if u < opts.split_prob
            rand(rng, Bool) ? (:split, _move_split(rng, cur, spec, flo_all)) :
                              (:merge, _move_merge(rng, cur, spec))
        elseif rand(rng, Bool)
            (:quantile, _move_quantile(rng, cur, spec, σ))
        else
            (:gap, _move_gap(rng, cur, spec, flo(cur), σ, opts.epsilon))
        end

        if prop === nothing || !admissible(prop, spec, N, ref, cfg; mixing = mix)
            nfeas += 1
            push!(trace, SAStep(t, move, cur.K, curest.J, NaN, false, false, T, M))
            T *= opts.eta
            continue
        end

        est = saa(m, cfg, course, N, prop, spec, ref, xspec; M, kwargs...)
        races += 2 * M
        Δ = est.J - curest.J
        accept = Δ ≤ 0 || rand(rng) < exp(-Δ / T)
        if accept
            cur, curest = prop, est
            nacc += 1
            if est.J < bestJ
                best, bestJ, bestterms = prop, est.J, est.terms[1]
            end
        end
        push!(trace, SAStep(t, move, cur.K, curest.J, est.J, accept, true, T, M))

        T *= opts.eta
        # Variance annealing: more replicates once the chain is exploitative.
        if M < opts.Mmax && T < opts.anneal_at * opts.T0
            M = opts.Mmax
            curest = saa(m, cfg, course, N, cur, spec, ref, xspec; M, kwargs...)
            races += 2 * M
        end
    end
    return SAResult(best, bestJ, bestterms, trace, races, nfeas, nacc)
end

"""
    acceptance_rate(r::SAResult) -> Float64

Accepted proposals as a fraction of those that were actually evaluated —
infeasible proposals are excluded, since they were never a choice the chain
made. A healthy anneal starts high and falls as the temperature does; a rate
near zero throughout means `T0` is too low for the scale of `J`.
"""
function acceptance_rate(r::SAResult)
    ev = count(s -> s.feasible, r.trace)
    return ev == 0 ? 0.0 : r.accepted / ev
end
