# Bayesian optimisation over wave configurations — Method 1 of the follow-up
# paper's §6.
#
# WHY THE GP IS WRITTEN OUT RATHER THAN IMPORTED. §6's code box recommends
# building the surrogate on AbstractGPs.jl. It is a fair recommendation in
# general, and it is not taken here for a specific reason: the paper states the
# posterior in closed form,
#
#     μ_n(ξ) = kₙ(ξ)ᵀ(Kₙ + σ_n² I)⁻¹ y,
#     σ_n²(ξ) = k(ξ,ξ) − kₙ(ξ)ᵀ(Kₙ + σ_n² I)⁻¹ kₙ(ξ),
#
# together with the kernel and the acquisition. There is nothing to invent, the
# whole of it is sixty lines over a Cholesky factorisation, and writing it here
# means the tests can check it against the analytic facts it must satisfy —
# exact interpolation in the noiseless limit, variance vanishing at observed
# points, the prior recovered far away — rather than against another package's
# behaviour. It also keeps the dependency surface of a research package small.
# If the GP ever needs to do more than this, that is the moment to import one.
#
# THE DOMAIN IS CONTINUOUS, AND SO IS THE SURROGATE. Both `q` and `g` are real
# valued: the paper keeps the 5 % quantile and 15 s gap lattices only as a
# fallback, to be adopted if the continuous search proves less stable, and they
# are not part of the model. The GP therefore sees the decision space directly —
# candidates are drawn from the continuous admissible set and the surrogate is
# fitted on their scaled coordinates, with no quantisation anywhere between a
# proposal and the kernel. The grid-against-surrogate mismatch that §6 and
# finding I7 carried does not arise here.


"""
    GPSpec(; kwargs...)

Hyperparameters of the Matérn-5/2 ARD surrogate of §6.

- `lengthscale` : one per coordinate of the scaled `ξ`, or a scalar broadcast to
  all of them. ARD is the point: a gap and a quantile cutoff have no reason to
  vary on the same scale
- `sigma_f`     : signal amplitude
- `sigma_n`     : observation noise. **Not a nugget for conditioning** — it is
  the Monte-Carlo standard error of `Ĵ_M` itself, which is what distinguishes
  this from a noiseless-GP setting. `SAAEstimate.stderr` measures it directly
- `jitter`      : added to the diagonal for the factorisation only

Matérn-5/2 is chosen over the squared exponential because `J` has a near-kink at
`g = g*_sim`, where an infinitely differentiable prior is badly misspecified.
"""
Base.@kwdef struct GPSpec
    lengthscale::Union{Float64,Vector{Float64}} = 0.25
    sigma_f::Float64 = 1.0
    sigma_n::Float64 = 0.02
    jitter::Float64  = 1e-10

    function GPSpec(lengthscale, sigma_f, sigma_n, jitter)
        all(>(0), lengthscale isa Number ? [lengthscale] : lengthscale) ||
            throw(ArgumentError("lengthscales must be positive, got $lengthscale"))
        sigma_f > 0 || throw(ArgumentError("sigma_f must be positive, got $sigma_f"))
        sigma_n ≥ 0 || throw(ArgumentError("sigma_n must be ≥ 0, got $sigma_n"))
        jitter ≥ 0 || throw(ArgumentError("jitter must be ≥ 0, got $jitter"))
        return new(lengthscale, Float64(sigma_f), Float64(sigma_n), Float64(jitter))
    end
end

_ls(spec::GPSpec, d::Int) =
    spec.lengthscale isa Number ? fill(Float64(spec.lengthscale), d) :
        (length(spec.lengthscale) == d ? spec.lengthscale :
         throw(ArgumentError("expected $d lengthscales, got $(length(spec.lengthscale))")))

"""
    matern52(r, sigma_f) -> Float64

`σ_f²(1 + √5 r + 5r²/3) exp(−√5 r)`, the Matérn-5/2 covariance at ARD-scaled
distance `r`. Twice differentiable and no more, which is the property being
bought.
"""
function matern52(r::Real, sigma_f::Real)
    s = sqrt(5) * r
    return sigma_f^2 * (1 + s + s^2 / 3) * exp(-s)
end

_ard(a::AbstractVector, b::AbstractVector, ls::Vector{Float64}) =
    sqrt(sum(((a[i] - b[i]) / ls[i])^2 for i in eachindex(a)))

"""
    GPFit

A fitted surrogate: the design, the observations, and the Cholesky factor of
`Kₙ + σ_n² I` so that a posterior query is two triangular solves.
"""
struct GPFit
    X::Matrix{Float64}          # d × n, columns are design points
    y::Vector{Float64}
    L::LowerTriangular{Float64,Matrix{Float64}}
    alpha::Vector{Float64}
    ls::Vector{Float64}
    spec::GPSpec
end

Base.show(io::IO, f::GPFit) =
    print(io, "GPFit(", size(f.X, 1), "d, n = ", length(f.y),
          ", σ_n = ", round(f.spec.sigma_n; digits = 4), ")")

"""
    fit_gp(X, y, spec) -> GPFit

Condition the prior on `n` observations, `X` being `d × n`.

The factorisation is of `Kₙ + (σ_n² + jitter) I`. With `σ_n > 0` this is
well conditioned by construction; the jitter exists only for the `σ_n = 0`
case, which the tests use to check exact interpolation.
"""
function fit_gp(X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, spec::GPSpec)
    d, n = size(X)
    n == length(y) ||
        throw(ArgumentError("X has $n columns but y has $(length(y)) entries"))
    n ≥ 1 || throw(ArgumentError("need at least one observation"))
    ls = _ls(spec, d)
    Xf = Matrix{Float64}(X)
    K = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        K[i, j] = matern52(_ard(view(Xf, :, i), view(Xf, :, j), ls), spec.sigma_f)
    end
    @inbounds for i in 1:n
        K[i, i] += spec.sigma_n^2 + spec.jitter
    end
    C = cholesky(Symmetric(K))
    yf = Vector{Float64}(y)
    return GPFit(Xf, yf, C.L, C \ yf, ls, spec)
end

"""
    posterior(f::GPFit, ξ) -> (mean, variance)

The closed form of §6, evaluated at one point. Variance is clamped at zero:
`k(ξ,ξ) − vᵀv` is non-negative in exact arithmetic and can go slightly negative
in floating point at a design point, where the true value is zero.
"""
function posterior(f::GPFit, ξ::AbstractVector{<:Real})
    n = length(f.y)
    k = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        k[i] = matern52(_ard(ξ, view(f.X, :, i), f.ls), f.spec.sigma_f)
    end
    μ = dot(k, f.alpha)
    v = f.L \ k
    σ2 = matern52(0.0, f.spec.sigma_f) - dot(v, v)
    return μ, max(0.0, σ2)
end

"""
    expected_improvement(f::GPFit, ξ, ybest) -> Float64

`EI(ξ) = σ(ξ)[zΦ(z) + φ(z)]`, `z = (y_best − μ(ξ))/σ(ξ)`, for a **minimisation**
problem. Zero where the posterior is certain, which is exactly the behaviour
that stops the search re-proposing a point it has already measured.
"""
function expected_improvement(f::GPFit, ξ::AbstractVector{<:Real}, ybest::Real)
    μ, σ2 = posterior(f, ξ)
    σ = sqrt(σ2)
    σ ≤ 0 && return 0.0
    z = (ybest - μ) / σ
    return σ * (z * _Φ(z) + _φ(z))
end

_φ(z) = exp(-z^2 / 2) / sqrt(2π)
_Φ(z) = 0.5 * (1 + erf(z / sqrt(2)))

# `erf` without pulling in SpecialFunctions for one call: Abramowitz & Stegun
# 7.1.26, |ε| < 1.5e-7, which is far below the Monte-Carlo noise on ŷ that the
# acquisition is comparing against.
function erf(x::Real)
    s = sign(x); x = abs(x)
    t = 1 / (1 + 0.3275911x)
    y = 1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t +
             0.254829592) * t * exp(-x^2)
    return s * y
end

# --------------------------------------------------------------------------
# Encoding a configuration as a GP input
# --------------------------------------------------------------------------

# ξ = (q₁…q_{K-1}, g₁…g_{K-1}), each scaled to [0,1]: the quantile cutoffs are
# already there and pass through unchanged, the gaps by their position in
# [gmin, gmax]. Both coordinates are continuous, so this is a rescaling and
# nothing else — no rounding and no snapping. The scaling matters because the
# ARD lengthscales are shared across coordinates by default, and a gap in
# seconds against a quantile in (0,1) would otherwise differ by two orders.
function _encode(wc::WaveConfig, spec::ObjectiveSpec)
    K = wc.K
    ξ = Vector{Float64}(undef, 2 * (K - 1))
    @inbounds for r in 1:(K - 1)
        ξ[r] = wc.q[r]
        ξ[K - 1 + r] = (wc.g[r] - spec.gmin) / (spec.gmax - spec.gmin)
    end
    return ξ
end

"""
    random_config(rng, K, spec, N) -> Union{WaveConfig,Nothing}

A uniformly drawn admissible configuration at fixed `K`, delegating to
[`random_waveconfig`](@ref): wave shares from a flat Dirichlet subject to the
minimum share `δ_q`, gaps uniform on `[gmin, gmax]`. Both coordinates are
**continuous** — there is no lattice to draw from and nothing is rounded.

Returns `nothing` when no configuration exists at this `K` at all (`K·δ_q > 1`),
when the rejection draw did not land in the admissible set, or when the result
fails [`feasible`](@ref); the caller resamples. Rejection is cheaper here than
characterising the admissible set, since `feasible` costs nothing.

`N` is kept because the contract is "admissible or `nothing`" and that is what
`feasible` decides. It is still passed through rather than dropped: the
deterministic feasible set no longer depends on `N` (the capacity bound that did
is gone), so the check now only adds the one condition `random_waveconfig` does
not itself enforce, `K ≤ spec.Kmax`.
"""
function random_config(rng, K::Integer, spec::ObjectiveSpec, N::Integer)
    wc = random_waveconfig(rng, K, spec)
    wc === nothing && return nothing
    return feasible(wc, spec, N).ok ? wc : nothing
end

"""
    BOResult

What [`bayesopt`](@ref) found and what it cost.

- `best`, `best_J`, `best_terms` : the incumbent and its five-term vector
- `history`  : every `(K, WaveConfig, Ĵ)` evaluated, in order
- `races`    : full simulations consumed
- `pulls`    : evaluations spent on each `K`, the bandit's allocation
"""
struct BOResult
    best::WaveConfig
    best_J::Float64
    best_terms::ObjectiveTerms
    history::Vector{Tuple{Int,WaveConfig,Float64}}
    races::Int
    pulls::Vector{Int}
    discarded::Int
end

Base.show(io::IO, r::BOResult) =
    print(io, "BOResult(K = ", r.best.K, ", Ĵ = ", round(r.best_J; digits = 4),
          ", ", length(r.history), " evaluations, pulls = ", r.pulls,
          ", ", r.races, " races", r.discarded > 0 ? ", $(r.discarded) discarded" : "", ")")

"""
    bayesopt(m, cfg, course, N, spec, ref, xspec; kwargs...) -> BOResult

Bayesian optimisation over wave configurations, with one GP per wave count and a
bandit allocating evaluations between them.

`K` is discrete and a GP over a mixed space is a different object, so §6 runs
`K_max` independent surrogates and spends the budget across them by an
upper-confidence rule on each arm's incumbent — the arm that currently looks
best, allowing for how little has been spent on it, gets the next evaluation.
Arms with no feasible configuration at all — the minimum wave share leaves `K`
empty whenever `K·δ_q > 1` — are dropped rather than starved.

Keyword arguments
- `Ks`          : wave counts to consider, default `1:spec.Kmax`
- `n_init`      : initial design points per arm
- `budget`      : evaluations after the initial design
- `M`           : SAA replicates, held fixed; CRN throughout
- `n_candidates`: admissible configurations scored per acquisition step. The
  acquisition is maximised by scoring a random sample of the **continuous**
  admissible set rather than by a gradient method, and that is a trade rather
  than a free choice: the domain is an ordered simplex in `q` crossed with a box
  in `g`, so a projected-gradient maximiser would need restarts and a projection,
  while random search needs neither and the acquisition itself is cheap. The
  price is blunter maxima, and `n_candidates` is the knob that buys them back
- `ucb_c`       : exploration constant of the bandit over `K`
"""
function bayesopt(m::ModelSpec, cfg::SimConfig, course::Course, N::Integer,
                  spec::ObjectiveSpec, ref::ObjectiveReference, xspec::CrossingSpec;
                  Ks::AbstractVector{<:Integer} = 1:spec.Kmax,
                  n_init::Integer = 4, budget::Integer = 20, M::Integer = 2,
                  n_candidates::Integer = 200, ucb_c::Real = 0.5,
                  gp::GPSpec = GPSpec(), seed::Integer = 20260925, kwargs...)
    rng = Xoshiro(seed)
    mix = _scenario_mixing(kwargs)    # the scenario, for the cap on foreign runners
    arms = collect(Int, Ks)
    races = 0
    hist = Tuple{Int,WaveConfig,Float64}[]
    designs = Dict{Int,Vector{WaveConfig}}()
    values  = Dict{Int,Vector{Float64}}()
    terms   = Dict{Int,Vector{ObjectiveTerms}}()

    # A non-finite evaluation is COUNTED but never recorded into the surrogate.
    # Fitting a GP on one returns NaN for every acquisition score; `ei > best` is
    # false for NaN, so no candidate is ever chosen and the search burns its
    # remaining budget proposing nothing. That is what happened on the first full
    # run — 19 evaluations of a budget of 120, and a NaN answer. The horizon
    # guard should prevent these reaching here at all; this is the second line of
    # defence, and `discarded` reports how often it was needed.
    discarded = Ref(0)
    function record!(K, wc)
        e = saa(m, cfg, course, N, wc, spec, ref, xspec; M, kwargs...)
        races += 2 * M
        if !isfinite(e.J)
            discarded[] += 1
            return Inf
        end
        push!(get!(designs, K, WaveConfig[]), wc)
        push!(get!(values, K, Float64[]), e.J)
        push!(get!(terms, K, ObjectiveTerms[]), e.terms[1])
        push!(hist, (K, wc, e.J))
        return e.J
    end

    # Initial design. An arm that cannot produce a feasible configuration at all
    # is removed here rather than left to be sampled forever.
    #
    # K = 1 gets ONE design point, not n_init. It has exactly one configuration,
    # WaveConfig(1), and under common random numbers a second evaluation of it
    # returns the same number for the same seeds — n_init of them is n_init−1
    # races bought for no information.
    live = Int[]
    for K in arms
        target = K == 1 ? 1 : n_init
        got = 0
        for _ in 1:(50 * n_init)
            got ≥ target && break
            wc = random_config(rng, K, spec, N)
            wc === nothing && continue
            admissible(wc, spec, N, ref, cfg; mixing = mix) || continue
            isfinite(record!(K, wc)) && (got += 1)   # a discarded evaluation is not a design point
        end
        got > 0 && push!(live, K)
    end
    isempty(live) && throw(ArgumentError("no feasible configuration exists for any K in " *
                                         "$(collect(Ks)) at N = $N under this ObjectiveSpec"))

    # Only arms with a ξ to optimise enter the bandit. K = 1 is a single point:
    # once evaluated there is nothing further to learn about it, and leaving it
    # in the arm set lets it win selections and consume budget iterations that
    # produce no evaluation at all. That is not a tie-breaking nuisance — its
    # incumbent is noiseless by construction, so its UCB score never widens, and
    # it can take most of a run. It stays in `live` for the incumbent and for
    # reporting; it is simply not a thing the search can spend on.
    optimisable = [K for K in live if K > 1]

    for _ in 1:budget
        isempty(optimisable) && break
        # Bandit over K: pick the arm whose incumbent looks best once the
        # thinness of its evidence is allowed for.
        total = sum(length(values[K]) for K in optimisable)
        K = optimisable[argmin([minimum(values[k]) -
                                ucb_c * sqrt(log(total + 1) / length(values[k]))
                                for k in optimisable])]

        X = reduce(hcat, (_encode(wc, spec) for wc in designs[K]))
        f = fit_gp(X, values[K], gp)
        ybest = minimum(values[K])
        bestξ, bestEI, bestwc = nothing, -Inf, nothing
        for _ in 1:n_candidates
            wc = random_config(rng, K, spec, N)
            wc === nothing && continue
            admissible(wc, spec, N, ref, cfg; mixing = mix) || continue
            ξ = _encode(wc, spec)
            ei = expected_improvement(f, ξ, ybest)
            if ei > bestEI
                bestEI, bestξ, bestwc = ei, ξ, wc
            end
        end
        bestwc === nothing && continue
        record!(K, bestwc)
    end

    bi = argmin([h[3] for h in hist])
    K★, wc★, J★ = hist[bi]
    k★ = findfirst(w -> w === wc★, designs[K★])
    return BOResult(wc★, J★, terms[K★][k★], hist, races,
                    [haskey(values, K) ? length(values[K]) : 0 for K in arms],
                    discarded[])
end
