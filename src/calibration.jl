# §4 of the follow-up paper: per-runner calibration from split-time data, and
# the synthetic population the full-scale simulator reads at initialisation.
#
# WHY PER-RUNNER LEAST SQUARES AND NOT A MIXED MODEL. §4's body specifies "for
# each runner, a single joint model" — joint across the TERMS (elevation,
# momentum and fatigue estimated together rather than sequentially), not across
# runners. A linear mixed model would return shrunk BLUPs, and the shrinkage
# falls on exactly the quantity `conditional_fit` then regresses on v̄, biasing
# its slope toward zero. It would also not identify: random slopes on both
# elevation terms plus fatigue is a 4×4-or-larger covariance from 14 clusters.
# Every runner here has at least 22 splits, so no-pooling is well conditioned —
# 15 residual degrees of freedom on the widest specification.
#
# WHAT §4 CURRENTLY REPORTS. Its figures — 12/14 and 10/14 significant, mean
# R² = 0.386, and r = 0.533, −0.853, 0.519 — are reproduced exactly by the
# `:elevation` specification below, with the third correlation coming from a
# separate univariate fit on `frac_race`. That is two sequential univariate
# fits, which is what §4's own text forbids. All three specifications are
# available here so the rewrite can be done against measured numbers.

"""
    RunnerFit

One runner's calibration.

`alpha` and `eta` are the uphill and downhill responses in percent speed
deviation per metre of elevation change over the kilometre, which is how Fig. 2
of the paper plots them. [`slope_up_lin`](@ref) converts them to the
simulator's units.
"""
struct RunnerFit
    runner::String
    n::Int
    vbar::Float64            # m/s
    alpha::Float64           # %/m, uphill
    eta::Float64             # %/m, downhill
    alpha_quad::Float64      # %/m², uphill
    eta_quad::Float64        # %/m², downhill
    momentum::Float64        # on the previous split's deviation
    fatigue::Float64         # percentage points per unit race fraction
    r2::Float64
    dof::Int
    alpha_sig::Bool
    eta_sig::Bool
end

Base.show(io::IO, f::RunnerFit) =
    print(io, "RunnerFit(", f.runner, ", n=", f.n, ", v̄=", round(f.vbar; digits = 2),
          " m/s, α=", round(f.alpha; digits = 3), ", η=", round(f.eta; digits = 3),
          ", R²=", round(f.r2; digits = 3), ")")

"""
    slope_up_lin(f), slope_down_lin(f)

The simulator's additive slope coefficients, m/s per unit slope.

`speed_dev_pct = α·elev_up` with `elev_up` in metres gained over the kilometre,
so a slope `s` means `elev_up = 1000s` and a fractional speed change of `10·α·s`;
the speed law adds `mslope·s` to `v̄`, hence `mslope = 10·v̄·α`.

Checked against the published prior: the fourteen calibrated runners give a mean
of −8.96 with 12 of 14 inside the `Uniform(-13,-3)` that [`sample_population`](@ref)
draws from, which is independent corroboration of this conversion.
"""
slope_up_lin(f::RunnerFit)   = 10 * f.vbar * f.alpha
slope_down_lin(f::RunnerFit) = 10 * f.vbar * f.eta

# --------------------------------------------------------------------------
# Reading the data
# --------------------------------------------------------------------------

const REQUIRED_COLUMNS = ("runner", "race_id", "lap", "speed_dev_pct",
                          "baseline_speed", "elev_up", "elev_down", "frac_race")

"""
    load_splits(path) -> DataFrame

Read the split-time data, sorted by `(runner, race_id, lap)`, with `prev_dev`
derived: the previous kilometre's speed deviation within the same runner–race
pair.

`prev_dev` is **not** a column of the file. The momentum term needs it and it
has to be built. The first split of each pair has no predecessor, so its
`prev_dev` is `missing`; the rows are KEPT, and `fit_runners` drops them only
for a specification that actually uses the lag. Dropping them up front would
cost 88 of 1243 rows for the elevation-only fit, which does not need them — and
that is enough to move every number §4 reports.

Grouping is by `(runner, race_id)` and **not** by `race_id` alone. The file holds
11 races across 88 runner–race pairs, so grouping by race would chain one
runner's sequence onto the next runner's and measure a lag across a boundary
where no such relationship exists.
"""
function load_splits(path::AbstractString)
    isfile(path) || throw(ArgumentError("no split-time data at $path"))
    df = CSV.read(path, DataFrame)
    for c in REQUIRED_COLUMNS
        hasproperty(df, Symbol(c)) ||
            throw(ArgumentError("column $c missing from $path"))
    end
    sort!(df, [:runner, :race_id, :lap])

    df.prev_dev = Vector{Union{Missing,Float64}}(missing, nrow(df))
    for pair in groupby(df, [:runner, :race_id])
        n = nrow(pair)
        n > 1 && (pair.prev_dev[2:n] = pair.speed_dev_pct[1:n-1])
    end
    any(!ismissing, df.prev_dev) ||
        throw(ArgumentError("no runner-race pair in $path has two consecutive splits"))
    return df
end

# --------------------------------------------------------------------------
# Least squares
# --------------------------------------------------------------------------

# Ordinary least squares with the pieces a t-test needs. Written out rather than
# taken from GLM.jl: it is six lines and it is the only regression the package
# performs on a design matrix it did not build itself.
function _ols(X::AbstractMatrix, y::AbstractVector)
    n, k = size(X)
    n > k || throw(ArgumentError("need more observations than coefficients, got $n and $k"))
    b = X \ y
    r = y - X * b
    s2 = dot(r, r) / (n - k)
    se = sqrt.(max.(diag(inv(X'X)) .* s2, 0.0))
    r2 = 1 - dot(r, r) / sum(abs2, y .- mean(y))
    return (b = b, se = se, t = b ./ se, r2 = r2, dof = n - k, resid = r)
end

# Two-sided 5 % critical value of Student's t, accurate to ~1e-3 for ν ≥ 10,
# which is well inside every margin it is used to decide here.
_tcrit(ν::Integer) = ν ≤ 0 ? Inf : 1.95996 + 2.3739 / ν + 3.1181 / ν^2

"""
    design(rows, spec) -> (X, index)

The design matrix for one runner, and where `(α, η, α₂, η₂, momentum, fatigue)`
sit in the coefficient vector — `0` meaning the specification omits that term.

- `:elevation` — `1 + elev_up + elev_down`. **The specification §4's reported
  numbers actually came from**, notwithstanding that §4 specifies the joint model.
- `:joint` — adds `prev_dev` and `frac_race`, so that the momentum and fatigue
  terms are estimated together with the elevation response rather than after it.
- `:quadratic` — adds `elev_up²` and `elev_down²`, the asymmetric quadratic
  response the enriched model carries as `β_i` and `θ_i`. The default, because it
  is the only specification that fills the whole parameter vector from data.
"""
function design(rows, spec::Symbol)
    o  = ones(nrow(rows))
    up = Vector{Float64}(rows.elev_up)
    dn = Vector{Float64}(rows.elev_down)
    spec === :elevation && return [o up dn], (a = 2, e = 3, aq = 0, eq = 0, m = 0, f = 0)

    pd = Vector{Float64}(rows.prev_dev)
    fr = Vector{Float64}(rows.frac_race)
    spec === :joint && return [o up dn pd fr], (a = 2, e = 3, aq = 0, eq = 0, m = 4, f = 5)
    spec === :quadratic &&
        return [o up up .^ 2 dn dn .^ 2 pd fr], (a = 2, e = 4, aq = 3, eq = 5, m = 6, f = 7)

    throw(ArgumentError("specification must be :elevation, :joint or :quadratic " *
                        "(or :centred, in fit_runners only), got $(repr(spec))"))
end

# A column of one runner's rows as deviations from its mean in each race.
function _centred_by_race(rows, col::Symbol)
    x = Vector{Float64}(rows[!, col])
    out = similar(x)
    for r in unique(rows.race_id)
        i = findall(isequal(r), rows.race_id)
        out[i] .= x[i] .- mean(x[i])
    end
    return out
end

# The `:centred` specification, the model the paper's calibration section states:
# for one runner, the split's speed deviation regressed on the metres climbed, the
# metres descended and the race fraction, each as a deviation from its mean in the
# race, with no intercept and no lag. That is least squares with one intercept per
# race (Frisch–Waugh–Lovell), so the coefficients are the same whether the response
# is centred by race or not; it is centred here, so that R² is the share of the
# within-race variance explained and the residual degrees of freedom count the race
# intercepts, `n − 3 − races`.
#
# The trend is in the model so that a drift of pace is not read as a response to
# hills; the field takes the two slope coefficients only. Significance is the
# ordinary t-test of this fit, not the race-clustered one of the paper's tables.
function _fit_centred(rows)
    y  = _centred_by_race(rows, :speed_dev_pct)
    X  = hcat(_centred_by_race(rows, :elev_up), _centred_by_race(rows, :elev_down),
              _centred_by_race(rows, :frac_race))
    n  = length(y)
    nr = length(unique(rows.race_id))
    dof = n - 3 - nr
    dof > 0 || throw(ArgumentError("runner $(first(rows.runner)): $n splits in $nr races " *
                                   "leave no residual degree of freedom for :centred"))
    rank(X) == 3 ||
        throw(ArgumentError("runner $(first(rows.runner)): climb, descent and race fraction " *
                            "are collinear within its races; :centred is not identified"))
    b  = X \ y
    r  = y - X * b
    s2 = dot(r, r) / dof
    se = sqrt.(max.(diag(inv(X'X)) .* s2, 0.0))
    tc = _tcrit(dof)
    return RunnerFit(String(first(rows.runner)), n, mean(rows.baseline_speed) / 3.6,
                     b[1], b[2], 0.0, 0.0, 0.0, b[3], 1 - dot(r, r) / dot(y, y), dof,
                     abs(b[1] / se[1]) > tc, abs(b[2] / se[2]) > tc)
end

"""
    fit_runners(df; spec = :joint) -> Vector{RunnerFit}

One independent least-squares fit per runner, pooling that runner's own races.

`spec = :centred` is the model the paper states: climb, descent and race fraction as
deviations from their race means, no lag of the response (`_fit_centred`). The other
specifications are those of [`design`](@ref); `:joint`, with the previous split's
deviation as a regressor, is the one the first calibrated field was built from.
"""
function fit_runners(df::DataFrame; spec::Symbol = :joint)
    fits = RunnerFit[]
    if spec === :centred
        for group in groupby(df, :runner)
            push!(fits, _fit_centred(group))
        end
        return fits
    end
    for group in groupby(df, :runner)
        # The lag costs one row per runner-race pair, so only the
        # specifications that use it pay for it. Dropping those rows for the
        # elevation-only fit would lose 88 of 1243 and move every number §4
        # reports.
        rows = spec === :elevation ? group : dropmissing(DataFrame(group), :prev_dev)
        X, ix = design(rows, spec)
        f = _ols(X, Vector{Float64}(rows.speed_dev_pct))
        tc = _tcrit(f.dof)
        coef(i) = i == 0 ? 0.0 : f.b[i]
        push!(fits, RunnerFit(String(first(rows.runner)), nrow(rows),
                              mean(rows.baseline_speed) / 3.6,   # the file is km/h
                              f.b[ix.a], f.b[ix.e], coef(ix.aq), coef(ix.eq),
                              coef(ix.m), coef(ix.f), f.r2, f.dof,
                              abs(f.t[ix.a]) > tc, abs(f.t[ix.e]) > tc))
    end
    return fits
end

# --------------------------------------------------------------------------
# Leave-one-race-out validation
# --------------------------------------------------------------------------

"""
    LOROScore

One runner's leave-one-race-out score.

- `nraces` — races the runner appears in, counted on the *raw* group;
- `nfolds` — folds that were actually run, which is `nraces` minus the races
  that could not be held out (see [`loro_r2`](@ref));
- `r2_in` — R² of the fit on all of this runner's own data, the quantity
  [`fit_runners`](@ref) reports;
- `r2_out` — R² of the held-out predictions pooled over the folds, `NaN` when
  no fold could be run.

`r2_out` is **not** bounded below by zero. A negative value says the fitted
model predicts the held-out race worse than that race's own mean does, which is
a real and informative outcome, not a failure of the computation.
"""
struct LOROScore
    runner::String
    nraces::Int
    r2_in::Float64
    r2_out::Float64
    nfolds::Int
end

Base.show(io::IO, s::LOROScore) =
    print(io, "LOROScore(", s.runner, ", ", s.nraces,
          s.nraces == 1 ? " race, " : " races, ", s.nfolds, " folds, ",
          "R²_in=", round(s.r2_in; digits = 3),
          ", R²_out=", isnan(s.r2_out) ? "NaN" : string(round(s.r2_out; digits = 3)), ")")

# One runner's folds, given that runner's full design and response.
#
# Split out of `loro_r2` so the arithmetic runs on a concrete `Matrix{Float64}`
# and `Vector{Float64}` instead of on the `Any`-typed columns a
# `GroupedDataFrame` hands back.
#
# Returns the pooled residual sum of squares, the pooled held-out response, and
# the number of folds run.
function _loro_folds(X::Matrix{Float64}, y::Vector{Float64},
                     rid::AbstractVector, races::AbstractVector)
    k = size(X, 2)
    ss_res = 0.0
    held = Float64[]
    sizehint!(held, length(y))
    nfolds = 0
    for r in races
        test = findall(isequal(r), rid)
        # A race can be empty here without being empty in the data: the lag
        # costs each runner-race pair its first split, so a one-split race
        # disappears under `:joint` and `:quadratic`. Holding out nothing is
        # not a fold.
        isempty(test) && continue
        train = findall(!isequal(r), rid)
        Xtr = X[train, :]
        # A fold is scored only when its TRAINING design has full column rank.
        # Rank deficiency is not pathological here: a runner can have one hilly
        # race and the rest flat, and holding out the hilly one leaves `elev_up`
        # identically zero. The remaining coefficient is then unidentified, and
        # whatever a minimum-norm solve puts there would be scored against a
        # race that is the only evidence for it — a number with no out-of-sample
        # content. Such folds are dropped and `nfolds` records it. The tolerance
        # is `rank`'s own default, `min(n,k)·eps`, which is the right scale for
        # a design whose columns are O(10) metres and O(1) fractions.
        size(Xtr, 1) > k && rank(Xtr) == k || continue
        # Only the coefficients are needed. `_ols` would additionally form and
        # invert XᵀX for standard errors this never uses; `\` is the same
        # pivoted-QR solve it takes its own `b` from.
        b = Xtr \ y[train]
        yte = y[test]
        ss_res += sum(abs2, yte .- X[test, :] * b)
        append!(held, yte)
        nfolds += 1
    end
    return ss_res, held, nfolds
end

"""
    loro_r2(df; spec = :joint) -> Vector{LOROScore}

Leave-one-race-out validation of the per-runner speed law, one score per runner.

For each runner and each of that runner's races: fit `spec` on the runner's
**remaining** races, predict the held-out race's splits, and accumulate. The
score is the R² of those pooled held-out predictions. It separates a fit that
describes its own data from one that transfers to a race it has not seen; §4 of
the paper rests on this, reporting a mean in-sample R² of 0.386 against a
mean leave-one-race-out R² of 0.350 at `spec = :elevation`.

WHY THE HELD-OUT MEAN IN THE DENOMINATOR. `r2_out` is `1 - SS_res/SS_tot` with
`SS_tot` taken about the mean of the **held-out** response, not the training
one. With the training mean there, a model that simply predicts the training
mean scores above zero whenever the held-out race is centred elsewhere — which
is a statement about two sample means, not a claim that the model generalises.
Against the held-out mean, zero means exactly "no better than knowing this
race's own average pace", which is the comparison §4 is making.

Pooling the folds before dividing, rather than averaging per-fold R²s, has a
second consequence worth stating: when every fold runs, each usable split is
held out exactly once, so the pooled held-out sample *is* the runner's whole
usable sample and `r2_out` carries the same denominator as `r2_in`. The two are
then differences in `SS_res` alone and are directly comparable. A skipped fold
breaks that identity, which is why `nfolds` is reported beside `nraces`.

A RUNNER WITH ONE RACE. Leave-one-race-out is undefined for them: holding out
their only race leaves nothing to fit on. They are returned, with `nfolds = 0`
and `r2_out = NaN`, rather than dropped — the paper requires the case be
named — and [`loro_summary`](@ref) excludes them from the pooled mean and says
so. The real data has exactly one such runner.
"""
function loro_r2(df::DataFrame; spec::Symbol = :joint)
    scores = LOROScore[]
    for group in groupby(df, :runner)
        # The same rule `fit_runners` uses: only the specifications that read
        # the lag pay the one row per runner-race pair that it costs.
        rows = spec === :elevation ? group : dropmissing(DataFrame(group), :prev_dev)
        X, _ = design(rows, spec)
        y = Vector{Float64}(rows.speed_dev_pct)
        r2_in = _ols(X, y).r2

        # Races are counted on the raw group, so a race that the lag empties is
        # still counted and shows up as the gap between `nraces` and `nfolds`.
        races = unique(group.race_id)
        ss_res, held, nfolds = _loro_folds(X, y, rows.race_id, races)

        ss_tot = isempty(held) ? 0.0 : sum(abs2, held .- mean(held))
        # No clamping: a negative r2_out is the honest report that the model
        # transfers worse than the held-out race's own mean.
        r2_out = (nfolds == 0 || ss_tot == 0) ? NaN : 1 - ss_res / ss_tot

        push!(scores, LOROScore(String(first(rows.runner)), length(races),
                                r2_in, r2_out, nfolds))
    end
    return scores
end

"""
    LOROSummary

The pooled picture across runners, as [`loro_summary`](@ref) builds it.

Two in-sample means are carried, deliberately. `mean_r2_in` is over **every**
runner and is the figure §4 quotes as 0.386; `mean_r2_in_scored` is over the
runners the out-of-sample mean could use. Only the second is a like-for-like
comparison with `mean_r2_out`, because the first averages over a runner the
second cannot include. Quoting 0.386 against 0.350 compares two different runner
sets by one runner; the like-for-like pair is `mean_r2_in_scored` against
`mean_r2_out`.
"""
struct LOROSummary
    nrunners::Int
    nfolds::Int
    mean_r2_in::Float64
    mean_r2_in_scored::Float64
    mean_r2_out::Float64
    excluded::Vector{LOROScore}
end

nscored(s::LOROSummary) = s.nrunners - length(s.excluded)

function Base.show(io::IO, ::MIME"text/plain", s::LOROSummary)
    k = nscored(s)
    println(io, "Leave-one-race-out over ", s.nrunners, " runners, ",
            s.nfolds, " folds run")
    println(io, "  mean in-sample     R² = ", round(s.mean_r2_in; digits = 3),
            "   (all ", s.nrunners, " runners)")
    println(io, "  mean in-sample     R² = ", round(s.mean_r2_in_scored; digits = 3),
            "   (the ", k, " scored runners — the like-for-like figure)")
    print(io, "  mean out-of-sample R² = ", round(s.mean_r2_out; digits = 3),
          "   (the ", k, " scored runners)")
    if !isempty(s.excluded)
        print(io, "\n  excluded from the out-of-sample mean: ", length(s.excluded),
              " of ", s.nrunners, " runners")
        for e in s.excluded
            print(io, "\n    ", e.runner, " — ",
                  e.nraces == 1 ?
                      "appears in a single race, so holding it out leaves nothing to fit on" :
                      "none of its $(e.nraces) races left a training design of full rank")
        end
        print(io, "\n  (their in-sample R² is defined and IS included in the ",
              s.nrunners, "-runner mean above.)")
    end
    return nothing
end

Base.show(io::IO, s::LOROSummary) =
    print(io, "LOROSummary(", s.nrunners, " runners, ", nscored(s), " scored, ",
          "R²_in=", round(s.mean_r2_in; digits = 3),
          ", R²_out=", round(s.mean_r2_out; digits = 3), ")")

"""
    loro_summary(scores) -> LOROSummary
    loro_summary(df; spec = :joint) -> LOROSummary

Pool [`loro_r2`](@ref) across runners.

Runners with no runnable fold are kept in `excluded`, named with the reason, and
left out of `mean_r2_out` and `mean_r2_in_scored`. They are *not* left out of
`mean_r2_in`: their in-sample R² is perfectly well defined, and §4's 0.386 is a
mean over all fourteen.

The means are unweighted across runners, matching §4's own wording ("mean ... R²
across runners"). Weighting by split count would be a different and equally
defensible statistic, and would not reproduce the published figure.
"""
function loro_summary(scores::AbstractVector{LOROScore})
    isempty(scores) && throw(ArgumentError("no runners to summarise"))
    scored = filter(s -> s.nfolds > 0, scores)
    isempty(scored) &&
        throw(ArgumentError("no runner has a runnable leave-one-race-out fold; " *
                            "every runner appears in a single race"))
    return LOROSummary(length(scores),
                       sum(s.nfolds for s in scores),
                       mean(s.r2_in for s in scores),
                       mean(s.r2_in for s in scored),
                       mean(s.r2_out for s in scored),
                       filter(s -> s.nfolds == 0, scores))
end

loro_summary(df::DataFrame; spec::Symbol = :joint) = loro_summary(loro_r2(df; spec = spec))

"""
    momentum_length(df; split_m = 1000.0) -> (lambda, r)

The memory length `λ`, from the lag-1 autocorrelation `r` of successive split
deviations: `λ = split_m / log(1/r)`.

One population-level scalar, deliberately not per-runner: `ψ` is formed at
runtime from `λ`, `δt` and each runner's own `v̄`, so the per-runner variation is
carried there and would be double-counted here.
"""
function momentum_length(df::DataFrame; split_m::Real = 1000.0)
    d = dropmissing(df, :prev_dev)
    r = cor(Vector{Float64}(d.speed_dev_pct), Vector{Float64}(d.prev_dev))
    0 < r < 1 || throw(ArgumentError("a memory length needs a lag-1 autocorrelation " *
                                     "in (0,1), got $r"))
    return (split_m / log(1 / r), r)
end

# --------------------------------------------------------------------------
# Population generation
# --------------------------------------------------------------------------

"""
    ConditionalFit

One parameter's dependence on baseline speed across the calibrated runners,
`value ≈ intercept + slope·v̄`, with `resid_sd` the scatter about that line.

`r` is reported because two of the three relationships §4 rests on are marginal
at n = 14 — the paper itself gives p = 0.050 and p = 0.057. The bootstrap
below is what carries that uncertainty into the population.
"""
struct ConditionalFit
    intercept::Float64
    slope::Float64
    resid_sd::Float64
    r::Float64
    n::Int
end

"""
    conditional_fit(y, vbar) -> ConditionalFit
"""
function conditional_fit(y::AbstractVector, vbar::AbstractVector)
    n = length(y)
    n == length(vbar) || throw(DimensionMismatch("y and vbar differ in length"))
    n ≥ 3 || throw(ArgumentError("need at least 3 runners to fit a line, got $n"))
    a, b, sd = _fit_line(vbar, y)
    return ConditionalFit(a, b, sd, cor(y, vbar), n)
end

# `y ~ 1 + x` in closed form, returning (intercept, slope, residual sd).
#
# The bootstrap calls this 5 × 10⁴ times on 14 points, so it avoids forming a
# design matrix: at that size the allocation and the 2×2 inverse dominate the
# arithmetic. Everything is a single pass over the data, and `Sxx` is hoisted
# by the caller where several parameters share one resample.
function _fit_line(x::AbstractVector, y::AbstractVector)
    n = length(x)
    xbar = mean(x)
    Sxx = zero(eltype(x))
    @inbounds @simd for i in eachindex(x)
        d = x[i] - xbar
        Sxx += d * d
    end
    Sxx > 0 || throw(ArgumentError("baseline speeds are constant; no line is identified"))
    ybar = mean(y)
    Sxy = zero(promote_type(eltype(x), eltype(y)))
    @inbounds @simd for i in eachindex(x)
        Sxy += (x[i] - xbar) * (y[i] - ybar)
    end
    slope = Sxy / Sxx
    intercept = ybar - slope * xbar
    rss = zero(typeof(slope))
    @inbounds @simd for i in eachindex(x)
        r = y[i] - (intercept + slope * x[i])
        rss += r * r
    end
    return (intercept, slope, sqrt(rss / (n - 2)))
end

# The five per-runner parameters that are conditioned on baseline speed, in the
# order `bootstrap_population` draws them. Only the first two reach the field; see
# the note on the random numbers in its docstring.
const CONDITIONED = (:alpha, :eta, :alpha_quad, :eta_quad, :fatigue)

"""
    bootstrap_population(rng, fits, N; distance_m, bin_edge) -> Population

The synthetic field. For each of the `N` runners, independently:

1. draw `v̄` by inverse-CDF sampling of the published finish-time distribution —
   the full published population, not the fourteen measured runners;
2. resample the fourteen calibrated runners **with replacement**;
3. **refit** the conditional regressions on that resample;
4. draw each parameter from the resample's own fitted line at this runner's `v̄`,
   plus noise from the resample's own residual scatter.

Step 3 is the point of the construction and the easiest to skip. Refitting
inside the loop is what propagates the `n = 14` estimation uncertainty into the
population; drawing from one fixed line plus residual noise carries only the
scatter about a line that is itself treated as known, and at n = 14 with two of
the three correlations marginal, that line is most of what is uncertain.

The resample's baseline speeds must not be constant or no line is identified;
such a draw is rejected and redrawn. With fourteen runners this is rare, but it
is possible and would otherwise divide by zero.

Performance: the parameters share one resample and therefore one set of
`x`-moments, which are computed once per runner rather than once per parameter.

# The random numbers

The field takes `α` and `η` only. The quadratic terms and the fatigue slope were
removed from the model on 2026-11-03 (the quadratics are zero in the `:joint` fits
anyway, and the drift a runner's pace shows over the race is now the pacing type
of [`PacedField`](@ref)). All five are still drawn, and the last three discarded,
so that every field drawn before that date is drawn again number for number: the
runs' calibrated journals rest on it. The pacing drift is left at 0.

# Outside the calibrated speeds

The finish-time distribution reaches well below the slowest calibrated runner (about
a third of a field of 10⁴ under the 33 runners of the paper), and there the fitted
lines are extrapolated. Two keywords bound that, both `false` by default, which is
the field of every record made before 2026-12-04, number for number:

- `clamp_speed = true` evaluates each line at the runner's speed clamped to the range
  of the `fits`' own speeds, so that outside it the conditional mean of a coefficient
  is held at its value at the nearest end. The coefficients are in per cent of speed
  per metre, so the runner's own speed still converts them to the law's units.
- `truncate_downhill = true` redraws a downhill coefficient that is not negative, as
  `truncate_uphill` does for the uphill one: a runner who slows on a descent is the
  residual noise leaving the support when every calibrated runner speeds up on one.
  The redraws consume random numbers only when the first draw is refused.
"""
function bootstrap_population(rng::AbstractRNG, fits::Vector{RunnerFit}, N::Integer;
                              distance_m::Real = 10_000.0,
                              bin_edge::Symbol = :left,
                              truncate_uphill::Bool = true,
                              clamp_speed::Bool = false,
                              truncate_downhill::Bool = false)
    N ≥ 1 || throw(ArgumentError("need at least one runner, got N = $N"))
    nf = length(fits)
    nf ≥ 3 || throw(ArgumentError("need at least 3 calibrated runners, got $nf"))

    Q = finish_time_quantile(; bin_edge = bin_edge)
    vbar = [f.vbar for f in fits]
    vlo, vhi = extrema(vbar)
    # params[k, j] is parameter k of calibrated runner j; column-major, so one
    # runner's parameters are contiguous and the resample reads them together.
    params = Matrix{Float64}(undef, length(CONDITIONED), nf)
    for (k, name) in enumerate(CONDITIONED), j in 1:nf
        params[k, j] = getfield(fits[j], name)
    end

    v  = Vector{Float64}(undef, N)
    ul = Vector{Float64}(undef, N)
    dl = Vector{Float64}(undef, N)

    idx  = Vector{Int}(undef, nf)
    xs   = Vector{Float64}(undef, nf)
    ys   = Vector{Float64}(undef, nf)
    drawn = Vector{Float64}(undef, length(CONDITIONED))

    @inbounds for i in 1:N
        vi = distance_m / (Q(rand(rng)) * 60)

        # A resample whose baseline speeds are all equal identifies no line.
        local xbar, Sxx
        while true
            rand!(rng, idx, 1:nf)
            for j in 1:nf
                xs[j] = vbar[idx[j]]
            end
            xbar = mean(xs)
            Sxx = 0.0
            for j in 1:nf
                d = xs[j] - xbar
                Sxx += d * d
            end
            Sxx > 0 && break
        end

        for k in eachindex(CONDITIONED)
            for j in 1:nf
                ys[j] = params[k, idx[j]]
            end
            ybar = mean(ys)
            Sxy = 0.0
            for j in 1:nf
                Sxy += (xs[j] - xbar) * (ys[j] - ybar)
            end
            slope = Sxy / Sxx
            intercept = ybar - slope * xbar
            rss = 0.0
            for j in 1:nf
                r = ys[j] - (intercept + slope * xs[j])
                rss += r * r
            end
            sd = sqrt(rss / (nf - 2))
            mu = intercept + slope * (clamp_speed ? clamp(vi, vlo, vhi) : vi)
            value = mu + sd * randn(rng)
            # Climbing cannot make a runner faster. All fourteen calibrated
            # runners have α < 0, so a non-negative draw is the residual noise
            # escaping the support rather than a runner the data supports; the
            # draw is truncated rather than clamped, which would pile mass on
            # the boundary. Without this, 0.93 % of a 10⁴ field runs uphill
            # faster than on the flat.
            if (truncate_uphill && k == 1) || (truncate_downhill && k == 2)
                tries = 0
                while value ≥ 0 && tries < 64
                    value = mu + sd * randn(rng)
                    tries += 1
                end
                value ≥ 0 && (value = min(mu, -eps()))
            end
            drawn[k] = value
        end

        v[i]  = vi
        ul[i] = 10 * vi * drawn[1]
        dl[i] = 10 * vi * drawn[2]
    end
    return Population(Int(N), v, ul, dl, zeros(Float64, N))
end

bootstrap_population(fits::Vector{RunnerFit}, N::Integer; kwargs...) =
    bootstrap_population(Random.default_rng(), fits, N; kwargs...)
