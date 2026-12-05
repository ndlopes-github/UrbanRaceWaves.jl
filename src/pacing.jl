# Pacing types: how a runner's pace drifts over the race. The authors' decision
# of 2026-11-02, which replaces the energy budget of the earlier drafts.
#
# Each runner carries a linear profile on the fraction of the race completed,
#
#     π_i(f) = 1 + δ_i (1 − 2f),   f = x/L clamped to [0, 1], L the race distance,
#
# which multiplies the slope-adjusted target speed of the enriched law (see
# `_pace_factor` in src/enriched.jl). A runner starts at v̄_i(1 + δ_i) and finishes
# at v̄_i(1 − δ_i). δ_i > 0 is a decreasing pace (a fast start that fades), δ_i < 0
# an increasing one (a negative split), δ_i = 0 a steady one. |δ_i| ≤ 0.10, so the
# total drift is at most 20 %.
#
# WHAT v̄_i STILL MEANS (proved). The DISTANCE average of π is 1,
# ∫₀¹ (1 + δ(1 − 2f)) df = 1, so v̄_i remains the runner's average pace over the
# distance. The TIME is longer: alone on a flat course, the profile alone gives
# (L/v̄) ∫₀¹ df / (1 + δ(1 − 2f)) = (L/v̄) artanh(δ)/δ, a factor 1 + δ²/3 + O(δ⁴),
# 0.34 % at |δ| = 0.10 and 0.01 % at the median 0.020.
#
# THE TYPES. With z_i the runner's standardised flat speed,
#
#     P(increasing) = p_inc,   P(decreasing | z) = (1 − p_inc) σ(c − κ z),
#     P(steady | z) = 1 − P(increasing) − P(decreasing | z),
#
# σ the logistic function: faster runners are more often steady, slower ones more
# often decreasing. The magnitude |δ_i| of a non-steady runner is folded normal with
# scale σ_δ e^{−κ_δ z}, so slower runners drift more, truncated at the cap by
# redrawing, so the distribution has no atom at the cap.
#
# THE RANDOM NUMBERS. A field draws its runners first and the types after, from the
# same stream, so a paced field has exactly the speeds and slope coefficients of
# the unpaced one, and the seed that draws a field draws its pacing too: the race,
# its density-free reference and every plan scored on that seed share each δ_i.

"""
    PacingSpec(; mean_speed, sd_speed, share_increasing = 0.10, c = -0.27, kappa = 1.0,
               sigma = 0.0275, kappa_delta = 0.3, cap = 0.10)

How a field's runners draw their pacing types (see the notes in `src/pacing.jl`).

- `mean_speed`, `sd_speed`: the moments that standardise a runner's flat speed,
  `z = (v̄ − mean_speed)/sd_speed`. They are the field DISTRIBUTION's, fixed, not a
  sample's: [`speed_moments`](@ref) gives them for a finishing-time histogram, and
  [`published_pacing`](@ref) uses the published one.
- `share_increasing`: `P(increasing)`, the same for every runner.
- `c`, `kappa`: the logistic rule `P(decreasing | z) = (1 − share_increasing) σ(c − κz)`.
  `c = −0.27` gives a decreasing share of 0.40 when `z` is standard normal; on the
  published field, whose speeds are skewed (skewness 0.77), it gives 0.406, with
  `P(decreasing | z) = 0.764, 0.607, 0.390, 0.197, 0.084` at `z = −2, …, 2`. The
  authors fixed `c` rather than solving it per field: the share is meant roughly
  (2026-11-03). `κ = 0` makes the type independent of speed.
- `sigma`, `kappa_delta`: the scale `σ_δ e^{−κ_δ z}` of `|δ|` for a non-steady runner.
- `cap`: the largest `|δ|`; a draw above it is redrawn.

# Note on `sigma`

The paper uses `σ_δ = 0.031`, from its calibration on 33 runners, and passes it
explicitly: [`paper_field`](@ref) does, and so do the fields `paced0.031:…`
of `scripts/paper/populations.jl`. The default of this constructor, 0.0275, is
the value of an earlier calibration, described next; a field built with the
default is therefore not the paper's.

`σ_δ = 0.0275` matches the mixed-effects fit of the split data, the authors'
choice of 2026-11-03 (variant D of that fit: without the one
90 km race). Its thirteen runners' drifts have a median `|δ|` of 0.0202, and on the
published field, with `κ_δ = 0.3`, the cap at 0.10 and `c = −0.27`, this scale gives
the same median over the non-steady runners (0.02751 by
bisection on 10⁶ runners, whose median has a standard error of about 3e-5). Steady
runners are left out of the median, since half the field has `δ = 0`. The mean `|δ|`
is then 0.0247 over the non-steady runners and 0.0125 over the field. The scale stays
below the cap for every published runner (0.050 at `z = −2`), so the truncation
barely acts: 0.04 % of the non-steady runners lie above 0.099. The authors' note
had proposed 0.0665, from 0.039, the median per-runner least-squares drift of all
fourteen runners.
"""
Base.@kwdef struct PacingSpec
    mean_speed::Float64
    sd_speed::Float64
    share_increasing::Float64 = 0.10
    c::Float64                = -0.27
    kappa::Float64            = 1.0
    sigma::Float64            = 0.0275
    kappa_delta::Float64      = 0.3
    cap::Float64              = 0.10

    function PacingSpec(mean_speed, sd_speed, share_increasing, c, kappa, sigma,
                        kappa_delta, cap)
        isfinite(mean_speed) && mean_speed > 0 ||
            throw(ArgumentError("mean_speed must be positive, got $mean_speed"))
        isfinite(sd_speed) && sd_speed > 0 ||
            throw(ArgumentError("sd_speed must be positive, got $sd_speed"))
        0 ≤ share_increasing < 1 ||
            throw(ArgumentError("share_increasing must lie in [0, 1), got $share_increasing"))
        all(isfinite, (c, kappa, kappa_delta)) ||
            throw(ArgumentError("c, kappa and kappa_delta must be finite"))
        isfinite(sigma) && sigma > 0 || throw(ArgumentError("sigma must be positive, got $sigma"))
        0 < cap < 1 || throw(ArgumentError("cap must lie in (0, 1), got $cap"))
        return new(Float64(mean_speed), Float64(sd_speed), Float64(share_increasing),
                   Float64(c), Float64(kappa), Float64(sigma), Float64(kappa_delta),
                   Float64(cap))
    end
end

"""
    published_pacing(; kwargs...) -> PacingSpec

The pacing types of a field drawn from the published finishing-time histogram, the
`eqpop` and calibrated fields of the runs and [`published_field`](@ref): `z`
standardised by the moments of that field, [`speed_moments`](@ref)`()`. Other
keywords are passed to [`PacingSpec`](@ref).
"""
function published_pacing(; kwargs...)
    μ, s = speed_moments()
    return PacingSpec(; mean_speed = μ, sd_speed = s, kwargs...)
end

_logistic(x::Float64) = 1 / (1 + exp(-x))

"""
    pacing_type_probabilities(p::PacingSpec, v̄) -> (decreasing, increasing, steady)

The three type probabilities of a runner of flat speed `v̄`.
"""
function pacing_type_probabilities(p::PacingSpec, v̄::Real)
    z = (v̄ - p.mean_speed) / p.sd_speed
    pdec = (1 - p.share_increasing) * _logistic(p.c - p.kappa * z)
    return (pdec, p.share_increasing, 1 - p.share_increasing - pdec)
end

"""
    draw_pacing!(rng, pop, p::PacingSpec) -> pop

Draw every runner's pacing type and drift into `pop.pacing`, runner by runner: one
uniform for the type, then, for a non-steady runner, normals until one lies within
the cap.

The redraw terminates with probability one, and fast: a draw is kept with
probability `2Φ(cap/scale) − 1`, 0.95 at the slowest published runner
(`z ≈ −2`) under the default scale. A loop that has not ended after 10⁶ draws means a scale far beyond the
cap, which is refused rather than waited on.
"""
function draw_pacing!(rng::AbstractRNG, pop::Population, p::PacingSpec)
    @inbounds for i in 1:pop.N
        v̄ = pop.baseline_speed[i]
        z = (v̄ - p.mean_speed) / p.sd_speed
        pdec = (1 - p.share_increasing) * _logistic(p.c - p.kappa * z)
        u = rand(rng)
        sgn = u < pdec ? 1.0 : u < pdec + p.share_increasing ? -1.0 : 0.0
        if sgn == 0.0
            pop.pacing[i] = 0.0
            continue
        end
        scale = p.sigma * exp(-p.kappa_delta * z)
        a = abs(scale * randn(rng))
        tries = 1
        while a > p.cap
            tries < 1_000_000 ||
                throw(ArgumentError("the drift scale $(scale) at v̄ = $v̄ is so far above " *
                                    "the cap $(p.cap) that no draw falls within it"))
            a = abs(scale * randn(rng))
            tries += 1
        end
        pop.pacing[i] = sgn * a
    end
    return pop
end

"""
    PacedField(field, spec::PacingSpec)

A runner field with pacing types: `field(rng, n)` draws the runners, then
[`draw_pacing!`](@ref) their types from the same stream. Called as `(rng, n)`, the
sampler form `evaluate` and `saa` take. The speeds and slope coefficients are those
`field` alone draws, number for number.

Only the enriched law reads the drift: under `Baseline` a paced field races exactly
as the unpaced one.
"""
struct PacedField{F}
    field::F
    spec::PacingSpec
end

(p::PacedField)(rng::AbstractRNG, n::Integer) = draw_pacing!(rng, p.field(rng, n), p.spec)

Base.show(io::IO, p::PacedField) = print(io, "PacedField(", p.field, ", c = ", p.spec.c,
                                         ", σ_δ = ", p.spec.sigma, ")")
