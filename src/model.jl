# Model specification and numerical configuration.
#
# These are deliberately two separate types. In the published model — and in
# the follow-up draft as written — the integrator step δt also serves as the
# runner's reaction time and as the lag in the momentum term, so refining the
# time step changes the model rather than converging to it. Keeping physics in
# `ModelSpec` and discretisation in `SimConfig` makes that coupling impossible
# to reintroduce by accident: no field of `SimConfig` may appear in a speed law.

"""
    ModelKind

Which speed law to integrate. Dispatch on the singleton subtypes [`Baseline`](@ref)
and [`Enriched`](@ref) so the choice is resolved at compile time.
"""
abstract type ModelKind end

"""
    Baseline <: ModelKind

The published model (Enguiça & Lopes 2023): piecewise-constant density weight
`ρ_i`, hard "mean of the 5 slowest in the vital space" delaying speed, linear
symmetric slope response, no fatigue, no momentum.

Retained so that optimizer results can be compared against the published tables
on identical footing. Without it, a change in metric value cannot be attributed
to the optimizer rather than to the model.
"""
struct Baseline <: ModelKind end

"""
    Enriched <: ModelKind

The follow-up model: kernel-smoothed density, soft-minimum delaying speed,
asymmetric slope response, a pacing profile per runner, and speed momentum.
"""
struct Enriched <: ModelKind end

"""
    ModelSpec(kind; kwargs...)

Physical parameters of the speed law. Contains no discretisation parameter.

Density and congestion
- `vital_length`      : `d`, length of the vital space ahead (m)
- `kernel_decay`      : `ℓ`, decay length of `K(z) = exp(-z/ℓ)` (m)
- `kernel_ramp`       : `ε`, width of the two ramps by which `K` falls to zero,
                        behind the runner over `[-ε, 0]` and at the outer edge
                        over `[d-ε, d]` (m); see [`kernel`](@ref)
- `congestion_beta`   : `β` in the smooth congestion multiplier `F(D) = 1/(1+βD)`
- `congestion_cap`    : maximum weight placed on the delaying runners' speed

Baseline-only density thresholds (published eq. 6)
- `rho_lo`, `rho_hi`          : density bounds of the linear ramp
- `weight_lo`, `weight_hi`    : weights at those bounds

Delaying speed
- `speed_selectivity` : `τ_v`, scale of the soft-minimum over neighbour speeds (m/s)
- `delay_fade`        : `W`, the slower runners' weight below which their delay
                        fades out rather than holding at their weighted mean (m/s)
- `n_slowest`         : how many slowest neighbours the *baseline* averages

# Note on `kernel_ramp` and `delay_fade`

Both default to `0`, which is the hard-edged law every run before 2026-10-13 was
made with, bit for bit: `K` jumps at `z = 0` and at `z = d`, and a lone slower
runner sets the delaying speed whatever its weight. At those values neither the
kernel nor the delaying speed is continuous in the positions. `ε > 0` makes `K`
`C¹`, and `W > 0` then makes the delaying speed continuous; the argument is at
`_density_pass!` in `src/enriched.jl`. Both are `Enriched`-only, and a `Baseline`
spec carrying either is refused when a workspace is built.

Momentum
- `memory_length`     : `λ`, decay length of pace-deviation memory (m)
- `pace_from_line`    : where each runner's carried pace `u` starts. When `true`, a
                        runner moves behind the start line at the original's start
                        speed `min(v̄ᵢ, v̄₀ʷ)` (its eq. 3), its `u` is held at that
                        speed, and the momentum law takes over at the line. When
                        `false`, every runner's `u` starts at 0 and relaxes from the
                        gun, `t = 0`, behind the line as well, released or not.

Start
- `wave_start_median` : each wave's maximum start speed `v̄₀ʷ` (published eq. 3). When
                        `true`, it is the median own speed of the runners in the
                        wave, after any mixing. When `false`, it is 2.5 m/s for every
                        wave, as in every run before 2026-10-14. It applies to both
                        laws. It is read where the start is built, by `evaluate` and
                        `objective_reference`; a direct call of `assign_start` passes
                        `start_speed = :median` itself.

# Note on `wave_start_median`

The published paper gave each wave its own start speed, 3.34, 2.92, 2.50 and 2.40 m/s
for waves 1–4 in every table, whatever the shares, and stated no rule for them, so
they cannot be extended to the ten waves a plan may have. A single 2.5 m/s holds every
wave to the pace of the slowest of the published ones. Under the line start
(`pace_from_line`) that pace is what a runner carries onto the course, so the
choice matters there. The median of a wave's own runners gives a faster wave a faster
start for any plan. For three equal waves of the published field it gives 3.51, 2.85
and 2.32 m/s, against the published 3.34, 2.92 and 2.50, and 2.85 m/s for the field
started as one wave. It was chosen on 2026-10-14.

# Note on `pace_from_line`

`false` is the behaviour of every run before 2026-10-14, bit for bit. Under it,
every runner starts from rest and takes the memory length `λ` to reach its pace,
about 280 s of net time on the flat course, and a runner waiting for its wave, or
for its row of the start grid to move, gains pace while standing still. That makes
a gap cost about half its length in span.

`true` is the start the paper states. Behind the line it is the original's: a
released runner moves at `min(v̄ᵢ, v̄₀ʷ)`, `v̄₀ʷ` being its wave's maximum start
speed (`StartAssignment.max_start_speed`), exactly as `Baseline` does. So waiting
changes nothing, and the departure schedule is `Baseline`'s. The runner crosses the
line at that speed, and `u` relaxes from it to the slope-adjusted target over `λ`,
while the density law holds it to the slower runners ahead until its wave spreads.
A runner within its wave's start speed is at its own pace from the line. A faster
one loses `(λ/v̄ᵢ) ln(v̄ᵢ/v̄₀ʷ)` on a flat course: about 60 s at 3 m/s and 115 s at
4 m/s for a start speed of 2.5 m/s. Because `u` relaxes in the density-free
reference run as well, that is part of every runner's free-running time, not of
the time lost. `Enriched`-only: a `Baseline` spec carrying `true` is refused.

# Note on `congestion_cap`

**Default `1.0`, i.e. uncapped, matching the follow-up paper as written:**
`F(D) = 1/(1+βD)`, so `1-F(D) → 1` as `D → ∞`.

The history here is worth recording, because this field briefly made the code
disagree with the paper. Revision 1 of the follow-up capped the smooth weight
at `0.8` to match the published `ρ_i`, and this default was set to `0.8` to
follow it. Revision 2 removed the cap again and stated the consequence
explicitly: at extreme density the enriched model lets a runner be pulled
arbitrarily close to the speed of whoever is delaying them, rather than always
retaining a 20 % floor on their own pace. That is a deliberate modelling
choice, not an oversight, and `β ≈ 2.29 = 1/0.4375` is exactly the value that
makes the uncapped form agree with the published ramp at `D = 0.4375`, where
both give 50 % weight.

Keeping `0.8` here while the paper was uncapped broke that agreement — it gives
`0.4` at `D = 0.4375` against the published `0.5` — and produced a spurious
"β is miscalibrated" finding that was an artefact of this default rather than
anything in the paper.

Pass `congestion_cap = 0.8` to restore the published saturation; note that `β`
must then be refitted to `≈ 3.81` for the two to agree at 50 % weight.

# Note on `memory_length`

Memory is stored as a **distance**, not a time, because that is the scale at
which it was measured: consecutive kilometre splits' pace deviations correlate
at `r = 0.36`, so modelling the decay as `exp(-Δx/λ)` and solving at the
measured lag `Δx = 1000` m gives

    λ = 1000 / ln(1/0.36) ≈ 979 m.

Each runner's memory *time* follows from their own speed, `τ_i = λ/v̄_i`
([`memory_time`](@ref)) — about 326 s at 3 m/s, but shorter for a faster runner,
who covers the same 979 m sooner. A single shared time constant would be wrong
for everyone but the median runner.

Revision 2 of the follow-up paper adopts this form after the first two review
notes: it writes the per-step persistence as `ψ_{δt,i} = exp(-v̄_i δt/λ)`
([`momentum_persistence`](@ref)), computed at run time rather than fitted. The
earlier drafts instead fixed `ψ = 0.36` — the per-*kilometre* correlation —
and applied it per *time step*, which made the modelled memory an artefact of
the integrator (an e-folding scale of 1.17 m against the data's 979 m) and left
the model without a `δt → 0` limit. Storing `λ` removes that failure mode by
construction: `λ` is a physical length and cannot absorb a numerical choice.
"""
Base.@kwdef struct ModelSpec{K<:ModelKind}
    kind::K = Enriched()

    # --- density and congestion -------------------------------------------
    vital_length::Float64     = 4.0
    kernel_decay::Float64     = 1.3
    kernel_ramp::Float64      = 0.0
    # β = 1/0.4375 exactly, not the 2.29 the paper displays: it is a derived
    # value, and the rounding costs the exact agreement it exists to produce
    # (2.3 gives 0.5016 at D = 0.4375 against the published 0.5).
    congestion_beta::Float64  = 1 / 0.4375
    congestion_cap::Float64   = 1.0

    # --- baseline piecewise density weight (published eq. 6) --------------
    rho_lo::Float64           = 0.375
    rho_hi::Float64           = 0.625
    weight_lo::Float64        = 0.4
    weight_hi::Float64        = 0.8

    # --- delaying speed ----------------------------------------------------
    speed_selectivity::Float64 = 0.5
    delay_fade::Float64        = 0.0
    n_slowest::Int             = 5

    # --- momentum ----------------------------------------------------------
    memory_length::Float64     = 979.0
    pace_from_line::Bool       = false

    # --- start ---------------------------------------------------------------
    wave_start_median::Bool    = false

    # --- the plateau kernel of version 11.14 (both 0: the exponential kernel) --
    kernel_reach::Float64      = 0.0
    kernel_taper::Float64      = 0.0
end

ModelSpec(kind::ModelKind; kwargs...) = ModelSpec(; kind = kind, kwargs...)

"""
    SimConfig(; kwargs...)

Purely numerical settings. Changing any of these must not change the modelled
dynamics, only how accurately they are resolved.

- `dt`            : integrator step (s)
- `endtime`       : hard stop for the simulation (s)
- `sample_every`  : interval at which trajectories are recorded (s)
- `finish_margin` : distance past the finish line after which a runner is
                    frozen, so that finishers stop contributing to density (m).
                    Must be at least `ModelSpec.vital_length`, so that a frozen
                    finisher can never sit inside a racing runner's vital space.
- `geometry_resolution` : grid spacing (m) at which the course slope and the
                    vital-space area are tabulated for the hot loop, read back
                    by linear interpolation. Purely an accuracy knob: the error
                    is `O(h²)` and vanishes as `h → 0`, and on a course of
                    constant width and zero slope the tabulation is exact. It
                    exists because a spline evaluation costs ~40 ns and the
                    speed law needs three per runner per stage, which at
                    `N = 10⁴` and 20 200 steps is ~55 s per race on its own.
"""
Base.@kwdef struct SimConfig
    dt::Float64                  = 0.4
    endtime::Float64             = 8080.0
    sample_every::Float64        = 1.0
    finish_margin::Float64       = 10.0
    geometry_resolution::Float64 = 1.0
end

"""
    nsamples(cfg::SimConfig)

Number of recorded time points, including `t = 0`.
"""
nsamples(cfg::SimConfig) = floor(Int, cfg.endtime / cfg.sample_every) + 1

"""
    congestion_weight(m::ModelSpec, D)

Weight placed on the delaying runners' speed at density `D`, i.e. `1 - F(D)`
for the enriched model and `ρ_i(D)` for the baseline.

Both are continuous, non-decreasing, and take values in `[0, congestion_cap]`
(baseline: in `[0, weight_hi]`). The enriched form is additionally `C^∞` and
strictly increasing, which is what buys the Lipschitz right-hand side.
"""
function congestion_weight(m::ModelSpec{Enriched}, D::Real)
    D ≤ 0 && return 0.0
    βD = m.congestion_beta * D
    return m.congestion_cap * βD / (1 + βD)
end

function congestion_weight(m::ModelSpec{Baseline}, D::Real)
    # NOTE the strict `<`. Published eq. (6) applies the ramp on the CLOSED
    # interval [0.375, 0.625], so at D = 0.375 exactly the weight is
    # (0.375-0.125)/0.625 = 0.4, not 0 — the published rule jumps from 0 to 0.4
    # there. That jump is precisely the discontinuity the enriched model exists
    # to remove, so it must be reproduced faithfully here rather than smoothed
    # away by accident.
    #
    # This is not a measure-zero technicality. In the baseline, D is an integer
    # count over the vital-space area (published eq. 7); on the flat 10 m course
    # that area is exactly 40 m², so 15 runners ahead give D = 15/40 = 0.375,
    # which is exactly representable in binary. The boundary is therefore hit
    # constantly, and getting the wrong side of it costs a full 0.4 of weight —
    # the difference between a runner being unaffected and being dragged 40 %
    # toward the speed of whoever is ahead.
    D < m.rho_lo && return 0.0
    D ≥ m.rho_hi && return m.weight_hi
    # linear ramp between (rho_lo, weight_lo) and (rho_hi, weight_hi)
    t = (D - m.rho_lo) / (m.rho_hi - m.rho_lo)
    return m.weight_lo + t * (m.weight_hi - m.weight_lo)
end

"""
    memory_time(m::ModelSpec, v̄)

Relaxation time `τ_i = λ/v̄` of runner `i`'s pace-deviation memory, in seconds.

Derived from the runner's own baseline speed rather than shared, because the
underlying measurement is a decay over *distance*: a faster runner covers `λ`
sooner and so forgets a deviation sooner in wall-clock terms.
"""
function memory_time(m::ModelSpec, v̄::Real)
    v̄ > 0 || throw(ArgumentError("baseline speed must be positive, got $v̄"))
    return m.memory_length / v̄
end

"""
    momentum_persistence(m::ModelSpec, v̄, dt)

Per-step persistence `ψ = exp(-v̄·δt/λ)`: the fraction of a runner's current
pace deviation carried into the next step of size `dt`.

This is the exact exponential-decay discretisation of relaxation with time
constant [`memory_time`](@ref), so the recursion converges to the same
continuous process as `dt → 0` — where `ψ → 1` — regardless of step size. `ψ`
is therefore computed here at run time and never stored or fitted: it is a
function of a physical length and a numerical step, and conflating the two is
exactly the defect that made earlier drafts' memory an artefact of `δt`.
"""
function momentum_persistence(m::ModelSpec, v̄::Real, dt::Real)
    dt ≥ 0 || throw(ArgumentError("time step must be non-negative, got $dt"))
    return exp(-v̄ * dt / m.memory_length)
end

"""
    kernel(m::ModelSpec, z)

Proximity kernel `K(z)` at offset `z = x_j - x_i` (m, positive ahead).

At `kernel_ramp = 0` it is the hard-edged `K(z) = exp(-z/ℓ)` for `0 ≤ z ≤ d` and
zero outside, the law of every run before 2026-10-13. At `ε = kernel_ramp > 0`,

    K_ε(z) = exp(-z/ℓ) · σ(1 + z/ε) · σ((d - z)/ε),

with `σ` the `C¹` smoothstep [`_ramp`](@ref). It equals `exp(-z/ℓ)` exactly on
`[0, d-ε]`, `K_ε(0) = 1` included, and falls to zero over `[-ε, 0]` behind the
runner and over `[d-ε, d]` at the outer edge, so its support is `[-ε, d]`. It is
`C¹` on the whole line, with `|K_ε'| ≤ e^{ε/ℓ}(1/ℓ + 3/(2ε))`, which makes `D_i` a
Lipschitz function of the positions; at `ε = 0.5` the bound is 5.5 m⁻¹ and the
sharp value 3.29 m⁻¹. It is not monotone behind the runner, where `e^{-z/ℓ} > 1`:
at `ε = 0.5` it peaks at 1.0129, 3.4 cm behind. Requires `0 ≤ ε ≤ d`, so that the
two ramps do not overlap; [`SimWorkspace`](@ref) checks it.
"""
function kernel(m::ModelSpec, z::Real)
    d = kernel_reach(m)
    ε = m.kernel_ramp
    if ε > 0
        (z ≤ -ε || z ≥ d) && return 0.0
        return _kernel_ramped(Float64(z), d, _kernel_decay(m), 1 / ε, _kernel_invtaper(m))
    end
    (z < 0 || z > d) && return 0.0
    return exp(-z / m.kernel_decay)
end

"""
    _ramp(t)

The `C¹` smoothstep: `σ(t) = 3t² - 2t³` on `[0, 1]`, `0` below, `1` above. So
`σ(0) = σ'(0) = σ'(1) = 0`, `σ(1) = 1` and `0 ≤ σ' ≤ 3/2`. It returns exactly
`1.0` for `t ≥ 1`, which leaves `K_ε` bit-identical to `exp(-z/ℓ)` where flat.
"""
@inline _ramp(t::Real) = t ≤ 0 ? 0.0 : (t ≥ 1 ? 1.0 : Float64(t * t * (3 - 2t)))

# K_ε(z) for -ε < z < d, the one expression `kernel` and the hot loop of the
# enriched density pass share, so the two cannot disagree in the last bit.
#
# `invf` is the inverse width of the outer ramp: `invε` for the exponential kernel,
# `1/ℓ_f` for the plateau kernel, whose decay length is passed as `Inf`. The factor
# `exp(-z/ℓ)` is then 1 and is not computed: the branch saves an `exp` per pair,
# and for a finite `ℓ` the expression is the one every earlier run evaluated.
@inline _kernel_ramped(z::Float64, d::Float64, ℓ::Float64, invε::Float64, invf::Float64) =
    (isfinite(ℓ) ? exp(-z / ℓ) : 1.0) * _ramp(1.0 + z * invε) * _ramp((d - z) * invf)

"""
    kernel_reach(m::ModelSpec) -> Float64

How far ahead of a runner the kernel reaches (m): `d_K = m.kernel_reach` for the
plateau kernel of version 11.14 (`kernel_taper > 0`), and the vital-space length
`d` otherwise. The density's window, its area `A_i` and its prefactor use it. The
vital-space length keeps its other roles: the published law's count, the spacing
of the crossing candidates and the loop-closure zone.

# The plateau kernel

With `ℓ_f = kernel_taper > 0`, `d_K = kernel_reach` and `ℓ_b = kernel_ramp > 0`,

    K(z) = H(1 + z/ℓ_b) · H((d_K − z)/ℓ_f),

`H` the smoothstep [`_ramp`](@ref): exactly 1 on `[0, d_K − ℓ_f]`, falling to zero
over the last `ℓ_f` of the reach and over `ℓ_b` behind the runner; support
`[−ℓ_b, d_K]`; `C¹`, with `|K'| ≤ 3/(2 min(ℓ_b, ℓ_f))`. `kernel_decay` is not read.
Version 11.14 takes `d_K = 5.5`, `ℓ_f = 2.5`, `ℓ_b = 0.5` m, where `K(4) = 0.648`
and `K(5) = 0.104`, and the mass is 4.5 m. Both fields at 0 give the exponential
kernel of every earlier run, bit for bit.
"""
kernel_reach(m::ModelSpec) = m.kernel_taper > 0 ? m.kernel_reach : m.vital_length

# The decay length and the inverse width of the outer ramp that `_kernel_ramped`
# takes: (Inf, 1/ℓ_f) for the plateau kernel, (ℓ, 1/ε) for the exponential one.
_kernel_decay(m::ModelSpec) = m.kernel_taper > 0 ? Inf : m.kernel_decay
_kernel_invtaper(m::ModelSpec) = m.kernel_taper > 0 ? 1 / m.kernel_taper : 1 / m.kernel_ramp

"""
    kernel_mass(m::ModelSpec)

`Z = ∫ K`, the normaliser that makes a uniform field at `D₀` runners·m⁻² return
`D_i = D₀` on a road of constant width.

At `ε = 0` it is `ℓ(1 - e^{-d/ℓ})`, the expression the hard-edged law always
used. At `ε > 0`, split at the knots `-ε, 0, d-ε, d` and put `a = ε/ℓ`:

    Z_ε = ε ∫₀¹ e^{as}(1 - σ(s)) ds + ℓ(1 - e^{-(d-ε)/ℓ}) + ε e^{-d/ℓ} ∫₀¹ e^{as} σ(s) ds.

The two ramp integrals are power series in `a` with positive terms: the moments
are `∫₀¹ sⁿ σ = (n+6)/((n+3)(n+4))` and `∫₀¹ sⁿ (1-σ) = 6/((n+1)(n+3)(n+4))`. So
there is no cancellation, unlike the closed forms, which carry terms in `1/a⁴`.
"""
function kernel_mass(m::ModelSpec)
    d = m.vital_length
    ℓ = m.kernel_decay
    ε = m.kernel_ramp
    ε > 0 || return ℓ * (1 - exp(-d / ℓ))
    # The plateau kernel: 1 on [0, d_K − ℓ_f], and each smoothstep ramp integrates
    # to half its width, since ∫₀¹ (3t² − 2t³) dt = 1/2.
    m.kernel_taper > 0 &&
        return ε / 2 + (m.kernel_reach - m.kernel_taper) + m.kernel_taper / 2
    a = ε / ℓ
    behind = _expseries(n -> 6 / ((n + 1) * (n + 3) * (n + 4)), a)
    edge   = _expseries(n -> (n + 6) / ((n + 3) * (n + 4)), a)
    return ε * behind + ℓ * (1 - exp(-(d - ε) / ℓ)) + ε * exp(-d / ℓ) * edge
end

# Σ_{n≥0} aⁿ/n! · c(n) for a ≥ 0 and positive, non-increasing c. Once n > 2a the
# terms fall by more than half each, so the tail is below the last term added,
# and stopping when that term is under eps() of the sum leaves the sum within an
# ulp or two of its value.
function _expseries(c, a::Float64)
    a ≥ 0 || throw(ArgumentError("the series is summed for a ≥ 0 only, got $a"))
    s = 0.0
    term = 1.0                                   # aⁿ/n!
    for n in 0:100_000
        δ = term * c(n)
        s += δ
        n > 2a && δ ≤ eps() * s && return s
        term *= a / (n + 1)
    end
    error("exponential series did not converge at a = $a")
end

# Range checks for the two continuity parameters, made when a workspace is
# built: `kernel_ramp` must leave the two ramps disjoint, and neither may be
# set on `Baseline`, which reads neither, so a nonzero value there is a mistake.
# The same holds for `pace_from_line`: `Baseline` carries no pace state.
function _check_continuity(m::ModelSpec{Enriched})
    0 ≤ m.kernel_ramp ≤ m.vital_length ||
        throw(ArgumentError("kernel_ramp must lie in [0, vital_length] = " *
                            "[0, $(m.vital_length)], got $(m.kernel_ramp)"))
    m.delay_fade ≥ 0 ||
        throw(ArgumentError("delay_fade must be non-negative, got $(m.delay_fade)"))
    if m.kernel_taper == 0
        m.kernel_reach == 0 ||
            throw(ArgumentError("kernel_reach is the plateau kernel's and needs kernel_taper > 0"))
    else
        m.kernel_ramp > 0 ||
            throw(ArgumentError("the plateau kernel needs the ramp behind the runner, " *
                                "kernel_ramp > 0"))
        0 < m.kernel_taper ≤ m.kernel_reach ||
            throw(ArgumentError("need 0 < kernel_taper ≤ kernel_reach, got " *
                                "$(m.kernel_taper) and $(m.kernel_reach)"))
    end
    return nothing
end

function _check_continuity(m::ModelSpec{Baseline})
    m.kernel_ramp == 0 && m.delay_fade == 0 ||
        throw(ArgumentError("kernel_ramp and delay_fade belong to the enriched law; " *
                            "Baseline reads neither, so they must stay 0 " *
                            "(got $(m.kernel_ramp), $(m.delay_fade))"))
    m.pace_from_line &&
        throw(ArgumentError("pace_from_line belongs to the enriched law; " *
                            "Baseline carries no pace state, so it must stay false"))
    m.kernel_reach == 0 && m.kernel_taper == 0 ||
        throw(ArgumentError("kernel_reach and kernel_taper belong to the enriched law"))
    return nothing
end

function Base.show(io::IO, m::ModelSpec{K}) where {K}
    print(io, "ModelSpec(", nameof(K), "; d=", m.vital_length,
          ", ℓ=", m.kernel_decay, ", β=", m.congestion_beta,
          ", cap=", m.congestion_cap, ", λ=", m.memory_length)
    m.kernel_ramp == 0 || print(io, ", ε=", m.kernel_ramp)
    m.delay_fade == 0 || print(io, ", W=", m.delay_fade)
    m.kernel_taper == 0 || print(io, ", d_K=", m.kernel_reach, ", ℓ_f=", m.kernel_taper)
    print(io, ")")
end

Base.show(io::IO, c::SimConfig) =
    print(io, "SimConfig(dt=", c.dt, ", endtime=", c.endtime,
          ", sample_every=", c.sample_every, ")")
