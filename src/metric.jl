# The quality metric J(θ) of published eq. (8).
#
# Published model: Enguiça & Lopes, J. Math. Ind. 13:8 (2023), §2.7 and eq. (8).
#
#     J = (1/N) [ 0.2·T₀ + 2·T₁ + 1.5·T₂ + 1.25·T₃ + T₄
#                 + Σ_{i=2}^{k} 5(i-1)(#wᵢ) ] · (1 + p/2)
#
# Every reading taken of an ambiguous phrase in §2.7 is marked `READING:` and
# justified in place against the published worked examples and against the
# post-processing that produced Tables 2-9
# (the function `timesvisuals` of `visuals.py` in the first paper's repository,
# whose `simpletex.txt` output is the `tlpr / metric / total time` triple of
# those tables).

# --------------------------------------------------------------------------
# The delay weight (published §2.7, terms T₁…T₄)
# --------------------------------------------------------------------------

# Bracket edges and the weight applied inside each, published §2.7. Only the
# three finite edges are stored: the fourth bracket is the remainder.
const DELAY_EDGES   = (30.0, 60.0, 120.0)
const DELAY_WEIGHTS = (2.0, 1.5, 1.25, 1.0)

"""
    _bracket_split(t) -> (T₁, T₂, T₃, T₄)

Split a single runner's lost time `t` (seconds) into the four bracket
contributions of published §2.7: the portion below 30 s, the portion in
`[30,60)`, in `[60,120)`, and above 120 s. Sums to `t` by construction.

READING: the weights are **marginal**, tax-bracket style — each weight applies
to the portion of the delay falling inside its own bracket — not a single
weight chosen by the bracket the total lands in. §2.7's own worked examples
force this reading: `4 × (30×2 + 30×1.5 + 60×1.25 + 5×1) = 740` for a delay of
125 s is a marginal split and nothing else. The published post-processing
implements exactly this (`visuals.py`, lines 355-367).

Defined for `t < 0` as `T₁ = t`, so that `delay_weight(t) = 2t` there: the
linear extension of the first bracket. This matches the published code's first
branch (`if error <= t1: errorspen = error*w1`), which is applied to the
**signed** difference of official times. Under `Baseline` removing the density
term can only make a runner faster, so the difference is non-negative up to the
round-off of the in-step crossing interpolation; measured on the published
Tables 2-5 configurations at `N = 10⁴`, a handful of runners per race come out
negative by `O(10⁻¹⁰)` s, which the extension handles without special-casing and
which moves the score by less than `10⁻⁸`.
"""
@inline function _bracket_split(t::Float64)
    a = min(t, DELAY_EDGES[1])
    b = min(t, DELAY_EDGES[2])
    c = min(t, DELAY_EDGES[3])
    return (a, b - a, c - b, t - c)
end

"""
    delay_weight(t)

Weighted delay of one runner who lost `t` seconds of official time, published
§2.7: `2` per second for the first 30 s, `1.5` for the next 30, `1.25` for the
next 60, and `1` per second thereafter.

The weights decrease, so `delay_weight` is concave and piecewise linear, and
`delay_weight(t)/t` decreases: the same total delay spread over more runners
scores worse than the same total concentrated in few. That is exactly the
service-quality argument of §2.7 ("the overall impact is not proportional to
the degree of dissatisfaction, taking also into consideration the amount of
complaints").

Continuity at the knots makes the published "`tl < 30`" versus the code's
"`tl ≤ 30`" distinction immaterial: both give `60` at `t = 30`.

# Published worked examples (§2.7)

All three are asserted in `test/metric.jl`; they are the only published numbers
that pin the bracket semantics.

    20 * delay_weight(25.0)  == 1000.0     # 20 runners, 25 s each
     4 * delay_weight(125.0) ==  740.0     #  4 runners, 125 s each
    10 * delay_weight(50.0)  ==  900.0     # 10 runners, 50 s each

The third is printed in §2.7 as "10 runners with 20 s of delayed time", but its
own arithmetic — `10 × (30 × 2 + 20 × 1.5) = 900` — is the calculation for
**50 s**, and 20 s gives 400. The paper's remark that "the total delay in all
three examples is the same" settles it independently: `20×25 = 4×125 = 10×50
= 500` s, whereas `10×20 = 200` s. The printed delay is a typo; the printed
formula and total are correct. Reproduced here at 50 s, and the 400 of the
literal reading is asserted in the tests as well, so neither is lost.
"""
@inline function delay_weight(t::Real)
    T1, T2, T3, T4 = _bracket_split(Float64(t))
    return DELAY_WEIGHTS[1] * T1 + DELAY_WEIGHTS[2] * T2 +
           DELAY_WEIGHTS[3] * T3 + DELAY_WEIGHTS[4] * T4
end

# --------------------------------------------------------------------------
# Wave bookkeeping
# --------------------------------------------------------------------------

"""
    _wave_departures(start, race) -> Vector{Float64}

Official departure time of each wave, in seconds.

Preferred source is the race itself. Under the paper's definition of `g` a
wave departs a fixed time after its predecessor finishes crossing the start
line, so every departure after the first is an OUTPUT of the simulation and
`RaceRun.wave_departure` is where it lives.

The fallback, used when the run carries no departures because its assignment was
already fully scheduled, recovers them from the assignment as the minimum
release time over each wave's members. That is exact for every assignment this
package builds: [`assign_start`](@ref) and [`mixture_start`](@ref) both set
`release_time = wdt[w] + row · reaction_time` with `row ≥ 0` an integer and
`reaction_time ≥ 0`, and both always occupy row 0 of a non-empty wave, so the
minimum is attained there. An empty wave gets `NaN`, which then multiplies a
count of zero in the wave penalty and never reaches the result.
"""
function _wave_departures(start::StartAssignment)
    K = isempty(start.wave) ? 0 : maximum(start.wave)
    wdt = fill(NaN, K)
    @inbounds for i in eachindex(start.wave)
        w = start.wave[i]
        r = start.release_time[i]
        (isnan(wdt[w]) || r < wdt[w]) && (wdt[w] = r)
    end
    return wdt
end

_wave_departures(start::StartAssignment, race::RaceRun) =
    isempty(race.wave_departure) ? _wave_departures(start) : race.wave_departure

# --------------------------------------------------------------------------
# The metric
# --------------------------------------------------------------------------

"""
    MetricTerms

The terms of published eq. (8), kept separately so that a change in the score
can be attributed to a term rather than guessed at.

- `N`              : number of runners
- `nwaves`         : `k`, the number of waves
- `T0`             : `Σᵢ (start_time - wave departure)`, seconds; the time spent
                     between a runner's wave being released and his crossing the
                     start line. Enters with weight `0.2`
- `T1`, `T2`, `T3`, `T4` : the bracket split of the lost official time summed
                     over runners, seconds; weights `2, 1.5, 1.25, 1`
- `wave_penalty`   : `Σ_{i=2}^{k} 5(i-1)(#wᵢ)`, seconds
- `span_time`      : total time of this race, seconds (`total_time(race)`)
- `span_reference` : `T`, the total time of the same field with no gap between
                     waves, seconds
- `p`              : `(span_time - span_reference)/span_reference`
- `value`          : the metric itself

`value == (0.2T0 + 2T1 + 1.5T2 + 1.25T3 + T4 + wave_penalty)/N * (1 + p/2)`.
"""
struct MetricTerms
    N::Int
    nwaves::Int
    T0::Float64
    T1::Float64
    T2::Float64
    T3::Float64
    T4::Float64
    wave_penalty::Float64
    span_time::Float64
    span_reference::Float64
    p::Float64
    value::Float64
end

function Base.show(io::IO, ::MIME"text/plain", t::MetricTerms)
    @printf(io, "MetricTerms: J = %.3f  (N = %d, k = %d)\n", t.value, t.N, t.nwaves)
    @printf(io, "  0.2·T₀       = %12.1f  (%7.3f per runner)\n", 0.2t.T0, 0.2t.T0 / t.N)
    @printf(io, "  2·T₁         = %12.1f  (%7.3f per runner)\n", 2t.T1, 2t.T1 / t.N)
    @printf(io, "  1.5·T₂       = %12.1f  (%7.3f per runner)\n", 1.5t.T2, 1.5t.T2 / t.N)
    @printf(io, "  1.25·T₃      = %12.1f  (%7.3f per runner)\n", 1.25t.T3, 1.25t.T3 / t.N)
    @printf(io, "  T₄           = %12.1f  (%7.3f per runner)\n", t.T4, t.T4 / t.N)
    @printf(io, "  wave penalty = %12.1f  (%7.3f per runner)\n",
            t.wave_penalty, t.wave_penalty / t.N)
    @printf(io, "  span factor  = %12.6f  (T = %.1f s, race = %.1f s, p = %.5f)",
            1 + t.p / 2, t.span_reference, t.span_time, t.p)
    return nothing
end

"""
    metric_breakdown(race, reference, start, span_reference) -> MetricTerms
    metric_breakdown(race, reference, start) -> MetricTerms

Evaluate published eq. (8) term by term for one scored configuration.

- `race`      : the run with the density coupling on
- `reference` : the density-free run of §2.7 ("the same runners in the same
                initial configuration ... without any density delays"), i.e.
                [`reference_run`](@ref) on the same field and start assignment
- `start`     : the start assignment both were run from; supplies the wave of
                each runner and each wave's official departure time
- `span_reference` : `T`, the total time of this field "without time gap
                between waves" (§2.7), in seconds

The three-argument method sets `span_reference = total_time(race)`, hence
`p = 0`. It is admissible **only** when every runner is in wave 1, where the
race *is* its own no-gap reference; it throws otherwise rather than silently
dropping the span factor.

# What each term is, and the reading behind it

`T₀` — READING: the **whole** time from a runner's wave being released to his
crossing the start line, not the part of it caused by density. §2.7's example
is unambiguous: "if a runner takes 60 seconds to cross the starting line, then
only 12 units are added", and `60 × 0.2 = 12`. The published post-processing
does the same, in two steps: `errorspen += starttimes*w0` and then, per wave
`j ≥ 2`, `errorspen[wave j] -= w0*wdt_j` (`visuals.py` lines 374-386) — so what
is weighted is `start_time - wdt`, which is what is computed here. This term is
dominated by the row-release schedule and is largely *insensitive* to density:
measured, `0.2·T₀/N ≈ 29.1` of Table 2 row 1's published score of `154.3`.

The alternative reading — `T₀` as the *extra* crossing time caused by density,
`start_time - start_time_reference` — would remove nearly all of those 29
units, taking the score to about 125 against a published 154. It cannot be
what produced the tables.

`T₁…T₄` — the bracket split of each runner's lost official time,
`net_race - net_reference`, summed over runners. READING: **signed**, as in the
published post-processing, not `|·|` as in [`time_lost_per_runner`](@ref). The
two coincide whenever no runner's official time improves under density, which
is the case for `Baseline` on a course of constant width; the benchmark script
reports the count of exceptions so this is checked rather than assumed.

`wave_penalty` — `5(i-1)` seconds for every runner of wave `i`, §2.7's
"extra delay of 5 s multiplied by the number of waves that start before his
one". Note it is a function of the *assignment* alone: it does not depend on
either run.

`p` — READING: the span reference `T` is the total time of the **same mixture**
run with **gap = 1 s**, which is what §2.7 says ("the total time of the race
without time gap between waves — in this case, we settle a gap of 1 second in
the data provided in the tables ahead"). It is *not* the single-wave race: with
gap 1 the field is still split into waves, and wave `w` still departs only once
wave `w-1` has cleared the line. The published tables carry one such row at the
head of each mixture block, which is what makes the reading checkable, and they
confirm it: in Table 2 the gap-1 and gap-300 rows of the first block have the
same `tlpr` (82.5 s) and metric scores 154.3 and 157.8, a ratio of 1.02268
against the `1 + p/2 = 1.02267` this reading predicts.

That reading has a **cost consequence for the optimiser** worth stating here,
because it is not visible from the formula: scoring one `θ = (K, q, g)` needs
*three* races — the race, its density-free reference, and the gap = 1 race that
supplies `T`. `T` depends on `(K, q)` but not on `g`, so it can be cached
across a line search in the gaps; it cannot be cached across a change of
mixture. A single fixed single-wave reference would make `J` cost two races
instead of three, but it is a different metric and would not reproduce the
published tables.

# Correctness

Provably correct given the readings above: `_bracket_split` sums to `t` for
every finite `t` (telescoping), so no lost time is double-counted or dropped,
and `T₀ ≥ 0` termwise because a runner cannot cross the start line before his
wave is released and his start position is never positive.

Throws rather than returning `NaN` if either run left a runner unfinished: a
`NaN` objective is a silent failure inside an optimiser.
"""
function metric_breakdown(race::RaceRun, reference::RaceRun,
                          start::StartAssignment, span_reference::Real)
    N = length(race.net_time)
    N == length(reference.net_time) ||
        throw(ArgumentError("race and reference have different field sizes " *
                            "($N and $(length(reference.net_time)))"))
    N == length(start) ||
        throw(ArgumentError("start assignment covers $(length(start)) runners, " *
                            "the runs have $N"))
    race.n_unfinished == 0 ||
        throw(ArgumentError("$(race.n_unfinished) runners did not finish the race; " *
                            "the metric is undefined. Raise SimConfig.endtime"))
    reference.n_unfinished == 0 ||
        throw(ArgumentError("$(reference.n_unfinished) runners did not finish the " *
                            "reference run; the metric is undefined. Raise SimConfig.endtime"))
    span_reference > 0 ||
        throw(ArgumentError("span reference must be a positive time, got $span_reference"))

    wdt = _wave_departures(start, race)
    K = length(wdt)

    T0 = 0.0
    T1 = 0.0
    T2 = 0.0
    T3 = 0.0
    T4 = 0.0
    penalty = 0.0
    @inbounds for i in 1:N
        w = start.wave[i]
        T0 += race.start_time[i] - wdt[w]
        penalty += 5.0 * (w - 1)
        b1, b2, b3, b4 = _bracket_split(race.net_time[i] - reference.net_time[i])
        T1 += b1
        T2 += b2
        T3 += b3
        T4 += b4
    end

    span = total_time(race)
    p = (span - span_reference) / span_reference
    base = 0.2 * T0 + 2.0 * T1 + 1.5 * T2 + 1.25 * T3 + T4 + penalty
    value = base / N * (1 + p / 2)
    return MetricTerms(N, K, T0, T1, T2, T3, T4, penalty,
                       span, Float64(span_reference), p, value)
end

function metric_breakdown(race::RaceRun, reference::RaceRun, start::StartAssignment)
    all(isone, start.wave) ||
        throw(ArgumentError("a span reference is required whenever the field is split " *
                            "into waves: pass the total time of the same mixture run " *
                            "with a 1 s gap (published §2.7). The three-argument method " *
                            "assumes p = 0, which holds only for a single-wave race"))
    return metric_breakdown(race, reference, start, total_time(race))
end

"""
    quality_metric(race, reference, start, span_reference) -> Float64
    quality_metric(race, reference, start) -> Float64

The value of published eq. (8) — the `metric` column of Tables 2-9. Smaller is
better. See [`metric_breakdown`](@ref) for the arguments, the term-by-term
decomposition, and the readings taken where §2.7 is ambiguous.
"""
quality_metric(race::RaceRun, reference::RaceRun, start::StartAssignment,
               span_reference::Real) =
    metric_breakdown(race, reference, start, span_reference).value

quality_metric(race::RaceRun, reference::RaceRun, start::StartAssignment) =
    metric_breakdown(race, reference, start).value
