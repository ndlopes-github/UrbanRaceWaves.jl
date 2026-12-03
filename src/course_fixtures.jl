# Course fixtures for the three non-flat course designs of the published paper
# (Enguiça & Lopes, J. Math. Ind. 13:8 (2023), §3.2–§3.4).
#
# PROVENANCE — READ BEFORE USING THESE AS A BENCHMARK.
#
# The published paper gives course designs 2, 3 and 4 *only* as plotted curves
# (its Figs. 5, 7 and 8) plus a few sentences of prose. It publishes no table of
# control points and no equations for the profiles. Everything in this file is
# therefore a **reconstruction**, not published data:
#
#   * the curves were digitised from the embedded figure bitmaps of
#     `papers/s13362-023-00136-3-1.pdf` (300 dpi) by locating the plotted
#     polyline colour in each pixel column and calibrating against the detected
#     axis tick marks;
#   * the reading error is ~1 px, i.e. ±0.12 m in elevation and ±19 m in
#     position for Fig. 5, and ±0.25 m in elevation and ±12 m in position for
#     Figs. 7–8;
#   * the result was then reconciled with the prose of §3.2–§3.4, which is the
#     only quantitative statement the authors make about these courses.
#
# Simulation results obtained on these fixtures are therefore *not* directly
# comparable with the paper's Tables 6–9 at the precision of the tabulated
# digits. Only the flat course (`flat_course`, design 1) is fully specified by
# the paper.

# Smootherstep: the unique quintic with S(0)=0, S(1)=1, S'(0)=S'(1)=S''(0)=S''(1)=0.
# Used to round the plateau transitions of the São Silvestre width profile.
# Monotone and bounded in [0,1] on [0,1], so a blend w₁ + (w₂-w₁)·S never leaves
# [min(w₁,w₂), max(w₁,w₂)] — that is what keeps the reconstructed width inside
# its documented range without clamping.
_smootherstep(t::Real) = t ≤ 0 ? 0.0 : (t ≥ 1 ? 1.0 : t^3 * (t * (6t - 15) + 10))

# =========================================================================
# Course design 2 — 10 km with variable width and slope (§3.2, Fig. 5)
# =========================================================================

# Positions of the reconstructed control points, in metres.
const _VARIABLE_X = collect(0.0:100.0:10_000.0)

# Elevation (m) read off the left panel of Fig. 5, one sample per pixel column
# and then box-car averaged over a ±50 m window before being resampled here.
# The averaging suppresses the ±1 px quantisation noise, which on its own would
# inject a spurious ±0.23 % gradient at this 100 m control-point spacing.
const _VARIABLE_ELEV_RAW = [
     0.0250,  0.0708,  0.5312,  1.5790,  3.0640,  4.5378,  6.0116,  7.4736,  8.8130,  9.7416,
    10.0988,  9.8800,  9.2352,  8.0070,  6.5642,  4.9640,  3.3980,  1.7288,  0.1013, -1.2186,
    -2.0362, -2.3588, -1.8522, -1.0344, -0.9347, -1.2300, -3.0838, -6.2040, -9.7040, -13.1003,
   -14.9656, -14.6314, -12.6052, -9.3124, -4.5232,  0.7612,  5.8848, 10.6628, 14.9572, 18.3307,
    20.2072, 20.1958, 18.7794, 16.3962, 13.1034,  9.0528,  4.6646,  0.8766, -2.6118, -5.2482,
    -7.0080, -7.4356, -6.6760, -5.2136, -3.1182, -0.4742,  2.3966,  4.8372,  6.8636,  8.3718,
     9.1088,  8.8132,  7.6234,  5.8502,  3.6858,  1.0956, -1.6830, -4.5344, -6.7914, -8.7024,
   -10.0148, -10.7305, -10.7516, -10.2106, -9.3240, -8.0920, -6.5665, -4.8916, -3.4292, -1.9900,
    -0.8274,  0.1282,  0.8688,  1.3834,  1.6366,  1.7520,  1.7288,  1.6078,  1.4064,  1.2452,
     1.0378,  0.8538,  0.6577,  0.4968,  0.3818,  0.2782,  0.1742,  0.1207,  0.0478,  0.0250,
     0.0250]

# Road width (m) read off the right panel of Fig. 5, same procedure.
const _VARIABLE_WIDTH_RAW = [
    10.0290, 10.0290, 10.0290, 10.0440, 10.0580, 10.0700, 10.0842, 10.0870, 10.0800, 10.0582,
    10.0146,  9.9534,  9.8516,  9.6583,  9.3860,  9.0166,  8.5572,  7.9290,  7.0860,  5.9740,
     4.8276,  3.6492,  3.0560,  2.9572,  3.4690,  6.4628,  8.8916, 10.2472, 10.7416, 10.5357,
     9.8750,  9.0692,  8.1208,  7.1376,  5.9832,  4.8770,  3.9378,  3.1608,  2.5354,  2.1380,
     2.0438,  2.2850,  2.7970,  3.4866,  4.3622,  5.4013,  6.5528,  7.5476,  8.5280,  9.3514,
    10.0970, 10.5934, 10.8724, 10.9978, 11.0036, 10.8968, 10.7246, 10.5264, 10.3492, 10.1802,
    10.0378,  9.9610,  9.9532,  9.9912, 10.0552, 10.1308, 10.1965, 10.2442, 10.2384, 10.1658,
    10.0320,  9.7722,  9.4502,  9.0808,  8.7084,  8.3186,  7.9127,  7.5508,  7.2888,  7.1114,
     7.0414,  7.0852,  7.2632,  7.5360,  7.8620,  8.2222,  8.6066,  9.0278,  9.4358,  9.7586,
    10.0176, 10.2010, 10.3175, 10.3696, 10.3638, 10.3258, 10.2618, 10.1868, 10.1162, 10.0524,
    10.0206]

# Range attained by the *raw* reconstruction — the cubic spline through
# `_VARIABLE_ELEV_RAW` / `_VARIABLE_WIDTH_RAW`, measured on a 0.05 m grid. These
# are measurements of this file's own data, not published quantities; the test
# suite recomputes them and fails if the control points are ever edited without
# updating them.
const _VARIABLE_RAW_MAX_SLOPE  = 0.053093533291315574
const _VARIABLE_RAW_WIDTH_MIN  = 2.035671711915001
const _VARIABLE_RAW_WIDTH_MAX  = 11.015678691744895

"""
    variable_course(name = "variable"; slope_limit = 0.04, nlaps = 1)

The published paper's **course design 2** (§3.2, Fig. 5): a 10 km point-to-point
course with variable width and slope, used there to test the model "under rough
conditions".

!!! warning "Reconstructed geometry, not published data"
    The paper plots this course (Fig. 5) but tabulates nothing. The control
    points here were digitised from that figure at ~1 px resolution (±0.12 m in
    elevation, ±19 m in position) and are an approximation of the published
    design. Do not quote them as the authors' numbers.

What §3.2 states in prose, and how it is honoured here:

| Prose (§3.2) | This fixture |
| --- | --- |
| "slopes taking values from –4 % to 4 %" | slope ∈ [−3.37 %, +4.00 %] |
| "the width varies from 2 to 11 meters" | width ∈ [2.000, 11.000] m exactly |
| "very narrow on a zone of maximum slope (around 4000 m …)" | width minimum 2.000 m at x ≈ 3978 m; the course's steepest gradient, +4.00 % at x ≈ 3458 m, lies on the climb that ends at that pinch |

**The prose and the figure are not mutually consistent, and the prose wins by
default.** The raw digitisation of Fig. 5 reaches a gradient of +5.31 % (on the
climb from the trough at x ≈ 3040 m to the crest at x ≈ 4050 m, a rise of 35.6 m
in 1.0 km — no smooth curve with zero gradient at both ends can connect those
with a peak gradient of only 4 %). The stated ±4 % therefore cannot describe
Fig. 5 as drawn. With the default `slope_limit = 0.04` the reconstructed
elevation is multiplied by the single factor
`slope_limit / _VARIABLE_RAW_MAX_SLOPE ≈ 0.7534`, which makes the maximum
gradient exactly 4 %; pass `slope_limit = nothing` to keep the digitised
amplitudes instead and accept a +5.31 % / −4.48 % gradient range. Scaling is
exact for this purpose because natural cubic spline interpolation is a linear
operator that reproduces affine functions, so the spline through `λ·e` is `λ`
times the spline through `e` and every gradient scales by exactly `λ`.

Note what the prose does *not* say: the pinch point is **not** the point of
maximum gradient. In Fig. 5 the width minimum at x ≈ 3978 m sits within 70 m of
the elevation **crest**, where the gradient is +1.0 %. The steepest 1 km of the
course is the climb immediately preceding it, x ∈ [3000, 4100] m, whose maximum
gradient is the course maximum. "A zone of maximum slope (around 4000 m)" is
read here as naming that climb, not the single point x = 4000 m.

The width is mapped affinely onto exactly [2, 11] m (a 0.2 % correction to the
digitised values, whose own range is [2.036, 11.016] m), so that the documented
range holds by construction rather than to within reading error.

Elevation is shifted so that `elevation(c, 0) == 0`; with the default scaling the
profile then spans [−11.39, +15.37] m and returns to +0.02 m at the finish.

Keyword `slope_limit` must be positive or `nothing`; `nlaps` is accepted for
interface symmetry with [`flat_course`](@ref) but the published design is
point-to-point (`nlaps = 1`).
"""
function variable_course(name::AbstractString = "variable";
                         slope_limit::Union{Nothing,Real} = 0.04,
                         nlaps::Integer = 1)
    slope_limit === nothing || slope_limit > 0 ||
        throw(ArgumentError("slope_limit must be positive or `nothing`, got $slope_limit"))

    λ = slope_limit === nothing ? 1.0 : Float64(slope_limit) / _VARIABLE_RAW_MAX_SLOPE
    elev = λ .* (_VARIABLE_ELEV_RAW .- _VARIABLE_ELEV_RAW[1])

    # Affine map taking the raw spline's [min, max] onto exactly [2, 11].
    b = 9.0 / (_VARIABLE_RAW_WIDTH_MAX - _VARIABLE_RAW_WIDTH_MIN)
    a = 2.0 - b * _VARIABLE_RAW_WIDTH_MIN
    w = a .+ b .* _VARIABLE_WIDTH_RAW

    return Course(name, _VARIABLE_X, elev, w; nlaps = nlaps)
end

# =========================================================================
# Course design 3 — São Silvestre of Lisbon (§3.3, Fig. 7)
# =========================================================================

# Elevation breakpoints (m, m) of the reconstructed profile. Digitising the blue
# (lower) road edge of Fig. 7 gives four straight segments whose measured
# gradients are −2.010 %, 0 %, +3.470 % and −3.327 %; the round values below
# reproduce them to within the ±0.25 m / ±12 m reading error and put the start
# of the closing climb at exactly 6500 m, which is what §3.3's "on the final
# 3500 m" requires.
const _SILVESTRE_BREAK_X    = [0.0, 1000.0, 6500.0, 8500.0, 10_000.0]
const _SILVESTRE_BREAK_ELEV = [0.0,  -20.0,  -20.0,    50.0,      0.0]

# Half-width of the smooth rounding applied at each interior elevation
# breakpoint. NOT determinable from Fig. 7: the corner radius there is itself an
# artefact of whatever interpolant the authors plotted with. It is set here so
# that the gradient is continuous, because the speed law reads s(x) pointwise and
# a jump in s makes the ODE right-hand side discontinuous. It is also what keeps
# the cubic spline honest — interpolating a true corner makes the spline's
# derivative overshoot the design gradient by ~36 % (measured: 4.75 % instead of
# 3.5 %), which would be a pure interpolation artefact reported as a hill.
const _SILVESTRE_CORNER_R = 100.0

# Control-point spacing. At 10 m the spline reproduces the design profile to
# within 2 mm in width and 5e-7 in gradient (measured on a 0.1 m grid).
const _SILVESTRE_H = 10.0

# Width plateaus and the transitions between them, (x_from, x_to, w_from, w_to),
# in metres. Read from the vertical gap between the two road edges of Fig. 7 by
# centre-of-mass of each plotted line: 16.05, 11.03, 6.02, 8.03 and 16.05 m on
# the successive plateaus — i.e. 16, 11, 6, 8, 16 to within the reading error.
# Transition locations are good to about ±25 m.
const _SILVESTRE_WIDTH_SEGMENTS = [
    ( 200.0,  300.0, 16.0, 11.0),
    ( 450.0,  550.0, 11.0,  6.0),
    (1000.0, 1100.0,  6.0,  8.0),
    (7425.0, 7500.0,  8.0, 16.0)]

const _SILVESTRE_W0 = 16.0

# Gradient of each straight segment of the idealised (unrounded) profile.
_silvestre_segment_slopes() =
    [(_SILVESTRE_BREAK_ELEV[i+1] - _SILVESTRE_BREAK_ELEV[i]) /
     (_SILVESTRE_BREAK_X[i+1] - _SILVESTRE_BREAK_X[i]) for i in 1:length(_SILVESTRE_BREAK_X)-1]

"""
    _silvestre_elevation(x, m, r)

Elevation (m) at position `x` of the reconstructed São Silvestre profile:
piecewise linear through `_SILVESTRE_BREAK_*` with segment gradients `m`, each
interior corner replaced by a smooth join of half-width `r`.

The join ramps the gradient from `m[j-1]` to `m[j]` across `[b-r, b+r]` with a
smootherstep, so the profile is C² and its gradient never leaves the interval
spanned by the two segment gradients. Writing `Δ = m[j] - m[j-1]`,
`t = (x - b + r)/(2r)` and `F(t) = ∫₀ᵗ (3u² - 2u³) du = t³ - t⁴/2`, the
correction to the piecewise-linear profile is

    c(x) = Δ·2r·F(t) - Δ·max(0, x - b)

which is the integral of (rounded gradient − piecewise-constant gradient). Two
consequences are used elsewhere and are exact, not approximate:

* `c(b-r) = c(b+r) = 0`, since `F(0) = 0` and `F(1) = 1/2`. The rounding is
  strictly local, so elevations outside the corner intervals — in particular
  `0` at the start, `-20` on the flat and `0` at the finish — are untouched.
* `c(b) = Δ·2r·F(1/2) = 0.1875·Δ·r`, so the summit at x = 8500 m is lowered by
  1.28 m to 48.72 m. That is the only documented feature the rounding perturbs.

Requires the corner intervals to be disjoint and interior, i.e.
`r ≤ min(diff(breaks))/2`.
"""
function _silvestre_elevation(x::Real, m::AbstractVector{Float64}, r::Float64)
    bx, by = _SILVESTRE_BREAK_X, _SILVESTRE_BREAK_ELEV
    i = clamp(searchsortedlast(bx, x), 1, length(m))
    e = by[i] + m[i] * (x - bx[i])
    for j in 2:length(bx)-1
        b = bx[j]
        (b - r ≤ x ≤ b + r) || continue
        Δ = m[j] - m[j-1]
        t = (x - b + r) / (2r)
        e += Δ * 2r * (t^3 - t^4 / 2) - Δ * max(0.0, x - b)
    end
    return e
end

"""
    _silvestre_width(x)

Road width (m) at position `x` of the reconstructed São Silvestre profile: the
plateaus of `_SILVESTRE_WIDTH_SEGMENTS` joined by smootherstep ramps. Because
each ramp is monotone from 0 to 1 and the ramps are disjoint, the result lies in
[6, 16] for every `x`.
"""
function _silvestre_width(x::Real)
    w = _SILVESTRE_W0
    for (a, c, wf, wt) in _SILVESTRE_WIDTH_SEGMENTS
        w += (wt - wf) * _smootherstep((x - a) / (c - a))
    end
    return w
end

"""
    _silvestre_controls()

The single table of control points `(x, elev, w)` from which **both**
[`silvestre_course`](@ref) and [`inverted_silvestre_course`](@ref) are built, so
that the two cannot drift apart.
"""
function _silvestre_controls()
    m = _silvestre_segment_slopes()
    x = collect(0.0:_SILVESTRE_H:_SILVESTRE_BREAK_X[end])
    elev = [_silvestre_elevation(xi, m, _SILVESTRE_CORNER_R) for xi in x]
    w = [_silvestre_width(xi) for xi in x]
    return x, elev, w
end

"""
    silvestre_course(name = "silvestre"; nlaps = 1)

The published paper's **course design 3** (§3.3, Fig. 7): an approximation of the
*São Silvestre of Lisbon* 10 km road race, which is the race the model was built
around.

!!! warning "Reconstructed geometry, not published data"
    The paper shows this course only inside a simulation snapshot (Fig. 7, where
    the road is drawn as the band between a lower and an upper edge) and
    describes it in four sentences. The profile here was digitised from that
    figure — ±0.25 m in elevation, ±12 m in position — and idealised to straight
    segments and width plateaus. It is an approximation of the published design,
    not the authors' data, and not survey data for the real race either (the
    authors call their own version "an approximate course").

What §3.3 states in prose, and how it is honoured here:

| Prose (§3.3) | This fixture |
| --- | --- |
| "starts with a 16 meter wide course" | `width(c, 0) == 16.0` exactly |
| "with a steep descent" | −1.9625 % mean over the first km, from 0 m down to −20 m |
| "after 1000 m this width already decreased to 6 m" | `width(c, 1000) == 6.0` exactly (the 6 m plateau runs from 550 m to 1000 m) |
| "a long part of the course with zero slope" | \\|slope\\| ≤ 1.3e-12 on [1200, 6300] m, a 5.1 km stretch at elevation −20 m |
| "on the final 3500 m … a first part with a steep ascent and a final part with a steep descent until the finish line" | climb from x = 6500 m (= 10000 − 3500) at +3.5 % to a summit of 48.72 m at x ≈ 8502 m, then −3.33 % to elevation 0 at the finish |

Measured on the built course: gradient ∈ [−3.3334 %, +3.5005 %], width ∈
[5.9996, 16.0017] m, elevation ∈ [−20.000, +48.719] m. The few-mm and few-ppm
excursions past the design values 6, 16 and ±3.5 % are cubic-spline overshoot at
the ends of the transition ramps, not geometry.

Two quantities the figure fixes but the prose never mentions, recorded here so
they are not mistaken for published statements: the width of the long flat
section is **8 m** (measured 8.03 m), and the course **widens back to 16 m at
x ≈ 7460 m**, before the closing climb. A third, the 11 m plateau between 300 m
and 450 m, is likewise figure-only.

Not determinable from the sources, and chosen: the corner rounding half-width
(see `_SILVESTRE_CORNER_R`) and the ±25 m placement of the width transitions.
"""
function silvestre_course(name::AbstractString = "silvestre"; nlaps::Integer = 1)
    x, elev, w = _silvestre_controls()
    return Course(name, x, elev, w; nlaps = nlaps)
end

"""
    inverted_silvestre_course(name = "silvestre-inverted"; nlaps = 1)

The published paper's **course design 4** (§3.4, Fig. 8): the São Silvestre
course of [`silvestre_course`](@ref) run in the opposite direction, so that the
race starts and ends ascending instead of descending.

Built by reversing the *same* control-point table `_silvestre_controls()` that
[`silvestre_course`](@ref) uses — no coordinate is re-entered by hand, so the two
courses cannot drift apart. The reversal maps knots `xᵢ ↦ L - x_{n+1-i}` and
values `yᵢ ↦ y_{n+1-i}`.

The mirror identity `elevation(inv, x) == elevation(orig, L - x)` holds
**exactly** (to round-off; measured 3.6e-14 m), not merely to interpolation
accuracy. Proof: `S(L - x)` is cubic on each reflected knot interval, is C²,
interpolates the reflected data, and has zero second derivative at both ends;
the natural cubic spline interpolant with those properties is unique, so it
*is* the spline through the reflected data. The same argument gives
`width(inv, x) == width(orig, L - x)` and
`slope(inv, x) == -slope(orig, L - x)`. Because the knots are the uniform grid
`0:10:10000`, `L .- reverse(x)` is exact in `Float64` and the reflected knots
coincide with the original ones.

!!! warning "Reconstructed geometry, not published data"
    Inherited wholesale from [`silvestre_course`](@ref) — see its warning. As a
    check (not as a source), Fig. 8 was digitised independently and agrees: it
    shows a +3.34 % opening climb to a summit near x = 1500 m, −3.5 % down to
    −20 m at x ≈ 3500 m, a flat section to x ≈ 9000 m, then +2.00 % to the
    finish, with width plateaus 16, 8, 6, 11, 16 m in that order. Those are the
    reverse of the design-3 numbers to within the reading error, which is why
    deriving this course by reversal is justified rather than merely convenient.
"""
function inverted_silvestre_course(name::AbstractString = "silvestre-inverted";
                                   nlaps::Integer = 1)
    x, elev, w = _silvestre_controls()
    L = x[end]
    return Course(name, L .- reverse(x), reverse(elev), reverse(w); nlaps = nlaps)
end

# =========================================================================
# The two-lap course of §9 — a 5 km loop with design 3's road widths
# =========================================================================

# The width plateaus of the loop, as `_SILVESTRE_WIDTH_SEGMENTS`: design 3's first
# three transitions, unchanged, and a closing ramp from its 8 m plateau back to the
# 16 m of the start area over the loop's last 40 m, so that the road is continuous
# where the lap closes (the authors' choice of 2026-11-12: "Design-3 widths,
# flat").
const _LOOP_LENGTH = 5_000.0
const _LOOP_WIDTH_SEGMENTS = [
    ( 200.0,  300.0, 16.0, 11.0),
    ( 450.0,  550.0, 11.0,  6.0),
    (1000.0, 1100.0,  6.0,  8.0),
    (4960.0, 5000.0,  8.0, 16.0)]

function _loop_width(x::Real)
    w = _SILVESTRE_W0
    for (a, c, wf, wt) in _LOOP_WIDTH_SEGMENTS
        w += (wt - wf) * _smootherstep((x - a) / (c - a))
    end
    return w
end

"""
    silvestre_loop_course(name = "silvestre-loop"; nlaps = 2)

The two-lap course of §9 of the follow-up paper: a 5 km loop run twice, so 10 km in
all, the distance of every other course of the paper.

The loop is design 3's road ([`silvestre_course`](@ref)) over its first 5 km, made
flat: the 16 m start area, the narrowings to 11 m over 200–300 m and to 6 m over
450–550 m, the 6 m pinch to 1000 m, widening to 8 m by 1100 m, and 8 m on to the
end of the lap, where it widens back to 16 m over the last 40 m (4960–5000 m) so
that the road closes on itself: `width(c, 0) == width(c, 5000) == 16`. The pinch
the paper uses throughout is kept, and the slope response is left out, so that what
the two laps add is not confounded with a hill. The elevation is 0 everywhere, which
also closes the loop in elevation. Chosen by the authors on 2026-11-12, from the
options of a flat loop at constant 8 m and of design 3's widths with a closed hill.

Built on the 10 m control grid of design 3 and the same smootherstep ramps, so the
widths agree with design 3's on [0, 4960] m to the spline's few-millimetre overshoot.
"""
function silvestre_loop_course(name::AbstractString = "silvestre-loop"; nlaps::Integer = 2)
    x = collect(0.0:_SILVESTRE_H:_LOOP_LENGTH)
    elev = zeros(Float64, length(x))
    w = [_loop_width(xi) for xi in x]
    return Course(name, x, elev, w; nlaps = nlaps)
end
