# Course geometry: elevation and width as functions of position along the course.
#
# Loop courses (draft §7) are supported from the outset: a course is one lap of
# length `lap_length` run `nlaps` times. Total distance run is `lap_length *
# nlaps`, while every geometric lookup uses the *wrapped* physical position.
# For a point-to-point course, `nlaps == 1` and wrapping is the identity on
# [0, lap_length].

"""
    Course

Geometry of a race course. Elevation and width are stored as cubic-spline
interpolants of position along one lap.

Fields
- `name`         : identifier, used in filenames and figure titles
- `lap_length`   : length `L` of one lap, in metres
- `nlaps`        : number of laps (1 for a point-to-point course)
- `elev_itp`     : interpolant giving elevation (m) at a wrapped position (m)
- `width_itp`    : interpolant giving road width (m) at a wrapped position (m)

Use [`elevation`](@ref), [`slope`](@ref) and [`width`](@ref) rather than
touching the interpolants directly; those accessors apply lap wrapping.
"""
struct Course{IE,IW}
    name::String
    lap_length::Float64
    nlaps::Int
    elev_itp::IE
    width_itp::IW
end

"""
    Course(name, x, elev, w; nlaps = 1)

Build a `Course` from sampled geometry: `x` are positions along one lap (m,
strictly increasing, starting at 0), `elev` the elevation there (m) and `w` the
road width there (m).

Both profiles are interpolated with natural cubic splines and extrapolated as
constants outside `[x[1], x[end]]`, so that lookups slightly past the finish
line — which the integrator does produce — stay finite and physically sensible
rather than diverging cubically.

Widths must be strictly positive: width appears in a denominator in the density.
"""
function Course(name::AbstractString,
                x::AbstractVector{<:Real},
                elev::AbstractVector{<:Real},
                w::AbstractVector{<:Real};
                nlaps::Integer = 1)
    length(x) == length(elev) == length(w) ||
        throw(ArgumentError("x, elev and w must have equal length; got " *
                            "$(length(x)), $(length(elev)), $(length(w))"))
    length(x) ≥ 4 ||
        throw(ArgumentError("a cubic spline needs at least 4 samples, got $(length(x))"))
    issorted(x, lt = <=) ||
        throw(ArgumentError("x must be strictly increasing"))
    all(>(0), w) ||
        throw(ArgumentError("all widths must be strictly positive (width divides the density)"))
    nlaps ≥ 1 || throw(ArgumentError("nlaps must be ≥ 1, got $nlaps"))

    xf = collect(Float64, x)
    # NOTE: DataInterpolations takes (values, positions) — the reverse of the
    # CubicSplines.jl argument order used by the superseded implementation.
    elev_itp = CubicSpline(collect(Float64, elev), xf;
                           extrapolation = ExtrapolationType.Constant)
    width_itp = CubicSpline(collect(Float64, w), xf;
                            extrapolation = ExtrapolationType.Constant)
    return Course(String(name), Float64(xf[end] - xf[1]), Int(nlaps), elev_itp, width_itp)
end

"""
    racedistance(c::Course)

Total distance run, `lap_length * nlaps`, in metres.
"""
racedistance(c::Course) = c.lap_length * c.nlaps

"""
    wrap(c::Course, x̃)

Map a total distance run `x̃` to its physical position on the lap, `x̃ mod L`.

Three regimes, and the last two matter for correctness rather than taste:

- `x̃ < 0` — runners waiting behind the start line are returned unchanged rather
  than wrapped to the end of the lap, since they are not yet on the course.
- `0 ≤ x̃ < racedistance(c)` — the plain `x̃ mod L`, so a loop runner passing the
  start/finish zone correctly re-reads the start of the lap.
- `x̃ ≥ racedistance(c)` — **no wrapping**. The runner is on their final lap and
  has reached or passed the finish, so the position stays on that lap,
  `x̃ - (nlaps-1)·L`, and the interpolants' constant extrapolation handles any
  overshoot.

That last case is not a nicety. `mod(L, L) == 0`, so a naive wrap sends a runner
standing exactly on the finish line of a point-to-point course back to the
*start* line and reads the geometry there — typically the widest part of the
course, and on a narrow finish the error is large. The integrator steps onto and
past `racedistance` by construction (it runs until `finish_margin` beyond it),
and it does so precisely where finishers are densest, so this fed wrong widths
into the density exactly where density matters most.
"""
function wrap(c::Course, x̃::Real)
    x = Float64(x̃)
    x < 0 && return x
    x ≥ racedistance(c) && return x - (c.nlaps - 1) * c.lap_length
    return mod(x, c.lap_length)
end

"""
    laps(c::Course, x̃)

Zero-based lap index of a runner who has covered total distance `x̃`, in
`0:(nlaps-1)`.

Capped at the final lap for the same reason [`wrap`](@ref) stops wrapping there:
a runner on the finish line has completed the course, not started an extra lap.
"""
function laps(c::Course, x̃::Real)
    x̃ < 0 && return 0
    return min(floor(Int, x̃ / c.lap_length), c.nlaps - 1)
end

"""
    elevation(c::Course, x̃)

Elevation (m) at total distance `x̃`, via the wrapped physical position.
"""
elevation(c::Course, x̃::Real) = c.elev_itp(wrap(c, x̃))

"""
    slope(c::Course, x̃)

Course slope `s(x)` at total distance `x̃`: the derivative of elevation with
respect to position, hence dimensionless (m rise per m run). Multiply by 1000
for the "metres of elevation per km" used in the calibration data.
"""
slope(c::Course, x̃::Real) = DataInterpolations.derivative(c.elev_itp, wrap(c, x̃))

"""
    width(c::Course, x̃)

Road width `w(x)` in metres at total distance `x̃`.
"""
width(c::Course, x̃::Real) = c.width_itp(wrap(c, x̃))

"""
    vital_area(c::Course, x̃, d)

Area of the vital space ahead of a runner at `x̃`: `∫ w(x) dx` over the `d`
metres in front, approximated by the trapezoid rule on the two endpoints.

This is the denominator of the original discrete density `D_i` (eq. 7 of the
published paper) and the local normalisation of the kernel density.
"""
function vital_area(c::Course, x̃::Real, d::Real)
    d > 0 || throw(ArgumentError("vital-space length d must be positive, got $d"))
    return (width(c, x̃) + width(c, x̃ + d)) * d / 2
end

"""
    flat_course(name = "flat"; length_m = 10_000.0, w = 10.0, nlaps = 1)

A constant-width course with no elevation change — the published paper's
"course design 1", used as the reference geometry for benchmarking.
"""
function flat_course(name::AbstractString = "flat";
                     length_m::Real = 10_000.0, w::Real = 10.0, nlaps::Integer = 1)
    x = collect(range(0.0, Float64(length_m); length = 11))
    return Course(name, x, zeros(length(x)), fill(Float64(w), length(x)); nlaps = nlaps)
end

Base.show(io::IO, c::Course) = print(io, "Course(", repr(c.name), ", ",
    round(racedistance(c) / 1000; digits = 2), " km",
    c.nlaps > 1 ? ", $(c.nlaps) laps" : "", ")")
