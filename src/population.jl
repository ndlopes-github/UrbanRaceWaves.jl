# The field of runners.
#
# Deliberately split in two. `Population` holds intrinsic runner parameters and
# depends only on the random seed; `StartAssignment` holds everything that
# depends on the wave configuration θ. The optimizer varies θ thousands of times
# against a fixed set of seeds (common random numbers, draft §6), so the
# expensive, seed-dependent half is built once and reused.
#
# Layout is struct-of-arrays: the integrator sweeps one parameter across all
# runners at a time, so contiguous per-parameter storage is what the hot loop
# wants.

"""
Finishing-time histogram of the 10 000 runners in the 2015 São Silvestre de
Lisboa 10 km race, one bin per minute from 30 to 100 minutes (Fig. 2 of
Enguiça & Lopes 2023). `FINISH_TIME_COUNTS[k]` is the number of runners
finishing in `[29 + k, 30 + k)` minutes.
"""
const FINISH_TIME_COUNTS = [
     15,  18,  20,  17,  18,  18,  31,  40,  45,  72,  96,  88, 109, 131, 155, 192,
    207, 270, 281, 263, 326, 298, 268, 240, 309, 296, 346, 313, 323, 347,
    286, 325, 281, 274, 291, 252, 285, 220, 220, 207, 213, 180, 172, 145, 140,
    151, 112, 145,  96,  85,  85,  87,  85,  73,  42,  47,  27,  39,  45,  31,
     28,  29,  24,  21,  15,  21,  14,  17,  14,  12,  12,
]

"Lower edge of the first finishing-time bin, in minutes."
const FINISH_TIME_FIRST_BIN = 30.0

"""
    finish_time_quantile(; bin_edge = :left)

Return an interpolant mapping a probability `u ∈ [0,1]` to a finishing time in
minutes: the inverse of the empirical CDF of [`FINISH_TIME_COUNTS`](@ref).

Uses **linear** interpolation between the CDF knots. The superseded
implementation fitted a cubic spline through the CDF, which is not guaranteed
monotone and can therefore invert to a non-monotone quantile function; linear
interpolation of a strictly increasing dataset is monotone by construction.

# The `bin_edge` convention matters

Bin `k` counts runners finishing in `[t_k, t_k + 1)` minutes, so the *correct*
statement about the CDF is `F(t_k + 1) = cumsum_k / total` — the bin's right
edge. The published implementation instead placed the cumulative frequency at
the bin's left edge, which shifts every finishing time one minute earlier and
every speed up by roughly 1.8 %.

That choice is visible in the published paper itself: it reports `q = 0.4` as
"about 55 minutes", which this data reproduces only under the left-edge
convention (`:left` gives 55.5, `:mid` 56.0, `:right` 56.5).

The default is therefore `:left`, so that [`Baseline`](@ref) runs reproduce the
published tables. `:mid` is the better estimator of the underlying continuous
distribution and is the right choice for new results that are not being
compared against the published numbers.

# Another field's histogram

`counts` and `first_bin` take any histogram in the same format: `counts[k]`
runners finishing in `[first_bin + k - 1, first_bin + k)` minutes. The defaults
are the published histogram, and with them the interpolant is the one this
function has always returned, operation for operation.

Empty bins are allowed. The CDF is flat across an empty bin, so its inverse must
jump over it, and it does: an empty bin puts two knots at one probability, and
the interpolant takes the segment above or below that probability, never the
zero-width one between the two knots. At that probability itself it returns the
upper knot, where the infimum `inf{t : F(t) ≥ u}` would give the lower one.
That single probability is drawn with probability zero, so the sampled
distribution is unchanged.
"""
function finish_time_quantile(; bin_edge::Symbol = :left,
                              counts::AbstractVector{<:Integer} = FINISH_TIME_COUNTS,
                              first_bin::Real = FINISH_TIME_FIRST_BIN)
    data_t, data_F = _finish_time_knots(; bin_edge, counts, first_bin)
    # (values, positions) — a function of probability returning minutes.
    return LinearInterpolation(data_t, data_F; extrapolation = ExtrapolationType.Constant)
end

# The knots of the quantile function: finishing times `data_t` (minutes) at the
# cumulative frequencies `data_F`, strictly increasing in `data_t` and
# non-decreasing in `data_F`, with `data_F[end] == 1`. Between knots the quantile
# is linear, and below the first knot constant at `data_t[1]`.
function _finish_time_knots(; bin_edge::Symbol, counts::AbstractVector{<:Integer},
                            first_bin::Real)
    offset = bin_edge === :left  ? 0.0 :
             bin_edge === :mid   ? 0.5 :
             bin_edge === :right ? 1.0 :
             throw(ArgumentError("bin_edge must be :left, :mid or :right, got $(repr(bin_edge))"))
    isempty(counts) && throw(ArgumentError("the finishing-time histogram has no bins"))
    all(≥(0), counts) ||
        throw(ArgumentError("finishing-time counts must be non-negative, got a negative bin"))
    # A bin starting at minute 0 would let a runner finish in no time at all, at
    # infinite speed, so the histogram must start strictly after the gun.
    isfinite(first_bin) && first_bin > 0 ||
        throw(ArgumentError("the first bin must start at a finite, positive minute, got $first_bin"))

    total = sum(counts)
    total > 0 || throw(ArgumentError("the finishing-time histogram is empty: every bin is zero"))
    t0 = Float64(first_bin)
    n = length(counts)

    # Knot k carries the cumulative frequency through bin k, placed at the
    # requested edge of that bin.
    data_t = [t0 + (k - 1) + offset for k in 1:n]
    data_F = Vector{Float64}(undef, n)
    acc = 0
    @inbounds for k in 1:n
        acc += counts[k]
        data_F[k] = acc / total
    end

    # Anchor F = 0 at the lower edge of the first bin, but only when that leaves
    # the knot sequence strictly increasing. Under `:left` the first cumulative
    # already sits at the lower edge, so there is no room for an anchor; constant
    # extrapolation then floors the quantile function at the first bin's lower
    # edge (30 minutes in the published data), which is correct — nothing in the
    # data finishes faster.
    if offset > 0
        pushfirst!(data_t, t0)
        pushfirst!(data_F, 0.0)
    end
    return data_t, data_F
end

"""
    speed_moments(; distance_m = 10_000.0, bin_edge = :left, counts = FINISH_TIME_COUNTS,
                  first_bin = 30.0) -> (mean, sd)

The mean and standard deviation of the flat speed `v̄ = distance_m / (60 Q(U))` that
[`sample_population`](@ref) draws, `U` uniform on `[0, 1]` and `Q` the quantile
function of [`finish_time_quantile`](@ref) with the same arguments: the moments of
the field's distribution, not of a sample.

They are exact, up to rounding. `Q` is linear between its knots `(F_k, t_k)` and
constant at `t_1` below the first, so with `ΔF = F_{k+1} − F_k` and
`Δt = t_{k+1} − t_k > 0`,

    ∫ du / Q(u)  = F_1/t_1   + Σ_k (ΔF/Δt) ln(t_{k+1}/t_k),
    ∫ du / Q(u)² = F_1/t_1²  + Σ_k (ΔF/Δt) (1/t_k − 1/t_{k+1}),

and `E[v̄] = (distance_m/60) ∫ du/Q`, `E[v̄²] = (distance_m/60)² ∫ du/Q²`. For the
published histogram they are 2.92 and 0.633 m/s. The variance is the difference
of the two moments, which loses no accuracy here: the squared coefficient of
variation is about 0.05.
"""
function speed_moments(; distance_m::Real = 10_000.0, bin_edge::Symbol = :left,
                       counts::AbstractVector{<:Integer} = FINISH_TIME_COUNTS,
                       first_bin::Real = FINISH_TIME_FIRST_BIN)
    isfinite(distance_m) && distance_m > 0 ||
        throw(ArgumentError("distance_m must be positive, got $distance_m"))
    t, F = _finish_time_knots(; bin_edge, counts, first_bin)
    m1 = F[1] / t[1]
    m2 = F[1] / t[1]^2
    @inbounds for k in 1:(length(t) - 1)
        ΔF = F[k+1] - F[k]
        Δt = t[k+1] - t[k]
        m1 += (ΔF / Δt) * log(t[k+1] / t[k])
        m2 += (ΔF / Δt) * (1 / t[k] - 1 / t[k+1])
    end
    c = distance_m / 60
    mean = c * m1
    return mean, sqrt(max(c^2 * m2 - mean^2, 0.0))
end

"""
    Population

Intrinsic parameters of the field, independent of the wave configuration.

- `baseline_speed`     : `v̄_i`, free-running speed on the flat (m/s)
- `slope_up_lin`       : `α_i`, linear uphill sensitivity (m/s per unit slope)
- `slope_down_lin`     : `η_i`, linear downhill sensitivity
- `pacing`             : `δ_i`, the drift of the pacing profile
                         `π_i(f) = 1 + δ_i(1 − 2f)`; 0 for a steady runner, and
                         for every runner of a field drawn without pacing types
                         (see [`PacedField`](@ref))

The baseline model uses only `baseline_speed` and `slope_up_lin`, the latter
then playing the role of the published model's single symmetric `m_i`.

The quadratic slope terms `β_i`, `ϑ_i` and the fatigue coefficients
`a_i, b_i, c_i, γ_i` were removed on 2026-11-03 with the energy budget, by the
authors' decision: every run had them at zero, so the model as formulated now
equals the model as run.
"""
struct Population
    N::Int
    baseline_speed::Vector{Float64}
    slope_up_lin::Vector{Float64}
    slope_down_lin::Vector{Float64}
    pacing::Vector{Float64}
end

Base.length(p::Population) = p.N

"""
    sample_population(rng, N; distance_m = 10_000.0, slope_sensitivity = Uniform(-13.0, -3.0),
                      bin_edge = :left, counts = FINISH_TIME_COUNTS, first_bin = 30.0)

Draw a field of `N` runners.

Baseline speeds come from the published finishing-time distribution via inverse
transform sampling, so the field reproduces the São Silvestre pace spread.
Slope sensitivities are drawn from `slope_sensitivity`, matching the published
implementation's range.

`counts` and `first_bin` replace the published histogram by another one, of
finishing times over `distance_m`, in the format of
[`finish_time_quantile`](@ref); [`finish_time_field`](@ref) builds one from a
list of finishing times.

The downhill coefficient and the pacing drift are returned as zeros: under the
enriched law such a runner never speeds up downhill and keeps a steady pace. The
fields of the runs set the downhill coefficient equal to the uphill one
(`eqpop`, [`FinishTimeField`](@ref)) or draw both from the calibration
([`bootstrap_population`](@ref)), and draw the drift with [`PacedField`](@ref).
"""
function sample_population(rng::AbstractRNG, N::Integer;
                           distance_m::Real = 10_000.0,
                           slope_sensitivity = Uniform(-13.0, -3.0),
                           bin_edge::Symbol = :left,
                           counts::AbstractVector{<:Integer} = FINISH_TIME_COUNTS,
                           first_bin::Real = FINISH_TIME_FIRST_BIN)
    N ≥ 1 || throw(ArgumentError("need at least one runner, got N = $N"))
    Q = finish_time_quantile(; bin_edge = bin_edge, counts = counts, first_bin = first_bin)
    v = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        minutes = Q(rand(rng))
        v[i] = distance_m / (minutes * 60)
    end
    return Population(Int(N), v, rand(rng, slope_sensitivity, N),   # uphill
                      zeros(Float64, N), zeros(Float64, N))         # downhill, pacing
end

sample_population(N::Integer; kwargs...) = sample_population(Random.default_rng(), N; kwargs...)

"""
    StartAssignment

Where each runner starts and when they are released. Depends on the wave
configuration, so it is rebuilt for every candidate `θ`.

- `wave`            : 1-based wave index
- `start_pos`       : `x_{0,i} ≤ 0`, metres behind the start line
- `release_time`    : `d̄^w_i`, when the runner may begin moving (s). `Inf` for a
                      wave whose departure is not yet known — see `gap`
- `max_start_speed` : cap on speed before crossing the start line (m/s)
- `row_offset`      : the runner's own offset within their wave, `row·reaction_time`,
                      kept so that a wave released later can be rescheduled
- `gap`             : the `K-1` inter-wave gaps, **empty** when the schedule is
                      already fully determined

WHY `gap` IS CARRIED HERE. The paper times `g_r` from the last runner of
wave `r` crossing the start line to the first runner of wave `r+1` starting —
the original paper's own convention. Clearance is an *output* of the race, so
the departure of every wave after the first is not known when this object is
built: the integrator fills it in as each wave clears. An assignment built with
an explicit `release_time` for every runner leaves `gap` empty and is simulated
exactly as before, which is what the four-argument constructor below produces.
"""
struct StartAssignment
    wave::Vector{Int}
    start_pos::Vector{Float64}
    release_time::Vector{Float64}
    max_start_speed::Vector{Float64}
    row_offset::Vector{Float64}
    gap::Vector{Float64}
end

# A fully scheduled assignment: every release time is already known, so there is
# nothing for the integrator to resolve.
StartAssignment(wave::Vector{Int}, start_pos::Vector{Float64},
                release_time::Vector{Float64}, max_start_speed::Vector{Float64}) =
    StartAssignment(wave, start_pos, release_time, max_start_speed,
                    zeros(Float64, length(wave)), Float64[])

"""
    scheduled(a::StartAssignment) -> Bool

Whether every release time is known up front. `false` means the integrator must
resolve the departures from the clearance times it computes.
"""
scheduled(a::StartAssignment) = isempty(a.gap)

Base.length(a::StartAssignment) = length(a.wave)

"""
    assign_start(rng, pop, wc, course; row_spacing = 0.5, reaction_time = 0.4,
                 mixing = 0.0, start_speed = 2.5)

Place the field behind the start line for wave configuration `wc`.

Runners are ranked fastest-first and cut at the quantiles of `wc`; a fraction
`mixing` of them is then displaced to a uniformly-random wave, modelling the
bib-swapping and self-seeding errors of draft §6 (the exogenous scenario
parameter `p`). Within a wave, runners fill rows of `⌊w(0)⌋` people spaced
`row_spacing` apart, and row `r` is released `r * reaction_time` seconds after
its wave's official start — the row-propagation model of the published §2.1.

`reaction_time` is a *physical* parameter here, not the integrator step; see
the note in [`ModelSpec`](@ref).

`start_speed` is each wave's maximum speed before the line, `v̄₀ʷ` of the published
eq. (3). It is one speed for every wave (2.5 m/s, the published start example, by
default), one speed per wave, or `:median`, the median own speed of the runners in
the wave, after any mixing. `evaluate` and `objective_reference` pass `:median`
when `ModelSpec.wave_start_median` is set.

`paced = true` takes that median over the speeds the runners start at,
`v̄ᵢ(1 + δᵢ)` with `δᵢ` the drift of their pacing profile, rather than over `v̄ᵢ`:
the start speed of the enriched law, which reads the profile. `evaluate` and
`objective_reference` pass it under that law. With every `δᵢ = 0` it changes
nothing, bit for bit.
"""
function assign_start(rng::AbstractRNG, pop::Population, wc::WaveConfig, course::Course;
                      row_spacing::Real = 0.5,
                      reaction_time::Real = 0.4,
                      mixing::Real = 0.0,
                      mixture::Union{Nothing,AbstractMatrix{<:Integer}} = nothing,
                      start_speed::Union{Real,AbstractVector{<:Real},Symbol} = 2.5,
                      paced::Bool = false)
    0 ≤ mixing ≤ 1 || throw(ArgumentError("mixing fraction must lie in [0,1], got $mixing"))
    start_speed isa Symbol && start_speed !== :median &&
        throw(ArgumentError("start_speed must be a speed, one speed per wave, or :median, " *
                            "got :$start_speed"))
    N = pop.N
    sizes = wave_sizes(wc, N)

    # Rank fastest first, then cut at the wave boundaries.
    order = sortperm(pop.baseline_speed; rev = true)
    wave = Vector{Int}(undef, N)
    idx = 1
    @inbounds for r in 1:wc.K, _ in 1:sizes[r]
        wave[order[idx]] = r
        idx += 1
    end

    # Displace runners. Two mechanisms, and they are not the same thing.
    #
    # `mixture` is the published form and the one finding I7 adopts: a K×K matrix
    # whose (w,g) entry is how many group-g runners start in wave w. Column sums
    # are the group populations, so wave sizes are preserved exactly — the
    # published Table 8 row 6 is (2333,500,500 / 500,2333,500 / 500,500,2334),
    # a symmetric exchange leaving 3333/3333/3334 intact.
    #
    # `mixing` is the nominal re-assignment probability: each runner is, with
    # that probability, re-drawn uniformly over all K waves. It does NOT preserve
    # wave sizes (the same configuration came out 3297/3406/3297 at mixing = 0.3)
    # and it is not a symmetric exchange, so it cannot reproduce a published
    # mixture. It is kept because it is what the draft's scenario parameter
    # described, and `nominal_mixing` converts a target realised misplacement
    # into it — but where a mixture matrix is known, supply the matrix.
    if mixture !== nothing
        size(mixture) == (wc.K, wc.K) ||
            throw(ArgumentError("mixture must be $(wc.K)×$(wc.K), got $(size(mixture))"))
        all(≥(0), mixture) || throw(ArgumentError("mixture entries must be non-negative"))
        colsum = vec(sum(mixture, dims = 1))
        colsum == sizes ||
            throw(ArgumentError("mixture column sums $(colsum) must equal the ability-group " *
                                "populations $(sizes); mixing moves runners between waves " *
                                "without changing how many runners a group contains"))
        # Deal each ability group across the waves in the proportions the column
        # asks for. Within a group the choice is random, so which individual is
        # displaced is not systematically the fastest or the slowest of them.
        gstart = 1
        @inbounds for g in 1:wc.K
            members = order[gstart:(gstart + sizes[g] - 1)]
            shuffle!(rng, members)
            k = 1
            for w in 1:wc.K, _ in 1:mixture[w, g]
                wave[members[k]] = w
                k += 1
            end
            gstart += sizes[g]
        end
    elseif mixing > 0 && wc.K > 1
        @inbounds for i in 1:N
            if rand(rng) < mixing
                wave[i] = rand(rng, 1:wc.K)
            end
        end
    end
    # Lay out the start grid. `per_row` runners abreast, rows `row_spacing`
    # apart, row r released `r·reaction_time` after its wave departs.
    #
    # These four numbers used to be inert: they shifted when runners reached the
    # line but nothing downstream read the result. Under the paper's
    # definition of `g` they set the whole schedule, because the next wave
    # departs a fixed time after this one CLEARS — so they are now load-bearing.
    #
    # They are also, as it turns out, right. With the published per-wave start
    # speeds (3.34, 2.92, 2.50 m/s from the Table 8 headers), the departures this
    # grid produces reproduce the published ones: Table 8 row 1 gives
    # (0, 116.6, 239.9) s against the published (0, 117, 241), and row 2 gives
    # (0, 415.6, 838.1) against (0, 416, 839). That is independent corroboration
    # of both the grid geometry and the reading of `g`, since neither the gap
    # column nor the departure column was used to fit anything here.
    start_pos       = Vector{Float64}(undef, N)
    release_time    = Vector{Float64}(undef, N)
    row_offset      = Vector{Float64}(undef, N)
    max_start_speed = Vector{Float64}(undef, N)

    bymedian = start_speed === :median
    speeds = bymedian ? zeros(wc.K) :                       # set per wave below
             start_speed isa Real ? fill(Float64(start_speed), wc.K) :
             collect(Float64, start_speed)
    length(speeds) == wc.K ||
        throw(ArgumentError("start_speed must be a scalar or one value per wave " *
                            "($(wc.K)), got $(length(speeds))"))
    bymedian || all(>(0), speeds) ||
        throw(ArgumentError("start speeds must be positive, got $speeds"))

    per_row = max(1, floor(Int, width(course, 0.0)))
    @inbounds for r in 1:wc.K
        members = findall(==(r), wave)
        # :median makes a wave's start speed the median own speed of the runners it
        # holds, after any mixing, so a faster wave sets off faster. Paced, the speed
        # each starts at: the profile at f = 0, `_pace_factor(pop, i, 0.0)` times v̄ᵢ,
        # the same expression as the target behind the line in src/enriched.jl.
        if bymedian && !isempty(members)
            speeds[r] = paced ?
                median(_pace_factor(pop, i, 0.0) * pop.baseline_speed[i] for i in members) :
                median(view(pop.baseline_speed, members))
        end
        for (k, i) in enumerate(members)
            row = (k - 1) ÷ per_row
            start_pos[i]       = -row * row_spacing
            row_offset[i]      = row * reaction_time
            max_start_speed[i] = speeds[r]
            # Wave 1 departs at t = 0. Every later wave departs once its
            # predecessor has cleared, which the integrator resolves.
            release_time[i] = r == 1 ? row_offset[i] : Inf
        end
    end

    return StartAssignment(wave, start_pos, release_time, max_start_speed,
                           row_offset, copy(float.(wc.g)))
end

function assign_start(pop::Population, wc::WaveConfig, course::Course; kwargs...)
    return assign_start(Random.default_rng(), pop, wc, course; kwargs...)
end

Base.show(io::IO, p::Population) = print(io, "Population(N=", p.N,
    ", v̄ ∈ [", round(minimum(p.baseline_speed); digits = 2), ", ",
    round(maximum(p.baseline_speed); digits = 2), "] m/s)")
