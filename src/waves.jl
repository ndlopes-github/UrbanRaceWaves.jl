# Wave-start configuration: the decision vector θ = (K, q, g) of draft §6,
# together with the stick-breaking reparametrisation that Algorithm 2 proposes
# moves in.

"""
    WaveConfig(K, q, g)

A wave-start configuration: the decision vector `θ = (K, q, g)` of draft §6.

- `K` : number of waves, `K ≥ 1`
- `q` : `K-1` ability-quantile cutoffs, strictly increasing in `(0, 1)`
- `g` : `K-1` inter-wave departure gaps, in seconds, each `≥ 0`

Runners are ranked by expected finish time and split at the quantiles `q`, so
wave 1 holds the fastest fraction `q[1]` of the field. A single-wave
configuration has empty `q` and `g`.

The constructor validates the ordering; it is the only place that does, so
every `WaveConfig` in circulation is feasible by construction.
"""
struct WaveConfig
    K::Int
    q::Vector{Float64}
    g::Vector{Float64}

    function WaveConfig(K::Integer, q::AbstractVector{<:Real}, g::AbstractVector{<:Real})
        K ≥ 1 || throw(ArgumentError("need at least one wave, got K = $K"))
        length(q) == K - 1 ||
            throw(ArgumentError("expected $(K-1) quantile cutoffs for K = $K waves, got $(length(q))"))
        length(g) == K - 1 ||
            throw(ArgumentError("expected $(K-1) gaps for K = $K waves, got $(length(g))"))
        isempty(q) || all(0 .< q .< 1) ||
            throw(ArgumentError("quantile cutoffs must lie strictly inside (0,1), got $q"))
        issorted(q, lt = <=) ||
            throw(ArgumentError("quantile cutoffs must be strictly increasing, got $q"))
        all(≥(0), g) ||
            throw(ArgumentError("inter-wave gaps must be non-negative, got $g"))
        return new(Int(K), collect(Float64, q), collect(Float64, g))
    end
end

WaveConfig(K::Integer) = WaveConfig(K, Float64[], Float64[])

# Two configurations are the same configuration when they describe the same
# split and the same departures. Without this, `==` falls back to object
# identity and two structurally identical `WaveConfig`s compare unequal, which
# is wrong for a value type and quietly breaks any caching keyed on one.
Base.:(==)(a::WaveConfig, b::WaveConfig) = a.K == b.K && a.q == b.q && a.g == b.g
Base.hash(wc::WaveConfig, h::UInt) = hash(wc.g, hash(wc.q, hash(wc.K, hash(:WaveConfig, h))))

"""
    nwaves(wc::WaveConfig)

Number of waves.
"""
nwaves(wc::WaveConfig) = wc.K

"""
    wave_fractions(wc::WaveConfig)

Fraction of the field in each wave: the stick-breaking weights
`Δ = (q₁, q₂-q₁, …, 1-q_{K-1})`. Strictly positive and summing to 1.
"""
function wave_fractions(wc::WaveConfig)
    Δ = Vector{Float64}(undef, wc.K)
    prev = 0.0
    @inbounds for r in 1:(wc.K - 1)
        Δ[r] = wc.q[r] - prev
        prev = wc.q[r]
    end
    Δ[wc.K] = 1 - prev
    return Δ
end

"""
    from_fractions(Δ, g)

Inverse of [`wave_fractions`](@ref): build a `WaveConfig` from stick-breaking
weights `Δ` (positive, summing to 1) and gaps `g`.

This is the map Algorithm 2 relies on — a quantile move perturbs `log Δ` and
renormalises, so the resulting cutoffs are automatically ordered and no
ordering-violation rejections occur.
"""
function from_fractions(Δ::AbstractVector{<:Real}, g::AbstractVector{<:Real})
    all(>(0), Δ) || throw(ArgumentError("stick-breaking weights must be positive, got $Δ"))
    K = length(Δ)
    s = sum(Δ)
    q = Vector{Float64}(undef, K - 1)
    acc = 0.0
    @inbounds for r in 1:(K - 1)
        acc += Δ[r] / s
        q[r] = acc
    end
    return WaveConfig(K, q, g)
end

"""
    departure_times(wc::WaveConfig)

Official start time of each wave, in seconds after the race start: `0` for
wave 1, and the cumulative sum of the gaps thereafter.
"""
function departure_times(wc::WaveConfig)
    t = Vector{Float64}(undef, wc.K)
    t[1] = 0.0
    @inbounds for r in 2:wc.K
        t[r] = t[r - 1] + wc.g[r - 1]
    end
    return t
end

"""
    wave_sizes(wc::WaveConfig, N)

Number of runners in each wave for a field of `N`, allocated by the largest
remainder method so that the sizes sum to exactly `N` and each is as close as
possible to `N * Δ`.
"""
function wave_sizes(wc::WaveConfig, N::Integer)
    N ≥ 0 || throw(ArgumentError("N must be non-negative, got $N"))
    Δ = wave_fractions(wc)
    exact = Δ .* N
    sizes = floor.(Int, exact)
    deficit = N - sum(sizes)
    # hand the remaining runners to the waves with the largest fractional parts
    order = sortperm(exact .- sizes; rev = true)
    @inbounds for i in 1:deficit
        sizes[order[i]] += 1
    end
    return sizes
end

Base.show(io::IO, wc::WaveConfig) = print(io, "WaveConfig(K=", wc.K,
    ", q=", round.(wc.q; digits = 3), ", g=", round.(wc.g; digits = 1), "s)")
