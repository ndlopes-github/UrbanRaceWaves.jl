# The Table 8–9 benchmark: scoring the original paper's own configurations under
# this paper's objective, so that an optimised θ* and the manually-found
# published configuration are compared on identical footing.
#
# Without this, "our optimiser beat the published configuration" is not a
# statement about anything: the published tables report their own metric
# (published eq. 8), while §6 minimises a different, dimensionless J. The two
# numbers are not comparable, and the only way to compare the *configurations*
# is to re-score the published ones under J.
#
# THREE THINGS THE CONVERSION HAS TO GET RIGHT, all easy to get wrong silently.
#
# 1. THE PUBLISHED `gap` COLUMN IS NOT THIS MODEL'S `g`. The paper defines its
#    gap as the time between the last runner of a wave crossing the start line
#    and the first runner of the next wave starting. The paper now DEFINES
#    `WaveConfig.g` the same way, so the two are the same quantity and `g` is
#    read straight from the published `gap` column.
#
#    This was not always so, and the change is load-bearing. `g` used to mean
#    the separation between wave *departures*, which differs from the published
#    gap by however long a wave takes to clear the line — at Table 8 row 1 a
#    published gap of 1 s goes with departures 117 s apart — and the conversion
#    read `g` from the differences of the `wdt` column. Under the clearance
#    reading the simulator produces those departures instead of being told them,
#    and it reproduces them: feeding the published gaps gives (0, 116.6, 239.9) s
#    for row 1 against the published (0, 117, 241), and (0, 415.6, 838.1) for
#    row 2 against (0, 416, 839). The `wdt` column is therefore no longer an
#    input to the conversion; it is a prediction to check it against.
#
# 2. WHAT PUTS A PUBLISHED ROW OUTSIDE Θ IS THE GAP FLOOR, NOT THE SPLIT.
#    This reverses what this file used to assert, and the reversal is the whole
#    of finding I7's retraction of the lattice. `q` and `g` are CONTINUOUS: the
#    paper keeps the 5 % / 15 s grids only as a fallback should the
#    continuous search prove unstable, and they are not part of the model. So
#    Table 8's split into thirds, q = (1/3, 2/3), is ADMISSIBLE — its wave
#    shares are 1/3 each, comfortably above the floor δ_q = 0.05 — and so is
#    Table 9's split into quarters. Neither is excluded by anything.
#
#    What does exclude rows is the gap floor. Rows 1, 3 and 6 of both tables are
#    labelled with a 1 s gap, and under the clearance definition that label IS
#    `g`, so those rows carry g = 1 s < g_min = 15 s. The remaining rows (120 s
#    and 300 s, both inside [g_min, g_max] = [15, 400]) lie in Θ exactly as
#    published. Each row is therefore scored as published AND at its projection
#    into Θ, with `BenchmarkRow.feasible` saying which is which; for a row that
#    is already admissible the two coincide and the second scoring is skipped.
#
# 3. THE BENCHMARK MUST BE RUN AT THE PUBLISHED FIELD SIZE. At N = 10⁴ mixing
#    raises the time lost, as the published tables and Track B's independent
#    implementation both show. At N = 2000 on the same course it *lowers* it —
#    the field is then sparse enough that de-synchronising it relieves the start
#    crush faster than misplacement creates overtaking. Measured on Table 8
#    rows 1 and 6 (p = 0 against p = 0.2):
#
#        N = 2000    T_lost 22.2 -> 15.1   ratio 0.68   (mixing helps)
#        N = 10000   T_lost 143.0 -> 283.1 ratio 1.98   (mixing hurts)
#        published                          ratio 1.69
#        Track B                            ratio 1.74
#
#    A reduced field is fine for exercising the harness and useless for drawing
#    a conclusion from it: the sign of the mixing effect inverts.

"""
    PublishedConfig

One row of a published table, converted into this model's terms.

- `wave`      : the configuration as a [`WaveConfig`](@ref); `q` from the wave
  sizes, `g` straight from the published `gap` column — the paper and the
  original paper now define the two the same way
- `gap_label` : the paper's own `gap` column, kept for identification only. It
  is **not** `g` — see the note at the top of this file
- `p`         : realised misplacement, the fraction of the field not starting in
  its ability-appropriate wave, computed from the published mixture matrix
- `tlpr`, `total_time`, `metric` : what the paper printed for this row
"""
struct PublishedConfig
    table::Int
    row::Int
    course::String
    wave::WaveConfig
    gap_label::Float64
    p::Float64
    mixture::Matrix{Int}
    tlpr::Float64
    total_time::Float64
    metric::Float64
end

Base.show(io::IO, c::PublishedConfig) =
    print(io, "PublishedConfig(T", c.table, " r", c.row, ", K=", c.wave.K,
          ", gap label ", round(Int, c.gap_label), " s, p=", round(c.p; digits = 3), ")")

"""
    PUBLISHED_DIR

Where the transcribed tables live. They are **data, not results**: nothing in
this package regenerates them, and they are the ground truth a reproduction is
scored against.
"""
const PUBLISHED_DIR =
    normpath(joinpath(@__DIR__, "..", "data", "published_tables"))

# The fixtures are comma-separated with no quoting — the mixture field uses `;`
# between ability groups precisely so that it needs none (see their README). A
# reader is therefore a few lines, and cheaper than making CSV.jl a dependency
# of the package proper rather than of its scripts and tests.
function _read_fixture(path::AbstractString)
    isfile(path) || throw(ArgumentError("no published-table fixture at $path"))
    lines = readlines(path)
    isempty(lines) && throw(ArgumentError("empty fixture: $path"))
    cols = split(strip(lines[1]), ',')
    out = Vector{Dict{String,String}}()
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        f = split(strip(ln), ',')
        length(f) == length(cols) || continue
        push!(out, Dict(String(cols[i]) => String(f[i]) for i in eachindex(cols)))
    end
    return out
end

"""
    published_configs(table; dir = PUBLISHED_DIR) -> Vector{PublishedConfig}

Every row of a published table, converted for scoring.

The fixture is stored long — one record per (row × wave) — so the records are
grouped by `row` and each group's wave records ordered by `wave` before the
configuration is assembled.
"""
function published_configs(table::Integer; dir::AbstractString = PUBLISHED_DIR)
    recs = _read_fixture(joinpath(dir, "table$(table).csv"))
    isempty(recs) && throw(ArgumentError("no records for table $table in $dir"))
    byrow = Dict{Int,Vector{Dict{String,String}}}()
    for r in recs
        push!(get!(byrow, parse(Int, r["row"]), Dict{String,String}[]), r)
    end
    out = PublishedConfig[]
    for row in sort(collect(keys(byrow)))
        rs = sort(byrow[row]; by = r -> parse(Int, r["wave"]))
        K = length(rs)
        Π = permutedims(reduce(hcat, (parse.(Int, split(r["mixture"], ';')) for r in rs)))
        N = sum(Π)
        wdt = [parse(Float64, r["wdt_s"]) for r in rs]
        # q comes from the ABILITY-GROUP populations, the column sums — those are
        # what q defines. Using the wave sizes (row sums) instead would be wrong
        # wherever the two differ, which is exactly Table 9 rows 6–8: their
        # columns are 2500 each, as they must be, while their rows are
        # 2300/2400/2300/3000, which is the anomaly the fixture README records.
        groups = vec(sum(Π, dims = 1))
        q = [sum(groups[1:r]) / N for r in 1:(K - 1)]
        # g IS the published gap under the clearance definition. The wdt column
        # is no longer an input to the conversion; it is a prediction to check
        # the simulated departures against.
        gap = parse(Float64, rs[1]["gap_s"])
        g = fill(gap, K - 1)
        off = sum(Π[w, h] for w in 1:K, h in 1:K if w != h)
        push!(out, PublishedConfig(Int(table), row, rs[1]["course"],
                                   WaveConfig(K, q, g), gap,
                                   off / N, Π,
                                   parse(Float64, rs[1]["tlpr_s"]),
                                   parse(Float64, rs[1]["total_time_s"]),
                                   parse(Float64, rs[1]["metric"])))
    end
    return out
end

"""
    published_course(name) -> Course

The `Course` a published table's `course` column names.
"""
function published_course(name::AbstractString)
    name == "flat" && return flat_course()
    name == "variable" && return variable_course()
    name == "silvestre" && return silvestre_course()
    name == "inverted_silvestre" && return inverted_silvestre_course()
    throw(ArgumentError("unknown published course $(repr(name))"))
end

# The Euclidean projection of a share vector onto {x : x ≥ δ, Σx = 1}.
#
# Substituting y = x − δ turns that set into the scaled simplex
# {y ≥ 0, Σy = 1 − Kδ}, whose projection is the classical sort-and-threshold
# solution y_w = max(0, u_w − λ) with λ the unique root of Σ max(0, u − λ) = s.
# Here u = Δ − δ already sums to s exactly (because ΣΔ = 1), so the only
# violation λ has to absorb is negativity.
#
# Minimal in the SHARE coordinate, which is the coordinate the floor constraint
# lives in. The projection that is minimal in q is a different point; the floor
# is a statement about shares, so the shares are what is projected.
function _project_shares(Δ::AbstractVector{<:Real}, δ::Real)
    K = length(Δ)
    s = 1 - K * δ
    s ≥ -1e-12 ||
        throw(ArgumentError("K = $K waves cannot all hold a share of $δ; " *
                            "no configuration at this wave count lies in Θ"))
    u = collect(float.(Δ)) .- float(δ)
    v = sort(u; rev = true)
    cs = cumsum(v)
    ρ = 1
    for j in 1:K
        v[j] - (cs[j] - s) / j > 0 && (ρ = j)
    end
    λ = (cs[ρ] - s) / ρ
    return [δ + max(0.0, x - λ) for x in u]
end

"""
    project_to_theta(wc, spec) -> WaveConfig

The nearest configuration inside the envelope `Θ`: every gap clamped into
`[gmin, gmax]`, and — only if some wave falls below the minimum share — the
cutoffs moved by the smallest amount that lifts every share to `delta_q`.

**There is no lattice to snap to.** `q` and `g` are continuous; the 5 % and 15 s
grids survive in the paper only as a fallback, so a configuration is left
exactly as given unless it violates a bound. Table 8's thirds and Table 9's
quarters are therefore fixed points of this map, and a row labelled with a 1 s
gap is not: it comes back with `g = gmin`.

"Smallest" is Euclidean in the wave shares `Δ_w = q_w − q_{w−1}`, which is the
coordinate the floor is stated in; the result is the projection onto
`{Δ ≥ delta_q, ΣΔ = 1}` and is therefore unique.

It cannot repair `K > Kmax` — that is a property of neither `q` nor `g` — so
`feasible` is still the authority on admissibility of the result.
"""
function project_to_theta(wc::WaveConfig, spec::ObjectiveSpec)
    wc.K == 1 && return WaveConfig(1)
    g = [clamp(x, spec.gmin, spec.gmax) for x in wc.g]
    Δ = wave_shares(wc)
    minimum(Δ) ≥ spec.delta_q - 1e-12 && return WaveConfig(wc.K, copy(wc.q), g)
    return from_stick_breaking(_project_shares(Δ, spec.delta_q), g)
end

"""
    BenchmarkRow

One published configuration scored under this paper's objective.

- `published`       : the row, as converted
- `feasible`        : whether it lies in `Θ` as the optimisers define it
- `terms`           : `J` and its five components **at the published
  configuration**, whether or not that configuration is admissible
- `projected`       : its projection into `Θ`, [`project_to_theta`](@ref)
- `projected_feasible`, `projected_terms` : the same for it

Both are carried because they answer different questions. `terms` is what the
paper's own configuration is worth; `projected_terms` is the best the optimisers
could have done in its neighbourhood, and the gap between them is what the
ENVELOPE costs at that point — in practice the 15 s gap floor, since the splits
themselves are admissible. For a row already in `Θ` the two configurations are
identical and so are the two sets of terms, which is not a coincidence to be
read as agreement: it is the same scoring, reported twice.
"""
struct BenchmarkRow
    published::PublishedConfig
    feasible::Feasibility
    terms::ObjectiveTerms
    projected::WaveConfig
    projected_feasible::Feasibility
    projected_terms::ObjectiveTerms
end

Base.show(io::IO, b::BenchmarkRow) =
    print(io, "BenchmarkRow(T", b.published.table, " r", b.published.row,
          ", J = ", round(b.terms.J; digits = 4),
          b.feasible.ok ? " (feasible)" : " (outside Θ)",
          ", projected J = ", round(b.projected_terms.J; digits = 4), ")")

"""
    benchmark_published(m, cfg, N, spec, xspec, table; M, seed, kwargs...)

Score every row of a published table under `J`, both as published and at its
projection into `Θ`.

The reference configuration for the dimensionless objective is built on the same
course and field size, so the returned `J` values are directly comparable with
anything [`anneal`](@ref) or [`bayesopt`](@ref) produces for that course.

**Run this at `N = 10⁴`.** The sign of the mixing effect inverts on a sparse
field; see the note at the top of this file. A reduced `N` exercises the harness
and cannot support a conclusion.

`rows` scores a subset, which is what a quick check wants; omitted, it scores all
of them.

Cost is `2·M` races per scored configuration. A row that already lies in `Θ` is
its own projection and is scored once, so Table 8 — three rows outside `Θ` on
the gap floor, five inside it — costs `11·2M` races rather than `16·2M`.
"""
function benchmark_published(m::ModelSpec, cfg::SimConfig, N::Integer,
                             spec::ObjectiveSpec, xspec::CrossingSpec,
                             table::Integer;
                             M::Integer = 2, seed::Integer = 1234,
                             rows::Union{Nothing,AbstractVector{<:Integer}} = nothing,
                             dir::AbstractString = PUBLISHED_DIR, kwargs...)
    cs = published_configs(table; dir)
    rows === nothing || (cs = filter(c -> c.row in rows, cs))
    isempty(cs) &&
        throw(ArgumentError("no rows of table $table selected (asked for $rows)"))
    course = published_course(first(cs).course)
    ref = objective_reference(m, cfg, course, N, xspec, spec; seed, kwargs...)
    out = BenchmarkRow[]
    for c in cs
        pr = project_to_theta(c.wave, spec)
        # The mixture is rescaled against whichever configuration it is applied
        # to, because the projection may move the ability-group populations: if a
        # wave share were below the floor, the cutoffs shift and the groups with
        # them. (For the published tables it does not — the projection only
        # raises a 1 s gap to 15 s — but the column-sum guard in `assign_start`
        # must be satisfied by construction, not by inspection of the fixture.)
        mixof(w) = w.K > 1 ? (mixture = scale_mixture(c.mixture, wave_sizes(w, N)),) :
                             NamedTuple()
        t  = saa(m, cfg, course, N, c.wave, spec, ref, xspec; M, mixof(c.wave)..., kwargs...)
        # A row already in Θ is its own projection. Re-simulating it would spend
        # 2M races to reproduce a number already in hand, and the two would agree
        # only up to the common random numbers — scoring it twice is not a check,
        # it is a duplicate.
        ts = pr == c.wave ? t :
             saa(m, cfg, course, N, pr, spec, ref, xspec; M, mixof(pr)..., kwargs...)
        push!(out, BenchmarkRow(c, feasible(c.wave, spec, N), t.terms[1],
                                pr, feasible(pr, spec, N), ts.terms[1]))
    end
    return out
end

"""
    best_published(rows) -> BenchmarkRow

The published configuration with the lowest `J` — the manually-found optimum an
optimised `θ*` has to beat, scored on the same footing as `θ*` rather than by
the paper's own metric.
"""
best_published(rows::Vector{BenchmarkRow}) = rows[argmin([r.terms.J for r in rows])]

"""
    scale_mixture(Π, groups) -> Matrix{Int}

The published mixture re-expressed for a field whose ability groups have
populations `groups`.

**A count matrix does not transfer between field sizes, and a percentage matrix
does.** The published mixtures are counts at `N = 10⁴`: Table 8's columns are
3333/3333/3334, which is meaningless for a field of 2000. This converts column
by column through the percentage form the paper adopts — `P = 100 Π/n` —
and back to whole runners at the new populations, which is the same operation an
organiser performs when they say "5 % cross-mixing" and then size the race.

Rounding is by largest remainder, so each column sums to its target exactly
rather than to within a runner or two.
"""
function scale_mixture(Π::AbstractMatrix{<:Integer}, groups::AbstractVector{<:Integer})
    K = size(Π, 1)
    size(Π, 2) == K || throw(ArgumentError("mixture must be square, got $(size(Π))"))
    length(groups) == K ||
        throw(ArgumentError("expected $K group populations, got $(length(groups))"))
    out = zeros(Int, K, K)
    for g in 1:K
        col = @view Π[:, g]
        tot = sum(col)
        tot == 0 && continue
        exact = [c * groups[g] / tot for c in col]
        out[:, g] = floor.(Int, exact)
        short = groups[g] - sum(out[:, g])
        for r in sortperm(exact .- floor.(exact); rev = true)[1:max(0, short)]
            out[r, g] += 1
        end
    end
    return out
end

"""
    exchange_mixture(sizes, m) -> Matrix{Int}

The shared-exchange mixture of the paper's Table 2: every unordered pair of
waves swaps `m` runners, so `Π[w,g] = m` off the diagonal and the diagonal takes
whatever keeps each column summing to its ability group.

Column sums are the group populations by construction and row sums come out
equal to them, so wave sizes are preserved exactly — the mixture is a symmetric
exchange, not a reassignment, and `sizes[w]` is both group `w`'s population and
wave `w`'s size. Total displacement is `m·K(K−1)`, and wave `w` receives
`(K−1)m` foreign runners.

**`m` is the scenario index** and the paper restricts it to whole multiples
of 5, capped by the requirement that no wave be more than half foreign:
`(K−1)m ≤ n_w/2` for every `w`. That cap is enforced here — see
[`m_max`](@ref) — and it is strictly tighter than merely keeping the diagonal
non-negative, which is what this guard used to check. The readable label for a
scenario remains the displaced fraction `p = m K(K−1)/N`
([`displaced_fraction`](@ref)).
"""
function exchange_mixture(sizes::AbstractVector{<:Integer}, m::Integer)
    K = length(sizes)
    K ≥ 1 || throw(ArgumentError("need at least one wave"))
    m ≥ 0 || throw(ArgumentError("exchange count must be non-negative, got $m"))
    K == 1 && return reshape([Int(sizes[1])], 1, 1)
    Π = fill(Int(m), K, K)
    for g in 1:K
        # The 50 % rule: wave g receives (K−1)m foreign runners out of sizes[g],
        # so 2(K−1)m ≤ sizes[g]. This implies the diagonal is non-negative (it
        # is then at least sizes[g]/2), so one check covers both.
        2 * (K - 1) * m ≤ sizes[g] ||
            throw(ArgumentError("an exchange of $m per pair puts $((K-1)*m) foreign " *
                                "runners into wave $g, which holds $(sizes[g]): that " *
                                "is more than the 50 % the paper allows"))
        Π[g, g] = sizes[g] - (K - 1) * m
    end
    return Π
end

"""
    m_max(wc, N) -> Int

The largest admissible exchange count: the greatest multiple of 5 satisfying
`(K−1)m ≤ n_w/2` for every wave, i.e. `m ≤ min_w n_w / (2(K−1))`.

The cap is the paper's own — no wave may be more than half foreign — and
the multiple of 5 is its grid on `m`. Returns `0` at `K = 1`, where there is no
pair to exchange across.

Wave sizes are taken as [`wave_sizes`](@ref)`(wc, N)`, the realised integer
counts that [`exchange_mixture`](@ref) is actually handed, rather than the exact
`N(q_w − q_{w−1})`; the two differ by at most one runner.
"""
function m_max(wc::WaveConfig, N::Integer)
    wc.K == 1 && return 0
    sizes = wave_sizes(wc, N)
    return 5 * floor(Int, minimum(sizes) / (2 * (wc.K - 1) * 5))
end

"""
    displaced_fraction(wc, N, m) -> Float64

The scenario label `p = m K(K−1)/N`: the fraction of the field not starting in
its ability-appropriate wave under a shared exchange of `m` per pair.

`m` is the primary index — `p` is what a reader of the sweep sees, and it is a
different `m` at every `K` for a fixed `p`, which is why it is reported and not
searched over.
"""
function displaced_fraction(wc::WaveConfig, N::Integer, m::Integer)
    N > 0 || throw(ArgumentError("N must be positive, got $N"))
    m ≥ 0 || throw(ArgumentError("exchange count must be non-negative, got $m"))
    wc.K == 1 && return 0.0
    return m * wc.K * (wc.K - 1) / N
end

"""
    mixture_at(wc, N, m) -> (Π, m, p)

The mixture matrix at exchange count `m`, with the displaced fraction it
realises. **This is the primary constructor**: the sweep is indexed on `m`.

`m` must be a whole multiple of 5 and at most [`m_max`](@ref)`(wc, N)`. Both are
*rejected* rather than rounded, so a caller that drifts off the grid or past the
50 % cap sees it as an error rather than as a scenario it did not ask for.
"""
function mixture_at(wc::WaveConfig, N::Integer, m::Integer)
    sizes = wave_sizes(wc, N)
    wc.K == 1 && return (exchange_mixture(sizes, 0), 0, 0.0)
    m ≥ 0 || throw(ArgumentError("exchange count must be non-negative, got $m"))
    m % 5 == 0 ||
        throw(ArgumentError("the exchange count moves in whole multiples of 5, got $m"))
    mm = m_max(wc, N)
    m ≤ mm || throw(ArgumentError("m = $m exceeds the 50 %-foreign cap m_max = $mm " *
                                  "at K = $(wc.K), N = $N"))
    return (exchange_mixture(sizes, Int(m)), Int(m), displaced_fraction(wc, N, m))
end

"""
    mixture_for(wc, N, p) -> (Π, m, p_realised)

Convenience for a caller who thinks in displaced fractions: the admissible `m`
nearest to the one `p` asks for, and the fraction that `m` actually realises.

**`m` is primary, not `p`.** `p` is a label, `p = m K(K−1)/N`, and the admissible
values of `m` are the multiples of 5 up to [`m_max`](@ref); this rounds
`pN/[K(K−1)]` to the nearest of them and clamps to the cap. The realised `m` and
`p` are returned rather than assumed, because the target is attained only up to
that rounding and, at a `p` beyond the 50 % cap, not at all. `p = 0` gives the
identity mixture and `m = 0`.
"""
function mixture_for(wc::WaveConfig, N::Integer, p::Real)
    0 ≤ p ≤ 1 || throw(ArgumentError("displaced fraction must lie in [0,1], got $p"))
    sizes = wave_sizes(wc, N)
    wc.K == 1 && return (exchange_mixture(sizes, 0), 0, 0.0)
    target = p * N / (wc.K * (wc.K - 1))
    m = clamp(5 * round(Int, target / 5), 0, m_max(wc, N))
    return (exchange_mixture(sizes, m), m, displaced_fraction(wc, N, m))
end
