# A per-run, append-only record of every evaluation an optimiser makes.
#
# WHY IT EXISTS. On 8 October 2026 the workstation died mid-afternoon and took
# five optimisation runs with it -- about 21 core-hours, none of it recoverable,
# because a run held everything in memory until it returned. A journal makes a
# killed run RESUMABLE: restarted on the same file, it replays what is there and
# recomputes only what is not. It also makes a run OBSERVABLE while it runs, one
# line per evaluation, and it is the per-evaluation record of all five terms that
# §8's sensitivity analysis needs and that the optimisers' own traces, which keep
# only J, cannot supply.

# Two formats. v2, written since 2026-11-03, adds the two start-zone diagnostics of
# `ObjectiveTerms` after `Bmax`; v1 is every journal before it, read with them `NaN`.
# A journal keeps the format it was created in, so a file never mixes the two.
const _JOURNAL_MAGIC = Dict(1 => "# BoostRace2 evaluation journal v1",
                            2 => "# BoostRace2 evaluation journal v2")
const _JOURNAL_VERSION = 2
const _JOURNAL_COLUMNS = Dict(
    1 => join(("K", "q", "g", "seed", "lost", "span", "safety", "waves", "proximity", "J",
               "T_lost", "T_span", "Bmax", "n_unfinished", "tag", "unix_time"), '\t'),
    2 => join(("K", "q", "g", "seed", "lost", "span", "safety", "waves", "proximity", "J",
               "T_lost", "T_span", "Bmax", "x_Bmax", "Bmax_zone", "n_unfinished", "tag",
               "unix_time"), '\t'))
const _JournalKey = Tuple{Int,Vector{Float64},Vector{Float64},Int}

"""
    EvalJournal(path; tag = "")

An append-only file holding one line per evaluation `(θ, seed)` made through
[`saa`](@ref) with `journal = j`, carrying every field of
[`ObjectiveTerms`](@ref) at full `Float64` precision. Pass it to [`anneal`](@ref)
or [`bayesopt`](@ref) as `journal = j`; they forward it to `saa`. Opening an
existing file loads it; a missing one is created.

**Why replaying it is exact.** Restart an interrupted run on the same journal and
every evaluation already on file is served from it instead of simulated. The
restarted optimiser then retraces the interrupted one step for step, because

1. `evaluate` is a function of `(θ, seed)` once the run's settings are fixed: it
   draws from `Xoshiro(seed)` and from no global stream;
2. `anneal` and `bayesopt` draw only from their own seeded `rng`, and their
   control flow depends on nothing but the values `saa` returns, with no clock
   and no global RNG;
3. a `Float64` written with `print` and read with `parse` is the same `Float64`.

(3) holds by construction (shortest round-trip printing). (1) and (2) are
properties of the current code, and (1) is **checked rather than trusted**, twice.
Every call must present the settings fingerprint already on file (model,
numerics, course identity, `N`, objective, reference, crossing spec, and every
keyword `saa` forwards to `evaluate`), or it throws. The first call after
reopening a non-empty journal also re-simulates the first entry and requires every
field on file to agree bit for bit. That catches a change in the *code*, and in the
course geometry, which the fingerprint records only by name and length.

**Two formats.** A new journal is written in v2, which records the start-zone
diagnostics `x_Bmax` and `Bmax_zone` of [`ObjectiveTerms`](@ref). A v1 journal, every
one written before 2026-11-03, is read with both `NaN` and appended to in v1, so a
file never mixes the two; its first-entry check compares the ten fields it holds.

The same mechanism dedupes within a run. An incumbent re-evaluated on seeds it
already has (annealing does this whenever `M` grows) is served from the journal,
which is the in-memory cache, made persistent.

**Crash tolerance.** Each line is appended whole, in one write. After a crash the
file holds a prefix of what was written, possibly ending in an unterminated or
malformed line. Reopening drops that damaged *tail* and truncates the file to its
last good line. A damaged line followed by a good one is corruption, not a crash
tail, and throws.

`tag` is written with each new line to say which phase computed it (`"SA"`,
`"BO"`); set `j.tag` between phases. `j.replayed` and `j.recorded` count
evaluations served and computed in this session.
"""
mutable struct EvalJournal
    path::String
    fingerprint::String             # "" until the first call fixes it
    entries::Dict{_JournalKey,ObjectiveTerms}
    first::Union{Nothing,_JournalKey}
    verified::Bool                  # false until the first-entry check passes
    tag::String
    replayed::Int
    recorded::Int
    version::Int                    # the file's format, 1 or 2
end

function EvalJournal(path::AbstractString; tag::AbstractString = "")
    j = EvalJournal(String(path), "", Dict{_JournalKey,ObjectiveTerms}(), nothing, true,
                    String(tag), 0, 0, _JOURNAL_VERSION)
    if !isfile(j.path)
        d = dirname(j.path)
        isempty(d) || mkpath(d)
        open(io -> write(io, _JOURNAL_MAGIC[j.version] * "\n"), j.path, "w")
        return j
    end
    text = read(j.path, String)
    v = findfirst(k -> startswith(text, _JOURNAL_MAGIC[k] * "\n"), (1, 2))
    v === nothing &&
        throw(ArgumentError("$(j.path) is not a v1 or v2 evaluation journal"))
    j.version = v
    # complete lines only: an unterminated tail is a write the crash cut short
    lines = SubString{String}[]
    ends = Int[]
    start = 1
    while start <= ncodeunits(text)
        stop = findnext(==('\n'), text, start)
        stop === nothing && break
        push!(lines, SubString(text, start, prevind(text, stop)))
        push!(ends, stop)
        start = stop + 1
    end
    keep = ends[end]                 # bytes worth keeping; shrinks on a damaged tail
    damaged = 0                      # index of the first malformed data line
    for (i, line) in enumerate(lines)
        i == 1 && continue                                   # the magic line
        if damaged > 0
            # past the damage nothing may change state; a good entry here means
            # the damage is not a tail
            _parse_entry(line, j.version) === nothing ||
                throw(ArgumentError("$(j.path): line $damaged is malformed but line $i " *
                                    "after it is not, which is corruption rather than " *
                                    "a crash tail"))
            continue
        end
        if startswith(line, "# fingerprint ")
            isempty(j.fingerprint) && isempty(j.entries) ||
                throw(ArgumentError("$(j.path): a fingerprint line at line $i, after " *
                                    "the journal's settings or entries were fixed"))
            j.fingerprint = String(chop(line; head = length("# fingerprint "), tail = 0))
            continue
        end
        (line == _JOURNAL_COLUMNS[j.version] || startswith(line, '#')) && continue
        parsed = _parse_entry(line, j.version)
        if parsed === nothing
            damaged = i
            keep = ends[i-1]
            continue
        end
        isempty(j.fingerprint) &&
            throw(ArgumentError("$(j.path): an entry at line $i precedes any fingerprint"))
        key, t = parsed
        j.entries[key] = t
        j.first === nothing && (j.first = key)
    end
    keep < ncodeunits(text) && open(io -> truncate(io, keep), j.path, "r+")
    j.verified = isempty(j.entries)
    return j
end

Base.show(io::IO, j::EvalJournal) =
    print(io, "EvalJournal(", repr(j.path), ": ", length(j.entries), " on file, ",
          j.replayed, " replayed and ", j.recorded, " recorded this session",
          j.verified ? "" : ", first-entry check pending", ")")

function _parse_floats(s::AbstractString)
    isempty(s) && return Float64[]
    out = Float64[]
    for t in split(s, ',')
        x = tryparse(Float64, t)
        x === nothing && return nothing
        push!(out, x)
    end
    return out
end

# `(key, terms)` for a well-formed entry line of a journal of format `version`,
# `nothing` for anything else. v2 has the two start-zone diagnostics after `Bmax`.
function _parse_entry(line::AbstractString, version::Int)
    f = split(line, '\t')
    nz = version == 2 ? 2 : 0                 # the diagnostics' columns
    length(f) == 16 + nz || return nothing
    K = tryparse(Int, f[1])
    seed = tryparse(Int, f[4])
    nunf = tryparse(Int, f[14 + nz])
    (K === nothing || seed === nothing || nunf === nothing) && return nothing
    q = _parse_floats(f[2])
    g = _parse_floats(f[3])
    (q === nothing || g === nothing) && return nothing
    (length(q) == K - 1 && length(g) == K - 1) || return nothing
    v = Float64[]
    for k in 5:(13 + nz)
        x = tryparse(Float64, f[k])
        x === nothing && return nothing
        push!(v, x)
    end
    tryparse(Float64, f[16 + nz]) === nothing && return nothing
    t = nz == 0 ? ObjectiveTerms(v..., nunf) : ObjectiveTerms(v[1:9]..., nunf, v[10], v[11])
    return (K, q, g, seed), t
end

function _entry_line(key::_JournalKey, t::ObjectiveTerms, tag::AbstractString, version::Int)
    K, q, g, seed = key
    io = IOBuffer()
    print(io, K, '\t')
    join(io, q, ',')
    print(io, '\t')
    join(io, g, ',')
    print(io, '\t', seed)
    for x in (t.lost, t.span, t.safety, t.waves, t.proximity, t.J, t.T_lost, t.T_span, t.Bmax)
        print(io, '\t', x)
    end
    version == 2 && print(io, '\t', t.x_Bmax, '\t', t.Bmax_zone)
    print(io, '\t', t.n_unfinished, '\t', replace(tag, r"\s" => "_"), '\t', time(), '\n')
    return String(take!(io))
end

# One write per call, so a crash leaves at most one damaged line, at the tail.
_append_raw!(j::EvalJournal, s::String) = (open(io -> write(io, s), j.path, "a"); nothing)

# The settings an evaluation depends on, printed exactly: Float64 at full
# precision, structs field by field, functions by name (and captures). Not
# `repr`, because several of these types have a `show` that rounds.
_fp(io::IO, x::Float64) = print(io, x)
_fp(io::IO, x::Integer) = print(io, x)
_fp(io::IO, x::Union{Symbol,AbstractString,Char}) = show(io, x)
_fp(io::IO, c::Course) = (print(io, "Course("); show(io, c.name);
                          print(io, ',', c.lap_length, ',', c.nlaps, ')'))
function _fp(io::IO, x::Union{Tuple,AbstractArray})
    x isa AbstractArray && print(io, join(size(x), 'x'), ':')
    print(io, '[')
    for y in x
        _fp(io, y)
        print(io, ',')
    end
    print(io, ']')
end
# A field added to a settings type after journals were written under it is left
# out of the fingerprint while it holds the value that reproduces the earlier
# behaviour bit for bit, so those journals still replay; any other value prints,
# and refuses them. The re-simulated first entry checks the claim of bit-identity.
_fp_omit(x, f::Symbol) = false
_fp_omit(m::ModelSpec, f::Symbol) =
    ((f === :kernel_ramp || f === :delay_fade) && getfield(m, f) == 0) ||
    (f === :pace_from_line && !m.pace_from_line) ||
    (f === :wave_start_median && !m.wave_start_median) ||
    ((f === :kernel_reach || f === :kernel_taper) && getfield(m, f) == 0)
_fp_omit(x::CrossingSpec, f::Symbol) =
    (f === :x_start && x.x_start == 0) || (f === :kappa_loop && x.kappa_loop == 1) ||
    (f === :harmonic_speed && !x.harmonic_speed) ||
    (f === :time_ordered && !x.time_ordered)

function _fp(io::IO, x)
    T = typeof(x)
    isstructtype(T) || return show(io, x)
    print(io, x isa Function ? nameof(x) : nameof(T), '(')
    for f in fieldnames(T)
        _fp_omit(x, f) && continue
        print(io, f, '=')
        _fp(io, getfield(x, f))
        print(io, ';')
    end
    print(io, ')')
end

function _fingerprint(m, cfg, course, N, spec, ref, xspec; kwargs...)
    io = IOBuffer()
    for (name, x) in (("model", m), ("numerics", cfg), ("course", course), ("N", N),
                      ("objective", spec), ("reference", ref), ("crossings", xspec))
        print(io, name, '=')
        _fp(io, x)
        print(io, ' ')
    end
    for (k, v) in sort!(collect(pairs(kwargs)); by = first)
        print(io, k, '=')
        _fp(io, v)
        print(io, ' ')
    end
    return String(take!(io))
end

# The single point through which `saa` evaluates: straight through without a
# journal, serve-or-compute-and-record with one.
_journaled(::Nothing, m, cfg, course, N, wc, spec, ref, xspec, seed; kwargs...) =
    evaluate(m, cfg, course, N, wc, spec, ref, xspec; seed, kwargs...)

function _journaled(j::EvalJournal, m, cfg, course, N, wc, spec, ref, xspec, seed; kwargs...)
    fp = _fingerprint(m, cfg, course, N, spec, ref, xspec; kwargs...)
    if isempty(j.fingerprint)
        _append_raw!(j, "# fingerprint " * fp * "\n" * _JOURNAL_COLUMNS[j.version] * "\n")
        j.fingerprint = fp
    elseif fp != j.fingerprint
        throw(ArgumentError("journal $(j.path) was written under different settings, " *
                            "and replaying it would splice two experiments into one run.\n" *
                            "  on file:   $(j.fingerprint)\n  this call: $fp"))
    end
    j.verified || _check_first_entry!(j, m, cfg, course, N, spec, ref, xspec; kwargs...)
    key = (Int(wc.K), copy(wc.q), copy(wc.g), Int(seed))
    hit = get(j.entries, key, nothing)
    if hit !== nothing
        j.replayed += 1
        return hit
    end
    t = evaluate(m, cfg, course, N, wc, spec, ref, xspec; seed, kwargs...)
    _append_raw!(j, _entry_line(key, t, j.tag, j.version))
    j.entries[key] = t
    j.first === nothing && (j.first = key)
    j.recorded += 1
    return t
end

function _check_first_entry!(j::EvalJournal, m, cfg, course, N, spec, ref, xspec; kwargs...)
    K, q, g, seed = j.first
    t = evaluate(m, cfg, course, N, WaveConfig(K, q, g), spec, ref, xspec; seed, kwargs...)
    old = j.entries[j.first]
    _same_terms(t, old) ||
        error("journal $(j.path): re-simulating its first entry (K = $K, seed = $seed) " *
              "gives $t where the file holds $old. The code, or a setting the " *
              "fingerprint cannot see, has changed since it was written, and replaying " *
              "it would splice two objectives into one run. Start a new journal.")
    j.verified = true
    return nothing
end
