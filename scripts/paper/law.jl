# The speed-law argument the run scripts share.
#
#     baseline[:wave_start_median=true]
#     enriched[:kernel_ramp=E,delay_fade=W,pace_from_line=true,wave_start_median=true,memory_length=L]
#
# The continuous law of 13 October 2026 is kernel_ramp = 0.5 and delay_fade = 0.01
# (src/enriched.jl). Since 14 October the paper's law also has two start
# settings (src/model.jl):
# - pace_from_line = true starts each runner's carried pace at the start line,
#   from the original's start speed;
# - wave_start_median = true makes each wave's start speed the median speed of
#   its runners, under both laws.
#
# Since 3 November the momentum's memory length λ may be given too: the final
# model takes λ = 859 m from the mixed-effects fit (variant D), where every earlier
# run had 979 m. The final model's law is therefore
#
#     enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=859
#
# Version 11.14 (2026-11-14) replaces the kernel by the plateau kernel and removes
# the momentum. Its law is
#
#     enriched:kernel_ramp=0.5,delay_fade=0.01,pace_from_line=true,wave_start_median=true,memory_length=0,kernel_reach=5.5,kernel_taper=2.5
#
# memory_length=0 makes the free speed the target itself (ψ = 0), and with
# pace_from_line=true the start speed acts before the line only. Tag:
# `_ramp0.5_fade0.01_line_median_lambda0_reach5.5_taper2.5`.
#
# Any parameter may be left out. An absent one takes the value that reproduces
# the earlier runs: 0, 0, false, false, 979. So plain `enriched` is the hard-edged
# law every run before 13 October was made with.
#
#     include("law.jl"); KIND, LAWKW = law_spec(ARGS[1]); m = law_model(KIND, LAWKW)
#
# `law_tag(LAWKW)` names a run's journal and log. It is empty for the hard-edged
# law, so the runs made before 13 October still find their journals. Any other law
# gets its own tag, e.g. `_ramp0.5_fade0.01_line`, or `_lambda859` for λ = 859 m,
# so a run under it can never open, or be refused by, a journal written under
# another.

using UrbanRaceWaves

const LAW_REALS = (:kernel_ramp, :delay_fade, :memory_length, :kernel_reach, :kernel_taper)
const LAW_FLAGS = (:pace_from_line, :wave_start_median)
const LAW_BOTH  = (:wave_start_median,)    # the start-speed rule applies to both laws

function law_spec(arg::AbstractString)
    p = split(arg, ':'; limit = 2)
    kind = lowercase(p[1])
    kind in ("baseline", "enriched") ||
        error("the law must be baseline[:wave_start_median=true] or enriched[:kernel_ramp=E," *
              "delay_fade=W,pace_from_line=true,wave_start_median=true,memory_length=L], got $arg")
    mods = length(p) == 2 ? split(p[2], ',') : SubString{String}[]
    kvs = split.(mods, '=')
    all(kv -> length(kv) == 2 && Symbol(kv[1]) in (LAW_REALS..., LAW_FLAGS...), kvs) ||
        error("the law takes $(join((LAW_REALS..., LAW_FLAGS...), ", ")) only, got $(p[2])")
    val(k, v) = k in LAW_FLAGS ? parse(Bool, v) : parse(Float64, v)
    kw = (; (Symbol(k) => val(Symbol(k), v) for (k, v) in kvs)...)
    enrichedonly = filter(k -> !(k in LAW_BOTH), keys(kw))
    kind == "baseline" && !isempty(enrichedonly) &&
        error("$(join(enrichedonly, ", ")) belong to the enriched law")
    return kind, kw
end

law_model(kind::AbstractString, kw::NamedTuple) =
    kind == "baseline" ? ModelSpec(Baseline(); kw...) : ModelSpec(Enriched(); kw...)

function law_tag(kw::NamedTuple)
    s = ""
    get(kw, :kernel_ramp, 0.0) == 0 || (s *= "_ramp$(kw.kernel_ramp)")
    get(kw, :delay_fade, 0.0) == 0 || (s *= "_fade$(kw.delay_fade)")
    get(kw, :pace_from_line, false) && (s *= "_line")
    get(kw, :wave_start_median, false) && (s *= "_median")
    λ0 = ModelSpec(Enriched()).memory_length
    λ = Float64(get(kw, :memory_length, λ0))
    λ == λ0 || (s *= "_lambda" * (isinteger(λ) ? string(Int(λ)) : string(λ)))
    get(kw, :kernel_reach, 0.0) == 0 || (s *= "_reach$(kw.kernel_reach)")
    get(kw, :kernel_taper, 0.0) == 0 || (s *= "_taper$(kw.kernel_taper)")
    return s
end
