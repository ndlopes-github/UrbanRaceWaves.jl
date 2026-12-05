# The envelope of the records: the spans and the normalized terms of J over every evaluation
# made under the paper's model and settings. It prints what Section 6 of the paper states of
# the event horizon T_max and of the size of the normalized terms.
#
#     julia scripts/paper/envelope_numbers.jl
#
# Output: records/envelope_numbers.txt, also printed. It reads the journals only; nothing is
# simulated, and no package is needed.
#
# Left out, by the name of the journal: the field that the calibrated field of the paper
# superseded (`calibrated`, `_cal2`, `_cal3`), and the checks made under other settings (the
# arithmetic window speed `amean`, the exponential kernel `expkernel`, the time-ordered
# recorder `tord`, the half step `stepcheck`, and K_max = 10, `kmax10`).
#
# Θ is K ≤ 7 with every gap in [15, 400] s. The rows of the original paper, whose gaps of 1 s
# lie outside it, and the probes beyond g_max are counted in the lines marked "all".

include(joinpath(@__DIR__, "journals.jl"))

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const REC = joinpath(ROOT, "records")
const OUT = IOBuffer()
say(a...) = (println(a...); println(OUT, a...))

const LEFT_OUT = ("calibrated", "_cal2", "_cal3", "amean", "expkernel", "tord", "stepcheck", "kmax10")
course(f) = occursin("loop", f) ? "two-lap course" :
            (occursin("variable", f) || occursin("cen2", f)) ? "pinch course" : "São Silvestre course"
inΘ(k::Key) = k[1] <= 7 && all(g -> 15.0 <= g <= 400.0, k[3])

mutable struct Envelope
    n::Int
    nΘ::Int
    span::Float64           # largest span inside Θ, s
    spankey::Any
    net::Float64            # largest span less the sum of the gaps, inside Θ, s
    netall::Float64         # the same over every evaluation
    hi::Vector{Float64}     # largest normalized term, k = 1..5
    lo::Vector{Float64}     # smallest
    hikey::Vector{Any}
end
Envelope() = Envelope(0, 0, -Inf, nothing, -Inf, -Inf, fill(-Inf, 5), fill(Inf, 5), Any[nothing for _ in 1:5])

function main()
    env = Dict{String,Envelope}()
    nfiles = 0
    for f in sort(readdir(REC))
        (startswith(f, "journal_") && endswith(f, ".tsv")) || continue
        any(p -> occursin(p, f), LEFT_OUT) && continue
        j = journal(joinpath(REC, f))
        nfiles += 1
        e = get!(env, course(f), Envelope())
        for (k, d) in j.d, (_, r) in d
            e.n += 1
            net = r.Tspan - sum(k[3]; init = 0.0)
            e.netall = max(e.netall, net)
            for t in 1:5
                r.t[t] > e.hi[t] && ((e.hi[t], e.hikey[t]) = (r.t[t], k))
                e.lo[t] = min(e.lo[t], r.t[t])
            end
            inΘ(k) || continue
            e.nΘ += 1
            r.Tspan > e.span && ((e.span, e.spankey) = (r.Tspan, k))
            e.net = max(e.net, net)
        end
    end
    say("The envelope of the records under the paper's model and settings: ", nfiles, " journals, ",
        sum(e.n for e in values(env)), " evaluations, ", sum(e.nΘ for e in values(env)), " of them inside Θ (K ≤ 7, 15 ≤ g ≤ 400 s).")
    say("T_max = 10 800 s. A term is normalized by its value at the K = 1 reference of its scenario.")
    desc(k) = k === nothing ? "-" : "K = $(k[1]), gaps $(gaps(k))"
    for c in ("São Silvestre course", "pinch course", "two-lap course")
        haskey(env, c) || continue
        e = env[c]
        say("\n", c, ": ", e.n, " evaluations, ", e.nΘ, " inside Θ")
        say(@sprintf("   largest span inside Θ: %.0f s (%s)", e.span, desc(e.spankey)))
        say(@sprintf("   largest span less the sum of the gaps: %.0f s inside Θ, %.0f s over all", e.net, e.netall))
        say(@sprintf("   all: time-lost ratio %.3f to %.3f (largest at %s)", e.lo[1], e.hi[1], desc(e.hikey[1])))
        say(@sprintf("   all: span ratio %.3f to %.3f", e.lo[2], e.hi[2]))
        say(@sprintf("   all: safety ratio %.3f to %.3f (largest at %s)", e.lo[3], e.hi[3], desc(e.hikey[3])))
        say(@sprintf("   all: proximity ratio %.3f to %.3f (largest at %s)", e.lo[5], e.hi[5], desc(e.hikey[5])))
    end
    a = collect(values(env))
    say(@sprintf("\nover the three courses: largest span inside Θ %.0f s; largest span less the gaps %.0f s inside Θ and %.0f s over all, so with six gaps of 400 s no span above about %.0f s is expected;",
                 maximum(e.span for e in a), maximum(e.net for e in a), maximum(e.netall for e in a), maximum(e.netall for e in a) + 2400))
    say(@sprintf("  a horizon of 9000 s would bind for gaps summing to more than about %.0f s.", 9000 - maximum(e.netall for e in a)))
    write(joinpath(REC, "envelope_numbers.txt"), take!(OUT))
    return nothing
end
main()
