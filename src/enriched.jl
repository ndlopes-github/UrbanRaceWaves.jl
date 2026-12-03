# The enriched speed law of §3: a smooth kernel density, a proximity- and
# slowness-weighted delaying speed, an asymmetric slope response, pace momentum,
# and a per-runner pacing profile.
#
# WHAT MAKES IT DIFFERENT FROM `Baseline`, term by term:
#
#   density      a discrete count of runners in the vital space becomes the
#                kernel-weighted D_i = (d/(A_i Z)) Σ K(x_j − x_i), normalised so
#                that a uniform field at D₀ runners·m⁻² returns exactly D₀
#   weight       the piecewise ramp (which JUMPS from 0 to 0.4) becomes
#                F(D) = 1/(1+βD), continuous and with no cap
#   delaying     the mean of the five slowest becomes a weighted mean over the
#                SLOWER runners ahead, weighted by proximity and by slowness
#   slope        v̄ + ς s becomes v̄ φ(s) with separate uphill and downhill
#                linear coefficients
#   pacing       the target is scaled by the runner's profile
#                π(f) = 1 + δ(1 − 2f), f the fraction of the race run (src/pacing.jl)
#   momentum     pace carries: u relaxes toward its slope-adjusted target with
#                persistence ψ = exp(−v̄ δt/λ)
#
# The energy budget of the earlier drafts (E ∈ [0,1] depleting with effort, climb
# and crowding) and the quadratic slope terms were removed on 2026-11-03, by the
# authors' decision; every run had them off.
#
# IT REDUCES TO `Baseline`. With the uphill and downhill linear coefficients
# equal, δ = 0 and λ → 0 (so ψ → 0, no momentum), v̄ φ(s) is exactly v̄ + ς s and
# the free speed is exactly the baseline profile speed.
# The two laws then differ only where the paper says they should: in the density
# weight and in which runners set the delaying speed. `test/enriched.jl` asserts
# that reduction rather than leaving it as a claim.

# v̄ φ(s): the slope-adjusted target speed, with the branch chosen by the sign of
# the slope. Written as v̄ + lin·s rather than as v̄·(1 + …) so that the
# coefficients are the ones `Population` already carries and the baseline form is
# literally this. The quadratic terms it had until 2026-11-03 were zero in every
# run, so dropping them changed no result: `a + 0.0·s·s` is `a` exactly.
@inline function _target_speed(pop::Population, i::Int, s::Float64)
    @inbounds if s ≥ 0.0
        return pop.baseline_speed[i] + pop.slope_up_lin[i] * s
    else
        return pop.baseline_speed[i] + pop.slope_down_lin[i] * s
    end
end

# π_i(f) = 1 + δ_i (1 − 2f), the pacing profile at the fraction f of the race run
# (src/pacing.jl). With δ_i = 0 it is 1.0 exactly, since 0.0·(1 − 2f) is ±0.0 for
# every finite f, so an unpaced runner's target is unchanged bit for bit.
@inline _pace_factor(pop::Population, i::Int, f::Float64) =
    @inbounds 1.0 + pop.pacing[i] * (1.0 - 2.0 * f)

# The fraction of the race run, f = x/L clamped to [0, 1]: 0 behind the line and
# 1 past the finish, where the profile holds its end values.
@inline _race_fraction(x::Float64, finishline::Float64) =
    x ≤ 0.0 ? 0.0 : (x ≥ finishline ? 1.0 : x / finishline)

"""
    momentum_retention(m, vbar, dt) -> Float64

`ψ_{δt,i} = exp(−v̄_i δt / λ)`, the fraction of the previous step's pace that
survives one step.

It is computed here and never stored: `ψ` is a discretisation quantity, and a
stored one would silently become a model constant the first time `δt` changed.
`λ → 0` gives `ψ = 0`, which is the memoryless baseline.
"""
@inline momentum_retention(m::ModelSpec, vbar::Float64, dt::Float64) =
    m.memory_length ≤ 0 ? 0.0 : exp(-vbar * dt / m.memory_length)

# The density and delaying-speed pass for the enriched law.
#
# One sweep, two products, as §3 insists: D_i answers "how crowded", and v_i^l
# answers "how slow are the ones in the way". Both read the same kernel over the
# same runners ahead, which is what keeps the two consistent — a runner who
# contributes to the crowding also contributes to the delay.
#
# `vfree` is needed before this runs, because the delaying weight contains
# (v_i^free − v_j)_+ : only runners SLOWER than i delay him.
#
# TWO LAWS, selected by the continuity parameters (2026-10-13).
#
#   ε = kernel_ramp = 0: the hard-edged kernel on [0, d] and the plain weighted
#   mean, the loop below exactly as every run before 2026-10-13 made it.
#   Neighbours are the runners AFTER i in sorted order, so a tie counts one way.
#
#   ε > 0: `_ramped_sweep!`. The kernel K_ε of `kernel` has support [−ε, d], so
#   the sweep also reads the runners up to ε behind, and every runner in a tie
#   counts the others with K_ε(0) = 1. Runners not yet released are skipped: the
#   start grid puts every wave's front row at x = 0, so without that a runner
#   who has just crossed the line would count the front rows of every wave still
#   waiting, and those, at speed 0, would set his delaying speed. Under ε = 0
#   they lie behind him and never count.
#
# THE FADE, W = delay_fade. Write δ_ij = (v_i^free − v_j)_+ for the deficit and
# w̃_ij = K(z_ij) e^{δ_ij/τ_v} δ_ij for the weight; w̃_ij = e^{v_i^free/τ_v} w_ij,
# with w_ij the weight the loops accumulate, so the weighted mean is unchanged.
# The law is
#
#     v_i^free − v_i^l = Σ_j w̃_ij δ_ij / max(Σ_j w̃_ij, W)
#                      = Σ_j w_ij δ_ij / max(Σ_j w_ij, W e^{−v_i^free/τ_v}),
#
# and W = 0 is the plain weighted mean, with v_i^l := v_i^free when no runner is
# slower. W carries the units of w̃, m/s: one runner at K = 1 and deficit δ
# weighs e^{δ/τ_v} δ. While Σ w̃ ≥ W nothing changes; below it the deficit is
# scaled by Σ w̃ / W instead of being held at the weighted mean.
#
# WHY W > 0 IS NEEDED FOR CONTINUITY (proved). Take W = 0, one slower runner j
# with w̃_ij > 0, and runners faster than i keeping D_i > 0. The weighted mean
# is then v_j for every positive weight, so as j leaves the support of K, its
# weight falls continuously to 0 while v_i^l stays at v_j, and then v_i^l jumps
# to v_i^free: v_i jumps by (1 − F(D_i))(v_i^free − v_j) > 0. A continuous K
# does not prevent it.
#
# WHY ε > 0 AND W > 0 GIVE IT (proved, for the on-course law at fixed t). Fix
# t, which fixes the released set. K_ε is C¹ with bounded derivative, and
# A(x) = ∫_x^{x+d} w is Lipschitz and bounded below by d·min w > 0, so D_i is a
# Lipschitz function of the positions; 1 − F(D) = βD/(1 + βD) has slope at most
# β. The free speed v_i^free is continuous in x_i and in the carried pace u_i:
# the slope table is piecewise linear, the uphill and downhill branches of the
# target agree at s = 0, the pacing profile is continuous in x_i (the clamped
# fraction x/L is), and the clamp at zero is continuous.
# So δ_ij = (v_i^free − v_j)_+ is continuous, and each w̃_ij, a product of
# continuous functions of (z_ij, δ_ij), is too. In the quotient the denominator
# is at least W > 0, so the deficit is continuous, and Lipschitz on bounded sets
# of speeds with a constant of order 1/W. Hence v_i = v_i^free −
# (1 − F(D_i))(v_i^free − v_i^l) is continuous in (x, u, v(t − δt)). What this
# does NOT cover is the switches of state outside this law: release, the start
# line, where a runner leaves the corral speed, and the finish line, past which
# his density is not computed.
function _density_pass!(ws::SimWorkspace, m::ModelSpec{Enriched},
                        x::Vector{Float64}, vlag::Vector{Float64},
                        finishline::Float64, window::Val{W} = Val(:vital_space),
                        t::Float64 = Inf) where {W}
    # A course of several laps has its own sweep, by position on the road; a
    # point-to-point course never reaches it, so every run on one is unchanged.
    ws.nlaps > 1 && return _loop_sweep!(ws, m, x, vlag, finishline, t, x === ws.x)
    N = ws.N
    order = ws.order
    xs = ws.xs
    vls = ws.vls
    evl = ws.evl
    vfree = ws.vfree
    d = kernel_reach(m)
    τv = m.speed_selectivity
    _resort!(order, xs, x)
    # e^{−v_j/τ_v}, the slowness factor of j's weight, once per runner rather than
    # once per pair: the same expression on the same input, so the same bits. Only
    # for runners that can be someone's neighbour, in [−ε, finishline + d), since
    # every window lies inside it; the others are never read.
    lowcut = -m.kernel_ramp
    highcut = finishline + d
    @inbounds for k in 1:N
        vls[k] = vlag[order[k]]
        evl[k] = lowcut ≤ xs[k] < highcut ? exp(-vls[k] / τv) : 0.0
    end

    fill!(ws.dens, 0.0)
    fill!(ws.rho, 0.0)
    fill!(ws.vG, 0.0)

    m.kernel_ramp > 0.0 && return _ramped_sweep!(ws, m, finishline, t)

    ℓ = m.kernel_decay
    fade = m.delay_fade
    Z = kernel_mass(m)                 # ℓ(1 − e^{−d/ℓ}), so a uniform field returns D₀
    geo = ws.geo

    maxD = 0.0
    n_empty = 0
    n_congested = 0
    n_oncourse = 0
    hi = 1
    @inbounds for k in 1:N
        xi = xs[k]
        (xi < 0.0 || xi ≥ finishline) && continue
        n_oncourse += 1
        hi < k && (hi = k)
        lim = xi + d
        while hi < N && xs[hi + 1] ≤ lim
            hi += 1
        end

        i = order[k]
        vfi = vfree[i]
        ksum = 0.0        # Σ K, for the density
        wsum = 0.0        # Σ w_ij, for the delaying speed
        wvsum = 0.0       # Σ w_ij v_j
        wdsum = 0.0       # Σ w_ij δ_ij, read only under the fade
        for j in (k + 1):hi
            z = xs[j] - xi
            Kz = exp(-z / ℓ)
            ksum += Kz
            vj = vls[j]
            slower = vfi - vj
            if slower > 0.0
                w = Kz * evl[j] * slower
                wsum += w
                wvsum += w * vj
                wdsum += w * slower
            end
        end

        A = table_area(geo, xi)
        D = A > 0 ? (d / (A * Z)) * ksum : 0.0
        ws.dens[i] = D
        D > maxD && (maxD = D)
        ksum == 0.0 && (n_empty += 1)
        # 1 − F(D) = βD/(1+βD): the weight shifted away from free running.
        ws.rho[i] = congestion_weight(m, D)
        ws.rho[i] > 0.5 && (n_congested += 1)
        # No slower runner ahead means nothing is delaying him, so the delaying
        # speed is his own free speed and the convex combination is a no-op.
        ws.vG[i] = fade > 0.0 ? vfi - wdsum / max(wsum, fade * exp(-vfi / τv)) :
                   (wsum > 0.0 ? wvsum / wsum : vfi)
    end
    return (maxD, n_empty, n_congested, n_oncourse)
end

# The sweep under ε = kernel_ramp > 0; see the notes above `_density_pass!`.
# Same products as the hard-edged loop, three differences: the window is
# (x_i − ε, x_i + d) rather than [x_i, x_i + d], the runner himself is skipped by
# index rather than by starting after him, and unreleased runners are skipped.
#
# The window is exact: K_ε vanishes at z ≤ −ε and at z ≥ d, so the runners it
# leaves out contribute zero. `lo` and `hi` only move forward, because x_i − ε
# and x_i + d increase with k; `lo` stops at k at the latest, since
# xs[k] = x_i > x_i − ε.
#
# The release check is made only while some runner is unreleased. Once the last
# wave has gone every runner passes it, so dropping it then changes nothing, for
# any state, and saves a load and a branch per pair for most of a race.
function _ramped_sweep!(ws::SimWorkspace, m::ModelSpec{Enriched},
                        finishline::Float64, t::Float64)
    N = ws.N
    order = ws.order
    xs = ws.xs
    vls = ws.vls
    evl = ws.evl
    rls = ws.rls
    vfree = ws.vfree
    rel = ws.release
    checkrel = false
    @inbounds for k in 1:N
        if rel[k] > t
            checkrel = true
            break
        end
    end
    if checkrel
        @inbounds for k in 1:N
            rls[k] = rel[order[k]]
        end
    end

    d = kernel_reach(m)
    ℓ = _kernel_decay(m)
    τv = m.speed_selectivity
    invε = 1 / m.kernel_ramp
    invf = _kernel_invtaper(m)
    ε = m.kernel_ramp
    fade = m.delay_fade
    Z = kernel_mass(m)
    geo = ws.geo

    maxD = 0.0
    n_empty = 0
    n_congested = 0
    n_oncourse = 0
    lo = 1
    hi = 1
    @inbounds for k in 1:N
        xi = xs[k]
        (xi < 0.0 || xi ≥ finishline) && continue
        n_oncourse += 1
        hi < k && (hi = k)
        lim = xi + d
        while hi < N && xs[hi + 1] < lim
            hi += 1
        end
        back = xi - ε
        while xs[lo] ≤ back
            lo += 1
        end

        i = order[k]
        vfi = vfree[i]
        ksum = 0.0        # Σ K_ε, for the density
        wsum = 0.0        # Σ w_ij
        wdsum = 0.0       # Σ w_ij δ_ij
        for j in lo:hi
            (j == k || (checkrel && rls[j] > t)) && continue
            z = xs[j] - xi
            Kz = _kernel_ramped(z, d, ℓ, invε, invf)
            ksum += Kz
            slower = vfi - vls[j]
            if slower > 0.0
                w = Kz * evl[j] * slower
                wsum += w
                wdsum += w * slower
            end
        end

        A = table_area(geo, xi)
        D = A > 0 ? (d / (A * Z)) * ksum : 0.0
        ws.dens[i] = D
        D > maxD && (maxD = D)
        ksum == 0.0 && (n_empty += 1)
        ws.rho[i] = congestion_weight(m, D)
        ws.rho[i] > 0.5 && (n_congested += 1)
        den = max(wsum, fade * exp(-vfi / τv))
        ws.vG[i] = den > 0.0 ? vfi - wdsum / den : vfi
    end
    return (maxD, n_empty, n_congested, n_oncourse)
end

# --------------------------------------------------------------------------
# Courses of several laps (§9 of the follow-up paper)
# --------------------------------------------------------------------------
#
# On a loop of length L the density reads the SIGNED WRAPPED OFFSET
#
#     z_L(a, b) = ((a − b + L/2) mod L) − L/2,
#
# the offset of a from b along the loop, positive ahead, so a runner on one lap
# who closes on a runner of another lap at the same place counts him exactly as he
# would a runner of his own lap. Each runner is placed by its ROAD COORDINATE:
# - on the course, 0 ≤ x̃ < the race distance: its position on the lap, x̃ mod L;
# - behind the line, x̃ < 0: x̃ itself. The start area joins the course at the line
#   (the authors' convention of 2026-11-12), so a runner there is a neighbour
#   only of runners just past the line, as on a point-to-point course, and never of
#   runners at the end of the lap, who reach the line along the course itself;
# - finished, x̃ ≥ the race distance: +Inf. A finisher leaves the road at the line
#   and is nobody's neighbour, where on a point-to-point course he runs on past it.
#
# THE WINDOW IS EXACT. The law is the continuous one (kernel_ramp = ε > 0, checked
# when the workspace is built), so K_ε vanishes outside (−ε, d). With the road
# coordinates sorted, the neighbours of a runner on the course at p are
#   (i)   the unwrapped window, the contiguous indices with p − ε < p_j < p + d,
#         which holds the runners on the course behind and ahead of him and, when
#         p < ε, those behind the line within ε;
#   (ii)  when p < ε, the wrapped tail: runners on the course with p_j − L > p − ε,
#         about to reach the line from the end of the lap;
#   (iii) when p > L − d, the wrapped head: runners on the course with p_j + L < p + d,
#         just past the line.
# Each is at its offset z_L: p_j − p, p_j − L − p and p_j + L − p. The three sets are
# disjoint because ε + d < L/2 (checked with the model): (ii) holds p_j > L − ε,
# (iii) p_j < d, and (i) p − ε < p_j < p + d. `lo` and `hi` of (i) only move forward
# as p increases, as in the ramped sweep, and `lo` stops at k at the latest.
#
# Away from the line, (ii) and (iii) are empty and (i) is the ramped sweep's window
# in the same ascending order, so the products are the same bits; test/loops.jl
# checks it on a field that never reaches the line.
#
# THE DIAGNOSTICS, at stage 1 of each step only (`probe`): the kernel mass from
# runners on the other lap against the whole, the flag χ_ij of §9; and, wherever a
# runner's window holds runners of both laps, the test of Proposition 3. See
# `loop_diagnostics`.

const _LOOP_KAPPAS = (0.3, 0.5, 0.7)
const _LOOPDIAG_LEN = 4 + 4 * 2 * length(_LOOP_KAPPAS)

@inline function _road_coordinate(x̃::Float64, L::Float64, finishline::Float64)
    x̃ < 0.0 && return x̃
    x̃ ≥ finishline && return Inf
    return mod(x̃, L)
end

# The lap (0-based) of a runner at distance x̃ ≥ 0 with road coordinate p, from the
# same remainder, so the two never disagree at a lap line; x̃ − p is a multiple of L
# up to rounding far below L/2. Behind the line, lap 0.
@inline _road_lap(x̃::Float64, p::Float64, L::Float64) = x̃ < 0.0 ? 0 : round(Int, (x̃ - p) / L)

# Insertion sort of `keys` with `order` alongside, as `_resort!`, for keys already
# laid out in the order of `order`. Stable; O(N + inversions).
@inline function _resort_keys!(order::Vector{Int}, keys::Vector{Float64})
    n = length(order)
    @inbounds for k in 2:n
        key = keys[k]
        ok = order[k]
        j = k - 1
        while j ≥ 1 && keys[j] > key
            keys[j + 1] = keys[j]
            order[j + 1] = order[j]
            j -= 1
        end
        keys[j + 1] = key
        order[j + 1] = ok
    end
    return nothing
end

# The loop order at the start of a run, where the field is laid out by wave and row
# and is genuinely unsorted, as `simulate` builds `order` once with `sortperm!`.
function _init_loop_order!(ws::SimWorkspace, finishline::Float64)
    L = ws.lap_length
    @inbounds for i in 1:ws.N
        ws.ps[i] = _road_coordinate(ws.x[i], L, finishline)
    end
    sortperm!(ws.porder, ws.ps)
    fill!(ws.loopdiag, 0.0)
    return nothing
end

# One neighbour's products: its kernel weight, and its weight and weighted deficit
# in the delaying speed, zero unless it is slower. Adding the zeros changes no bit,
# since every sum here is of non-negative terms.
@inline function _loop_pair(z::Float64, vfi::Float64, vj::Float64, evj::Float64,
                            d::Float64, ℓ::Float64, invε::Float64, invf::Float64)
    Kz = _kernel_ramped(z, d, ℓ, invε, invf)
    slower = vfi - vj
    if slower > 0.0
        w = Kz * evj * slower
        return Kz, w, w * slower
    end
    return Kz, 0.0, 0.0
end

function _loop_sweep!(ws::SimWorkspace, m::ModelSpec{Enriched}, x::Vector{Float64},
                      vlag::Vector{Float64}, finishline::Float64, t::Float64, probe::Bool)
    N = ws.N
    L = ws.lap_length
    porder = ws.porder
    ps = ws.ps
    plap = ws.plap
    vls = ws.vls
    evl = ws.evl
    rls = ws.rls
    vfree = ws.vfree
    rel = ws.release
    d = kernel_reach(m)
    ℓ = _kernel_decay(m)
    τv = m.speed_selectivity
    ε = m.kernel_ramp
    invε = 1 / ε
    invf = _kernel_invtaper(m)
    fade = m.delay_fade
    Z = kernel_mass(m)
    geo = ws.geo
    diag = ws.loopdiag

    @inbounds for k in 1:N
        ps[k] = _road_coordinate(x[porder[k]], L, finishline)
    end
    _resort_keys!(porder, ps)
    k1 = searchsortedfirst(ps, 0.0)          # the first runner on the course
    k2 = searchsortedfirst(ps, Inf) - 1      # the last; finishers sort to the end

    checkrel = false
    @inbounds for k in 1:N
        if rel[k] > t
            checkrel = true
            break
        end
    end
    @inbounds for k in 1:N
        i = porder[k]
        vls[k] = vlag[i]
        evl[k] = (k ≤ k2 && ps[k] > -ε) ? exp(-vls[k] / τv) : 0.0
        plap[k] = k ≤ k2 ? _road_lap(x[i], ps[k], L) : -1
        checkrel && (rls[k] = rel[i])
    end

    fill!(ws.dens, 0.0)
    fill!(ws.rho, 0.0)
    fill!(ws.vG, 0.0)

    maxD = 0.0
    n_empty = 0
    n_congested = 0
    n_oncourse = 0
    lo = 1
    hi = k1
    @inbounds for k in k1:k2
        pk = ps[k]
        n_oncourse += 1
        hi < k && (hi = k)
        lim = pk + d
        while hi < k2 && ps[hi + 1] < lim
            hi += 1
        end
        back = pk - ε
        while ps[lo] ≤ back
            lo += 1
        end

        i = porder[k]
        vfi = vfree[i]
        lapk = plap[k]
        ksum = 0.0        # Σ K_ε, for the density
        wsum = 0.0        # Σ w_ij
        wdsum = 0.0       # Σ w_ij δ_ij
        kx = 0.0          # Σ K_ε over runners on another lap (probe)
        nsame = 0         # neighbours on the same lap (probe)
        nx = 0            # and on another (probe)

        # (ii) the wrapped tail, in ascending order
        if pk < ε
            jt = k2
            tailback = back + L
            while jt ≥ k1 && ps[jt] > tailback
                jt -= 1
            end
            for j in (jt + 1):k2
                (checkrel && rls[j] > t) && continue
                Kz, w, wd = _loop_pair(ps[j] - L - pk, vfi, vls[j], evl[j], d, ℓ, invε, invf)
                ksum += Kz; wsum += w; wdsum += wd
                if probe
                    plap[j] == lapk ? (nsame += 1) : (nx += 1; kx += Kz)
                end
            end
        end
        # (i) the unwrapped window
        for j in lo:hi
            (j == k || (checkrel && rls[j] > t)) && continue
            Kz, w, wd = _loop_pair(ps[j] - pk, vfi, vls[j], evl[j], d, ℓ, invε, invf)
            ksum += Kz; wsum += w; wdsum += wd
            if probe
                plap[j] == lapk ? (nsame += 1) : (nx += 1; kx += Kz)
            end
        end
        # (iii) the wrapped head
        if pk > L - d
            headlim = lim - L
            j = k1
            while j ≤ k2 && ps[j] < headlim
                if !(checkrel && rls[j] > t)
                    Kz, w, wd = _loop_pair(ps[j] + L - pk, vfi, vls[j], evl[j], d, ℓ, invε, invf)
                    ksum += Kz; wsum += w; wdsum += wd
                    if probe
                        plap[j] == lapk ? (nsame += 1) : (nx += 1; kx += Kz)
                    end
                end
                j += 1
            end
        end

        A = table_area(geo, x[i])
        D = A > 0 ? (d / (A * Z)) * ksum : 0.0
        ws.dens[i] = D
        D > maxD && (maxD = D)
        ksum == 0.0 && (n_empty += 1)
        ws.rho[i] = congestion_weight(m, D)
        ws.rho[i] > 0.5 && (n_congested += 1)
        den = max(wsum, fade * exp(-vfi / τv))
        ws.vG[i] = den > 0.0 ? vfi - wdsum / den : vfi

        if probe
            diag[1] += ksum
            diag[2] += kx
            diag[4] += 1.0
            if nx > 0
                diag[3] += 1.0
                ks = ksum - kx
                g = lapk == 0 ? 1 : 2
                for c in eachindex(_LOOP_KAPPAS)
                    κ = _LOOP_KAPPAS[c]
                    κX = g == 1 ? κ : 1.0 - κ
                    pred = nsame < κX * (nsame + nx)
                    meas = ks < κX * ksum
                    o = pred ? (meas ? 1 : 2) : (meas ? 3 : 4)
                    diag[4 + ((c - 1) * 2 + (g - 1)) * 4 + o] += 1.0
                end
            end
        end
    end
    return (maxD, n_empty, n_congested, n_oncourse)
end

"""
    loop_diagnostics(ws) -> NamedTuple

What the loop sweep accumulated over the last run made with the workspace `ws`, on a
course of several laps, at stage 1 of every step: one entry per runner on the course
per step.

- `crosslap_share` : the kernel mass from runners on another lap over the whole,
  `Σ K χ / Σ K`, with χ_ij the cross-lap flag of §9: the share of the crowding that
  lapping causes.
- `n_eval`, `n_mixed` : the runner-evaluations, and those whose window held runners of
  both laps.
- `prop3[o, g, c]` : the test of Proposition 3 over the mixed evaluations, for the lane
  width fraction `kappas[c]` of group A (lap 1; group B, lap 2, gets the rest), group
  `g` (1 = A, 2 = B), and outcome `o` of (predicted, measured): 1 = (true, true),
  2 = (true, false), 3 = (false, true), 4 = (false, false). "Predicted" is the
  proposition's condition, `n_X < κ_X (n_A + n_B)` on the counts of the runner's
  window; "measured" is the kernel's, `Σ_{same lap} K < κ_X Σ K`: that a lane of width
  fraction κ_X, holding his own lap's runners only, lowers his density.
"""
function loop_diagnostics(ws::SimWorkspace)
    d = ws.loopdiag
    return (crosslap_share = d[1] > 0 ? d[2] / d[1] : 0.0, n_eval = round(Int, d[4]),
            n_mixed = round(Int, d[3]), kappas = _LOOP_KAPPAS,
            prop3 = reshape(d[5:end], 4, 2, length(_LOOP_KAPPAS)))
end

# The carried pace a run starts from. Under the line start it is each runner's
# start speed, min(v̄ᵢ(1 + δᵢ), v̄₀ʷ), the value `_speeds!` holds it at until the
# runner crosses: a front-row runner, standing at x = 0 and released at the gun,
# crosses in the first step, before any step has stored that value, and would
# otherwise carry the 0 of a new workspace past the line. It is the target behind
# the line, profile at f = 0 and slope 0, by the same expression, so the two agree
# bit for bit. Otherwise the pace starts at 0, as every run before 2026-10-14 did.
_init_pace!(ws::SimWorkspace, m::ModelSpec, pop::Population, start::StartAssignment) = nothing

function _init_pace!(ws::SimWorkspace, m::ModelSpec{Enriched}, pop::Population,
                     start::StartAssignment)
    m.pace_from_line || return nothing
    @inbounds for i in 1:ws.N
        ws.u[i] = min(_pace_factor(pop, i, 0.0) * _target_speed(pop, i, 0.0),
                      start.max_start_speed[i])
    end
    return nothing
end

function _speeds!(v::Vector{Float64}, ws::SimWorkspace, m::ModelSpec{Enriched},
                  pop::Population, start::StartAssignment,
                  t::Float64, x::Vector{Float64}, vlag::Vector{Float64},
                  finishline::Float64, freeze::Float64, density::Bool,
                  window::Val)
    geo = ws.geo
    rel = ws.release
    wms = start.max_start_speed
    u = ws.u
    unew = ws.unew
    vfree = ws.vfree
    dt = ws.dt

    # Free speed first, for every runner, because the delaying weights below need
    # it: only runners slower than i's free speed delay him.
    fromline = m.pace_from_line
    @inbounds for i in 1:ws.N
        xi = x[i]
        s = (xi < 0.0 || xi ≥ finishline) ? 0.0 : table_slope(geo, xi)
        target = _pace_factor(pop, i, _race_fraction(xi, finishline)) * _target_speed(pop, i, s)
        if fromline && xi ≤ 0.0
            # Until the runner crosses the line, the original's start speed
            # min(v̄ᵢ, v̄₀ʷ), its eq. (3), with the runner's own speed at the line
            # v̄ᵢ(1 + δᵢ): the target at s = 0 and f = 0. Holding u at it makes the
            # runner cross with it, and the momentum law below takes over from there.
            # `≤`, not `<`: every wave's front row stands at x = 0, and a crossing is
            # recorded only once a runner is past it, x > 0.
            un = min(target, wms[i])
        else
            ψ = momentum_retention(m, pop.baseline_speed[i], dt)
            un = target + ψ * (u[i] - target)
            un < 0.0 && (un = 0.0)          # a slope steep enough to reverse a runner is not modelled
        end
        unew[i] = un
        vfree[i] = un
    end

    stats = density ? _density_pass!(ws, m, x, vlag, finishline, window, t) : (0.0, 0, 0, 0)
    rho = ws.rho
    vG = ws.vG

    @inbounds for i in 1:ws.N
        xi = x[i]
        if t < rel[i] || xi ≥ freeze
            v[i] = 0.0
        elseif xi < 0.0
            v[i] = min(vfree[i], wms[i])
        elseif density
            ρ = rho[i]
            v[i] = ρ == 0.0 ? vfree[i] : (1.0 - ρ) * vfree[i] + ρ * vG[i]
        else
            v[i] = vfree[i]
        end
    end
    return stats
end

"""
    advance_state!(ws, m, pop, x, v, h, finishline)

Carry the momentum state, the pace `u`, across one completed step.

It is step-level, not stage-level: `_speeds!` runs twice per Heun step and must
not advance it, or the momentum would relax twice per step. This is called once,
after the corrector. The energy budget it also advanced until 2026-11-03 was
removed with fatigue.
"""
function advance_state!(ws::SimWorkspace, m::ModelSpec{Enriched}, pop::Population,
                        x::Vector{Float64}, v::Vector{Float64}, h::Float64,
                        finishline::Float64)
    copyto!(ws.u, ws.unew)
    return nothing
end

# `Baseline` carries no state between steps: its speed is a function of the
# current position alone. The integrator calls this unconditionally so that the
# hot loop has no branch on the model kind.
@inline advance_state!(::SimWorkspace, ::ModelSpec{Baseline}, ::Population,
                       ::Vector{Float64}, ::Vector{Float64}, ::Float64, ::Float64) = nothing
