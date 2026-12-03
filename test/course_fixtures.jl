# Tests for the three reconstructed course fixtures of `src/course_fixtures.jl`.
#
# Self-contained: assumes `using UrbanRaceWaves` and `using Test` are already loaded.
#
# These assert the *documented qualitative features* of each design — the ones
# stated in the prose of §3.2–§3.4 of the published paper, plus the few the
# figures fix that the prose omits. They deliberately do not assert anything at
# a precision the sources cannot support: the geometry is reconstructed from
# plotted curves and is an approximation.

@testset "course fixtures" begin

# Grid used throughout. 1 m spacing on a 10 km course; the profiles are cubic
# splines with knots at 10 m (São Silvestre) or 100 m (variable), so 1 m samples
# resolve every feature. Tolerances below that depend on off-knot sampling are
# stated where they are used.
GRID = 0.0:1.0:10_000.0

@testset "variable_course (design 2, §3.2 / Fig. 5)" begin
    c = variable_course()
    @test racedistance(c) ≈ 10_000.0
    @test c.nlaps == 1

    w = [width(c, x) for x in GRID]
    s = [slope(c, x) for x in GRID]
    e = [elevation(c, x) for x in GRID]

    # --- prose: "the width varies from 2 to 11 meters" --------------------
    # Enforced by construction (affine remap of the digitised profile), so the
    # only slack needed is off-knot sampling of the normalising grid: 1e-5 m.
    @test minimum(w) ≈ 2.0 atol = 1e-5
    @test maximum(w) ≈ 11.0 atol = 1e-5
    @test all(2.0 - 1e-5 .≤ w .≤ 11.0 + 1e-5)

    # --- prose: "very narrow ... around 4000 m after the starting line" ---
    x_pinch = GRID[argmin(w)]
    @test 3_900.0 ≤ x_pinch ≤ 4_100.0
    @test width(c, x_pinch) ≈ 2.0 atol = 1e-5
    # the pinch is a genuine bottleneck relative to the flat reference course
    @test vital_area(c, x_pinch, 5.0) < vital_area(flat_course(), x_pinch, 5.0)

    # --- prose: "slopes taking values from -4% to 4%" ---------------------
    @test maximum(abs, s) ≤ 0.04 + 1e-8
    @test maximum(s) ≈ 0.04 atol = 1e-6      # the +4 % bound is attained
    @test minimum(s) ≈ -0.0337 atol = 1e-3   # the -4 % bound is not

    # --- figure, not prose: the pinch is NOT the point of maximum slope ---
    # In Fig. 5 the width minimum sits within ~70 m of the elevation crest.
    # "A zone of maximum slope (around 4000 m)" names the climb that ends
    # there, x ∈ [3000, 4100]: that climb contains the course maximum.
    x_steep = GRID[argmax(s)]
    @test 3_000.0 ≤ x_steep ≤ 4_100.0
    @test x_steep < x_pinch                       # the climb precedes the pinch
    @test abs(slope(c, x_pinch)) < 0.015          # near-crest, not near-maximum
    @test maximum(slope(c, x) for x in 3_000.0:1.0:4_100.0) ≈ maximum(s) atol = 1e-9

    # --- elevation is referenced to the start line ------------------------
    @test elevation(c, 0.0) ≈ 0.0 atol = 1e-12
    @test minimum(e) ≈ -11.39 atol = 0.05
    @test maximum(e) ≈ 15.37 atol = 0.05

    @testset "figure/prose inconsistency is exposed, not hidden" begin
        # The raw digitisation of Fig. 5 exceeds the +4 % the prose claims. If
        # this ever stops being true, the finding recorded in the docstring
        # is wrong and must be revisited.
        raw = variable_course("variable-raw"; slope_limit = nothing)
        sraw = [slope(raw, x) for x in GRID]
        @test maximum(sraw) > 0.05
        @test minimum(sraw) < -0.044
        # default scaling is exactly the ratio of the two bounds
        @test maximum(s) / maximum(sraw) ≈ 0.04 / maximum(sraw) rtol = 1e-6
    end

    @testset "hard-coded normalisation constants still match the data" begin
        # The three constants are measurements of this file's own control
        # points on a 0.05 m grid. Recomputing them on the 1 m grid reproduces
        # them to ~1e-6 relative; a larger discrepancy means the arrays were
        # edited without re-measuring.
        raw = variable_course("variable-raw"; slope_limit = nothing)
        @test maximum(abs(slope(raw, x)) for x in GRID) ≈
              UrbanRaceWaves._VARIABLE_RAW_MAX_SLOPE rtol = 1e-5
        # Reconstruct the raw width spline the extrema constants describe by
        # undoing the affine remap that `variable_course` applies.
        b = 9.0 / (UrbanRaceWaves._VARIABLE_RAW_WIDTH_MAX - UrbanRaceWaves._VARIABLE_RAW_WIDTH_MIN)
        a = 2.0 - b * UrbanRaceWaves._VARIABLE_RAW_WIDTH_MIN
        @test minimum((width(raw, x) - a) / b for x in GRID) ≈
              UrbanRaceWaves._VARIABLE_RAW_WIDTH_MIN rtol = 1e-5
        @test maximum((width(raw, x) - a) / b for x in GRID) ≈
              UrbanRaceWaves._VARIABLE_RAW_WIDTH_MAX rtol = 1e-5
        @test length(UrbanRaceWaves._VARIABLE_WIDTH_RAW) ==
              length(UrbanRaceWaves._VARIABLE_ELEV_RAW) ==
              length(UrbanRaceWaves._VARIABLE_X) == 101
    end

    @testset "validation" begin
        @test_throws ArgumentError variable_course(; slope_limit = 0.0)
        @test_throws ArgumentError variable_course(; slope_limit = -0.04)
    end
end

@testset "silvestre_course (design 3, §3.3 / Fig. 7)" begin
    c = silvestre_course()
    @test racedistance(c) ≈ 10_000.0
    @test c.nlaps == 1

    w = [width(c, x) for x in GRID]
    s = [slope(c, x) for x in GRID]
    e = [elevation(c, x) for x in GRID]

    # --- prose: "starts with a 16 meter wide course" ----------------------
    @test width(c, 0.0) ≈ 16.0 atol = 1e-9

    # --- prose: "with a steep descent" ------------------------------------
    @test (elevation(c, 1_000.0) - elevation(c, 0.0)) / 1_000.0 ≈ -0.0196 atol = 1e-3
    @test all(slope(c, x) < -0.015 for x in 100.0:1.0:900.0)

    # --- prose: "after 1000 m this width already decreased to 6 m" --------
    @test width(c, 1_000.0) ≈ 6.0 atol = 1e-9
    @test width(c, 800.0) ≈ 6.0 atol = 1e-9   # the 6 m plateau, not a crossing

    # --- prose: "a long part of the course with zero slope" ---------------
    @test maximum(abs(slope(c, x)) for x in 1_200.0:1.0:6_300.0) < 1e-9
    @test elevation(c, 4_000.0) ≈ -20.0 atol = 1e-6

    # --- prose: "on the final 3500 m, a first part with a steep ascent and
    #             a final part with a steep descent until the finish line" --
    @test all(slope(c, x) > 0.03 for x in 6_700.0:1.0:8_300.0)
    @test all(slope(c, x) < -0.03 for x in 8_700.0:1.0:9_900.0)
    x_summit = GRID[argmax(e)]
    @test 8_400.0 ≤ x_summit ≤ 8_600.0
    @test maximum(e) ≈ 48.72 atol = 0.05
    # The foot of the climb is a rounded corner of half-width 100 m, so the
    # design elevation -20 m holds outside [6400, 6600]; at the breakpoint
    # itself the rounding lifts it by exactly 0.1875·Δm·r = 0.65625 m.
    @test elevation(c, 6_400.0) ≈ -20.0 atol = 1e-6
    @test elevation(c, 6_500.0) ≈ -19.34375 atol = 1e-3
    # `wrap` maps x̃ = L back to 0, so the finish is probed from just inside it
    @test elevation(c, prevfloat(10_000.0)) ≈ 0.0 atol = 1e-9

    # --- ranges. The sub-millimetre / sub-ppm excursions past the design
    #     values 6, 16 and ±3.5 % are cubic-spline overshoot at the ends of
    #     the transition ramps, measured at 2 mm and 5e-7 respectively.
    @test minimum(w) ≈ 6.0 atol = 5e-3
    @test maximum(w) ≈ 16.0 atol = 5e-3
    @test maximum(s) ≈ 0.035 atol = 1e-5
    @test minimum(s) ≈ -1 / 30 atol = 1e-5

    # --- figure-only features, recorded so they are not lost --------------
    @test width(c, 5_000.0) ≈ 8.0 atol = 1e-9    # flat section is 8 m, not 6
    @test width(c, 9_000.0) ≈ 16.0 atol = 1e-9   # widens again before the climb
    @test width(c, 380.0) ≈ 11.0 atol = 1e-9     # the 11 m plateau
end

@testset "inverted_silvestre_course (design 4, §3.4 / Fig. 8)" begin
    orig = silvestre_course()
    inv = inverted_silvestre_course()
    L = racedistance(orig)
    @test racedistance(inv) ≈ L
    @test inv.nlaps == 1

    # --- the defining property: an exact mirror of the original -----------
    # Exact (to round-off), not merely accurate: reflection commutes with
    # natural cubic spline interpolation, and the reflected knots coincide with
    # the original ones because the grid is uniform.
    # The grid excludes both endpoints: `wrap` sends x̃ = L back to 0, so
    # `slope(orig, L - 0)` is the slope at the *start* of the original, and the
    # mirror identity is a statement about the open interval (0, L).
    g = 1.0:1.0:9_999.0
    @test maximum(abs(elevation(inv, x) - elevation(orig, L - x)) for x in g) < 1e-10
    @test maximum(abs(width(inv, x) - width(orig, L - x)) for x in g) < 1e-10
    @test maximum(abs(slope(inv, x) + slope(orig, L - x)) for x in g) < 1e-12

    # --- §3.4: "starting and ending the race ascending instead of descending"
    @test slope(inv, 100.0) > 0.015
    @test slope(inv, 9_900.0) > 0.015
    @test elevation(inv, 0.0) ≈ 0.0 atol = 1e-9
    @test elevation(inv, prevfloat(L)) ≈ 0.0 atol = 1e-9

    # reversed landmarks: summit of the original at ~8500 m appears at ~1500 m
    e = [elevation(inv, x) for x in g]
    @test 1_400.0 ≤ g[argmax(e)] ≤ 1_600.0
    @test maximum(e) ≈ 48.72 atol = 0.05
    # start width is the original's finish width, and vice versa
    @test width(inv, 0.0) ≈ width(orig, L) atol = 1e-9
    @test width(inv, prevfloat(L)) ≈ 16.0 atol = 1e-9
    # total climb and descent are exchanged relative to the original. `g` is
    # symmetric under x ↦ L - x, so the two Riemann sums agree term by term.
    climb(c) = sum(max(slope(c, x), 0.0) for x in g)
    drop(c) = sum(min(slope(c, x), 0.0) for x in g)
    @test climb(inv) ≈ -drop(orig) rtol = 1e-9
    @test drop(inv) ≈ -climb(orig) rtol = 1e-9
end

@testset "all three fixtures are 10 km point-to-point" begin
    for c in (variable_course(), silvestre_course(), inverted_silvestre_course())
        @test c.nlaps == 1
        @test c.lap_length ≈ 10_000.0
        @test racedistance(c) ≈ 10_000.0
        # width is strictly positive everywhere it is evaluated: it divides the
        # density, so a spline dipping to zero between knots would be fatal
        @test all(width(c, x) > 0 for x in 0.0:1.0:10_000.0)
    end
end

end # @testset "course fixtures"
