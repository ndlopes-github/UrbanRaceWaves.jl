# Figures (src/visualize.jl). Assumes `using UrbanRaceWaves, Test` are already loaded.
#
# What these tests do and do not check: they are structural. They assert that
# each function returns a `Figure`, that the `Figure` renders to a non-trivial
# PNG, and that the arithmetic the annotations rest on is right. They
# deliberately assert nothing about pixels — a pixel test would fail on every
# Makie release without indicating a fault. A figure that is laid out badly but
# renders will pass these; that check is the eye, not the suite.

using Random

@testset "visualisation" begin

# `Figure` and `save` are Makie's, and the test environment does not depend on
# Makie directly; they are reached through the package, which does.
Figure = UrbanRaceWaves.Figure
save   = UrbanRaceWaves.save

course = flat_course()
pop    = sample_population(Xoshiro(4), 400)
wc     = WaveConfig(3, [0.3, 0.7], [120.0, 180.0])
start  = assign_start(Xoshiro(4), pop, wc, course)

@testset "each function returns a Figure" begin
    @test plot_course(course) isa Figure
    @test plot_start(course, pop, start) isa Figure
    @test plot_speed_distribution(pop) isa Figure
end

@testset "figures render to a non-empty PNG" begin
    dir = mktempdir(tempdir())
    for (name, fig) in ("course" => plot_course(course),
                        "start"  => plot_start(course, pop, start),
                        "speed"  => plot_speed_distribution(pop))
        path = joinpath(dir, name * ".png")
        @test !isfile(path)             # nothing is written until the caller asks
        save(path, fig)
        @test isfile(path)
        # 1 kB is a floor, not a target: a blank canvas compresses to a few
        # hundred bytes, so this catches a figure that rendered to nothing.
        @test filesize(path) > 1_000
    end
end

@testset "geometries and configurations that could break the drawing" begin
    # constant elevation: the elevation axis would otherwise be degenerate
    @test plot_course(flat_course()) isa Figure
    # multi-lap: one lap is drawn, and the last sample must not wrap to the start
    @test plot_course(flat_course("loop"; length_m = 2_500.0, nlaps = 4)) isa Figure
    # a real profile, exercising the climb and narrowest-point annotations
    x  = collect(range(0, 8_000; length = 41))
    c2 = Course("hilly", x, @.(30 * sin(2π * x / 8_000)),
                @.(9 - 4 * exp(-((x - 4_000) / 900)^2)))
    @test plot_course(c2) isa Figure
    # single wave, and more waves than the categorical palette holds
    @test plot_start(course, pop, assign_start(Xoshiro(1), pop, WaveConfig(1), course)) isa Figure
    wc8 = WaveConfig(8, collect(0.1:0.1:0.7), fill(60.0, 7))
    @test plot_start(course, pop, assign_start(Xoshiro(1), pop, wc8, course)) isa Figure
    # a wave nobody was assigned to: its panel must still be drawn
    empty_mid = StartAssignment([1, 3, 3], [0.0, 0.0, -0.5], [0.0, 60.0, 60.4], fill(2.5, 3))
    @test plot_start(course, sample_population(Xoshiro(5), 3), empty_mid) isa Figure
end

@testset "figure_kwargs reaches the Figure and overrides the default" begin
    @test size(plot_course(course; figure_kwargs = (size = (400, 300),)).scene) == (400, 300)
    fig = plot_start(course, pop, start; figure_kwargs = (size = (500, 400),))
    @test fig.scene.viewport[].widths == [500, 400]
    @test size(plot_speed_distribution(pop; figure_kwargs = (size = (640, 480),)).scene) == (640, 480)
end

@testset "arguments are validated" begin
    @test_throws ArgumentError plot_course(course; npoints = 1)
    @test_throws ArgumentError plot_speed_distribution(pop; distance_m = 0.0)
    @test_throws ArgumentError plot_speed_distribution(pop; bins = 0)
    @test_throws ArgumentError plot_speed_distribution(pop; bin_edge = :nonsense)
    # a population and a start assignment of different sizes cannot belong together
    @test_throws ArgumentError plot_start(course, sample_population(Xoshiro(6), 399), start)
end

@testset "wave colours are fixed and distinct" begin
    for K in 1:8
        cols = UrbanRaceWaves.wave_palette(K)
        @test length(cols) == K
        @test length(unique(cols)) == K          # no two waves share a colour
    end
    # colour follows the wave, not its rank in the current configuration: adding
    # a wave must not repaint the waves already there
    @test UrbanRaceWaves.wave_palette(3) == UrbanRaceWaves.wave_palette(6)[1:3]
    @test_throws ArgumentError UrbanRaceWaves.wave_palette(0)
end

@testset "annotation arithmetic" begin
    @test UrbanRaceWaves._clock(0) == "0:00"
    @test UrbanRaceWaves._clock(59.4) == "0:59"
    @test UrbanRaceWaves._clock(185) == "3:05"
    @test UrbanRaceWaves._clock(3_600) == "60:00"

    # limits always bracket the data and never collapse to a point
    lo, hi = UrbanRaceWaves._padded_limits(0.0, 0.0)
    @test lo < 0 < hi
    @test hi - lo ≥ 2.0
    lo, hi = UrbanRaceWaves._padded_limits(-10.0, 40.0)
    @test lo < -10.0 && hi > 40.0

    # km ticks start at the start line and stop at or before the finish
    for len in (1.0, 5.0, 10.0, 42.195)
        t = UrbanRaceWaves._km_ticks(len)
        @test first(t) == 0.0
        @test last(t) ≤ len + 1e-12
        @test length(t) ≥ 3
    end
end

end # visualisation
