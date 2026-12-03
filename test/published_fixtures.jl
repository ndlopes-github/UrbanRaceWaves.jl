# Acceptance fixture: the published Tables 2-9 (task G1).
#
# Assumes `using UrbanRaceWaves, Test, CSV, DataFrames` is already in scope.
#
# These tests guard a *transcription*, not a computation: they exist so that a
# silent edit to `data/published_tables/table{2..9}.csv` — the ground
# truth every `Baseline` result is measured against — cannot pass unnoticed.
# Every asserted number is quoted with the page, table and row it was read from,
# so a human can re-verify it against `papers/s13362-023-00136-3-1.pdf` without
# trusting this file.

@testset "published fixtures" begin

    fixdir = joinpath(@__DIR__, "..", "data", "published_tables")

    "Read table `n` and return (records, published rows grouped by `row`)."
    function load(n)
        df = CSV.read(joinpath(fixdir, "table$n.csv"), DataFrame)
        return df, groupby(df, :row)
    end

    # published rows and wave counts, counted off pages 11-16 of the PDF
    counts = Dict(2 => (18, 2), 3 => (18, 2), 4 => (12, 3), 5 => (12, 3),
                  6 => (12, 3), 7 => (12, 3), 8 => (8, 3), 9 => (8, 4))
    courses = Dict(2 => "flat", 3 => "flat", 4 => "flat", 5 => "flat",
                   6 => "variable", 7 => "variable",
                   8 => "silvestre", 9 => "inverted_silvestre")

    @testset "schema, row counts and invariants, table $n" for n in 2:9
        df, rows = load(n)
        nrows, nwaves = counts[n]

        @test names(df) == ["table", "course", "gap_s", "wave", "mixture",
                            "wdt_s", "tlpr_s", "total_time_s", "metric", "row"]
        @test all(==(n), df.table)
        @test all(==(courses[n]), df.course)

        # row count matches what was counted in the PDF
        @test length(rows) == nrows
        @test nrow(df) == nrows * nwaves
        @test sort(unique(df.row)) == collect(1:nrows)

        # every metric is positive; so is every other score
        @test all(>(0), df.metric)
        @test all(>(0), df.tlpr_s)
        @test all(>(0), df.total_time_s)

        for g in rows
            @test g.wave == collect(1:nwaves)          # waves in order, none missing
            @test allequal(g.gap_s) && allequal(g.tlpr_s) &&
                  allequal(g.total_time_s) && allequal(g.metric)
            @test g.wdt_s[1] == 0                      # wave 1 always starts at t = 0
            @test issorted(g.wdt_s)                    # later waves leave later
            @test all(≥(0), g.wdt_s)

            mix = [parse.(Int, split(m, ';')) for m in g.mixture]
            @test all(v -> length(v) == nwaves, mix)   # square mixture grid
            @test all(v -> all(≥(0), v), mix)
            @test sum(sum, mix) == 10_000              # N = 10,000 in every scenario (§3)
            # ability-group totals are a property of the field, not of the wave
            # split, so they must not change between rows of the same table
            first_rows = [parse.(Int, split(m, ';')) for m in rows[1].mixture]
            for gr in 1:nwaves
                @test sum(mix[w][gr] for w in 1:nwaves) ==
                      sum(first_rows[gr][w] for w in 1:nwaves)
            end
        end
    end

    @testset "wave-departure law (transcription check)" begin
        # Observed property of the published tables, used here only as an
        # integrity check on the transcription; it is NOT a model assumption:
        #     wdt_w(gap) = wdt_w(1) + (w-1)*(gap-1)   within a mixture block.
        # It holds in 96 of the 100 published rows. The four exceptions are the
        # last two rows of Table 6 (p. 14), whose printed wdt values break the
        # pattern while their total times do not — see the README. They are
        # asserted separately, as printed, so that "fixing" them fails here.
        exceptions = Set([(6, 11), (6, 12)])
        for n in 2:9
            _, rows = load(n)
            base = rows[1]
            prevmix = collect(rows[1].mixture)
            for (i, g) in enumerate(rows)
                collect(g.mixture) != prevmix && (base = g)
                prevmix = collect(g.mixture)
                nwaves = nrow(g)
                for w in 1:nwaves
                    pred = base.wdt_s[w] + (w - 1) * (g.gap_s[w] - 1)
                    if (n, i) in exceptions
                        @test g.wdt_s[w] != pred || w == 1
                    else
                        @test g.wdt_s[w] == pred
                    end
                end
            end
        end
        # Table 6, p. 14, last two rows, exactly as printed:
        _, t6 = load(6)
        @test collect(t6[11].wdt_s) == [0, 514, 1040]   # gap 180 row
        @test collect(t6[12].wdt_s) == [0, 634, 1280]   # gap 300 row
    end

    @testset "column checksums" begin
        # The spot values below pin one published row per table. These column
        # sums close the remaining gap: they make *any* single-digit change to
        # tlpr, total time, metric or gap anywhere in a table fail, not only in
        # the spot row. Summed over published rows (wdt over all records).
        #
        # Provenance: unlike the spot values, these were computed from the
        # transcription, not read off the paper. They are an integrity guard on
        # the CSVs; re-verification against the PDF is done via the spot values.
        checks = Dict(  # table => (Σtlpr, Σtotal_time, Σmetric, Σgap, Σwdt)
            2 => (1784.9, 121971, 3164.1, 2465,  8463),
            3 => (2003.5, 121873, 3516.1, 2465,  5377),
            4 => ( 793.3,  82838, 1561.9, 1623, 12453),
            5 => ( 865.5,  82917, 1692.2, 1623, 10714),
            6 => (1382.8,  83582, 2301.5, 1623, 13173),
            7 => (1447.6,  83973, 2415.6, 1623, 10714),
            8 => ( 630.6,  54133, 1123.9, 1143,  6563),
            9 => ( 482.1,  55288,  925.7, 1143, 11473),
        )
        for n in 2:9
            df, rows = load(n)
            firsts = [g[1, :] for g in rows]
            st, sT, sm, sg, sw = checks[n]
            # floats are summed then rounded: the published values carry one
            # decimal, so the sum is exact to 0.1 and the comparison is exact
            @test round(sum(r.tlpr_s for r in firsts); digits = 1) == st
            @test sum(r.total_time_s for r in firsts) == sT
            @test round(sum(r.metric for r in firsts); digits = 1) == sm
            @test sum(r.gap_s for r in firsts) == sg
            @test sum(df.wdt_s) == sw
        end
    end

    # ------------------------------------------------------------------
    # Hand-checked spot values. Each is named by page, table and row so it
    # can be re-read from the PDF directly.
    # ------------------------------------------------------------------
    @testset "hand-checked spot values" begin

        # Table 2, p. 11, last row: gap 300, mixture (2500,2500)/(2500,2500),
        # wdt 0 / 646, tlpr 94.3, total time 6952, metric 177.4
        _, t2 = load(2)
        r = t2[18]
        @test r.gap_s[1] == 300
        @test collect(r.mixture) == ["2500;2500", "2500;2500"]
        @test collect(r.wdt_s) == [0, 646]
        @test r.tlpr_s[1] == 94.3
        @test r.total_time_s[1] == 6952
        @test r.metric[1] == 177.4

        # Table 3, p. 11, first row: gap 1, mixture (2500,0)/(0,7500),
        # wdt 0 / 139, tlpr 103.8, total time 6611, metric 185.5
        _, t3 = load(3)
        r = t3[1]
        @test r.gap_s[1] == 1
        @test collect(r.mixture) == ["2500;0", "0;7500"]
        @test collect(r.wdt_s) == [0, 139]
        @test r.tlpr_s[1] == 103.8
        @test r.total_time_s[1] == 6611
        @test r.metric[1] == 185.5

        # Table 4, p. 12, last row: gap 300, mixture (2333,500,500) /
        # (500,2333,500) / (500,500,2334), wdt 0 / 514 / 1040, tlpr 60.8,
        # total time 7249, metric 127.3
        _, t4 = load(4)
        r = t4[12]
        @test r.gap_s[1] == 300
        @test collect(r.mixture) == ["2333;500;500", "500;2333;500", "500;500;2334"]
        @test collect(r.wdt_s) == [0, 514, 1040]
        @test r.tlpr_s[1] == 60.8
        @test r.total_time_s[1] == 7249
        @test r.metric[1] == 127.3

        # Table 5, p. 13, row 5 (second mixture block, gap 120): mixture
        # (2200,100,200) / (100,2200,200) / (200,200,4600), wdt 0 / 289 / 569,
        # tlpr 72.1, total time 6885, metric 141.0
        _, t5 = load(5)
        r = t5[5]
        @test r.gap_s[1] == 120
        @test collect(r.mixture) == ["2200;100;200", "100;2200;200", "200;200;4600"]
        @test collect(r.wdt_s) == [0, 289, 569]
        @test r.tlpr_s[1] == 72.1
        @test r.total_time_s[1] == 6885
        @test r.metric[1] == 141.0

        # Table 6, p. 14, first row: gap 1, mixture (3333,0,0) / (0,3333,0) /
        # (0,0,3334), wdt 0 / 186 / 384, tlpr 89.9, total time 6655, metric 158.2
        _, t6 = load(6)
        r = t6[1]
        @test r.gap_s[1] == 1
        @test collect(r.mixture) == ["3333;0;0", "0;3333;0", "0;0;3334"]
        @test collect(r.wdt_s) == [0, 186, 384]
        @test r.tlpr_s[1] == 89.9
        @test r.total_time_s[1] == 6655
        @test r.metric[1] == 158.2

        # Table 6, p. 14, last row: gap 300, wdt 0 / 634 / 1280 as printed,
        # tlpr 119.3, total time 7311, metric 201.8
        r = t6[12]
        @test r.gap_s[1] == 300
        @test collect(r.wdt_s) == [0, 634, 1280]
        @test r.tlpr_s[1] == 119.3
        @test r.total_time_s[1] == 7311
        @test r.metric[1] == 201.8

        # Table 7, p. 14, first row: gap 1, mixture (2500,0,0) / (0,2500,0) /
        # (0,0,5000), wdt 0 / 139 / 284, tlpr 102.7, total time 6688, metric 175.7
        _, t7 = load(7)
        r = t7[1]
        @test r.gap_s[1] == 1
        @test collect(r.mixture) == ["2500;0;0", "0;2500;0", "0;0;5000"]
        @test collect(r.wdt_s) == [0, 139, 284]
        @test r.tlpr_s[1] == 102.7
        @test r.total_time_s[1] == 6688
        @test r.metric[1] == 175.7

        # Table 8, p. 15, last row: gap 300, mixture (2333,500,500) /
        # (500,2333,500) / (500,500,2334), wdt 0 / 434 / 875, tlpr 78.1,
        # total time 7092, metric 143.0
        _, t8 = load(8)
        r = t8[8]
        @test r.gap_s[1] == 300
        @test collect(r.mixture) == ["2333;500;500", "500;2333;500", "500;500;2334"]
        @test collect(r.wdt_s) == [0, 434, 875]
        @test r.tlpr_s[1] == 78.1
        @test r.total_time_s[1] == 7092
        @test r.metric[1] == 143.0

        # Table 9, p. 16, first row (both printed blocks joined): gap 1,
        # mixture (2500,0,0,0) / (0,2500,0,0) / (0,0,2500,0) / (0,0,0,2500),
        # wdt 0 / 87 / 178 / 274, tlpr 51.6, total time 6470, metric 102.0
        _, t9 = load(9)
        r = t9[1]
        @test r.gap_s[1] == 1
        @test collect(r.mixture) ==
              ["2500;0;0;0", "0;2500;0;0", "0;0;2500;0", "0;0;0;2500"]
        @test collect(r.wdt_s) == [0, 87, 178, 274]
        @test r.tlpr_s[1] == 51.6
        @test r.total_time_s[1] == 6470
        @test r.metric[1] == 102.0

        # Table 9, p. 16, last row: gap 300, wave-4 mixture (300,300,300,2100)
        # as printed, wdt 0 / 392 / 786 / 1178, tlpr 57.0, total time 7365,
        # metric 115.6. The wave sizes of this block are 2300/2400/2300/3000,
        # not the 4 x 2500 the text claims -- see the README.
        r = t9[8]
        @test r.gap_s[1] == 300
        @test collect(r.mixture) ==
              ["2000;100;100;100", "100;2000;100;200", "100;100;2000;100",
               "300;300;300;2100"]
        @test collect(r.wdt_s) == [0, 392, 786, 1178]
        @test r.tlpr_s[1] == 57.0
        @test r.total_time_s[1] == 7365
        @test r.metric[1] == 115.6
        @test [sum(parse.(Int, split(m, ';'))) for m in r.mixture] ==
              [2300, 2400, 2300, 3000]
    end
end
