degof(x::DMS) = ustrip(to_deg(x))

@testset "dms" begin
    @testset "show" begin
        for (x, want) in [
            (DMS(90, 12, 0.999), "90°12'0.999\""),
            (DMS(0, 0, 0), "0°0'0\""),
            (DMS(-1, 0, 0), "-1°0'0\""),
            (DMS(0, -1, 0), "-0°1'0\""),
            (DMS(0, 0, -1), "-0°0'1\""),
            (DMS(169, 3, 59.99999839625161), "169°3'59.99999839625161\""),
        ]
            @test string(x) == want
        end

        # Display doesn't round up 0'59.9" to 1'0".
        @test fixed(DMS(1, 0, 59.9), 0) == "1°0'60\""
        @test fixed(DMS(1, 2, 3.45678), 3) == "1°2'3.457\""
    end

    @testset "to and from degrees" begin
        for (x, d) in [
            (DMS(0, 0, 0), 0),
            (DMS(1, 0, 0), 1),
            (DMS(-1, 0, 0), -1),
            (DMS(169, 3, 59.99999839625161), 169.06666666622118),
            (DMS(-169, 3, 59.99999839625161), -169.06666666622118),
            (DMS(289, 30, 0), 289.5),
        ]
            @test DMS(deg(d)) == x
            @test to_deg(x) == deg(d)
        end
        @test string(DMS(deg(-169.06666666622118))) == "-169°3'59.99999839625161\""
    end

    # These values must convert exactly, with no stray sub-ulp remainder
    # flipping the sign of the seconds.
    @testset "exact" begin
        @test DMS(deg(1 / 60)) == DMS(0, 1, 0)
        @test DMS(deg(-1 / 60)) == DMS(0, -1, 0)
        @test DMS(deg(1 / 3600)) == DMS(0, 0, 1)
        @test DMS(deg(-1 / 3600)) == DMS(0, 0, -1)
        @test DMS(normalize(deg(1 / 60))) == DMS(0, 1, 0)
    end

    # Negative, not normalized. The sign is on the first non-zero field.
    @testset "negative fields" begin
        @test to_deg(DMS(0, -1, 0)) == deg(-1 / 60)
        @test to_deg(DMS(0, 0, -1)) == deg(-1 / 3600)
    end

    @testset "from other angular units" begin
        @test DMS(rad(π)) == DMS(180)
        @test DMS(90.0u"arcminute") == DMS(1, 30)
        @test DMS(0.25u"turn") == DMS(90)
        @test DMS(45u"°") == DMS(45)
    end

    @testset "normalize" begin
        for (x, want) in [
            (DMS(0, -1, 0), "359°59'0\""),
            (DMS(0, 0, 61), "0°1'1\""),
            (DMS(0, 61, 0), "1°0'60\""),
            (DMS(1, 0, 59.9), "1°0'60\""),
            (DMS(1, 0, 60), "1°0'60\""),
            (DMS(-1, 0, 0), "359°0'0\""),
            (DMS(359, 0, 0), "359°0'0\""),
            (DMS(361, 0, 0), "1°0'0\""),
        ]
            @test fixed(normalize(x), 0) == want
        end

        @test normalize(DMS(deg(1 / 60))) == DMS(0, 1, 0)
        @test normalize(DMS(deg(1 / 3600))) == DMS(0, 0, 1)

        @test fixed(DMS(normalize(deg(-1 / 60))), 0) == "359°59'0\""
        @test fixed(normalize(DMS(deg(-1 / 60))), 0) == "359°59'0\""
        @test fixed(DMS(normalize(deg(-1 / 3600))), 0) == "359°59'59\""
        @test fixed(normalize(DMS(deg(-1 / 3600))), 0) == "359°59'59\""
    end

    @testset "plus or minus" begin
        @test plus_minus_pi(DMS(181)) == DMS(-179)
        @test plus_minus_pi(DMS(-181)) == DMS(179)
        @test plus_minus_pi(DMS(540)) == DMS(180)
        @test plus_minus_half_pi(DMS(91)) === nothing
        @test plus_minus_half_pi(DMS(-45, 30)) == DMS(-45, 30)
        @test plus_minus_half_pi(DMS(270)) == DMS(-90)
    end

    @testset "rotate" begin
        @test rotate(DMS(350), DMS(20)) == DMS(10)
        @test rotate(DMS(180), DMS(180)) == DMS(0)
    end

    @testset "diff" begin
        for (x, y, want) in [
            (DMS(0), DMS(0), 0),
            (DMS(0), DMS(90), 90),
            (DMS(90), DMS(0), 270),
            (DMS(270), DMS(-90), 0),
            (DMS(95, 27, 59.63089), DMS(-95, 28, 0.3691116037646225), 169.06666666622118),
            (DMS(-95, 28, 0.3691116037646225), DMS(95, 27, 59.63089), 190.9333333337788),
        ]
            @test degof(diff_dms(x, y)) ≈ want atol = 1e-9
        end
    end

    @testset "abs diff" begin
        for (x, y, want) in [
            (DMS(0), DMS(0), 0),
            (DMS(0), DMS(90), 90),
            (DMS(90), DMS(0), 90),
            (DMS(0), DMS(181), 179),
            (DMS(181), DMS(0), 179),
            (DMS(0), DMS(180), 180),
            (DMS(359, 59, 59), DMS(0, 0, 1), 2 / 3600),
            (DMS(0, 0, 1), DMS(359, 59, 59), 2 / 3600),
        ]
            @test degof(abs_diff_dms(x, y)) ≈ want atol = 1e-9
        end
    end

    # A reverse azimuth of 137°52' in the direction of the line produced is
    # 317°52' when given as the bearing back to the departure point.
    @testset "diff 180" begin
        fwd = DMS(137, 52, 22.01454)
        back = DMS(317, 52, 22.01454)
        @test degof(diff_dms180(back, fwd)) ≈ 0 atol = 1e-9
        @test degof(abs_diff_dms180(back, fwd)) ≈ 0 atol = 1e-9
        @test degof(abs_diff_dms180(DMS(0), DMS(179))) ≈ 1 atol = 1e-9
    end

    @testset "round" begin
        for (x, places, want) in [
            (DMS(-33, 25, 59.99999999999), 5, DMS(-33, 26, 0)),
            (DMS(0, 59, 59.9999999), 3, DMS(1, 0, 0)),
            (DMS(0, 0, -0.0000001), 5, DMS(0, 0, 0)),
            (DMS(0, -59, 59.9999999), 3, DMS(-1, 0, 0)),
            (DMS(0, 0, -59.9999999), 3, DMS(0, -1, 0)),
            (DMS(90, 12, 0.999), 2, DMS(90, 12, 1)),
            (DMS(90, 12, 0.999), 3, DMS(90, 12, 0.999)),
        ]
            @test round(x; digits=places) == want
        end
    end
end
