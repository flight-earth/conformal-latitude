@testset "units" begin
    @testset "types" begin
        @test deg(1) isa Deg
        @test rad(1) isa Rad
        @test meter(1) isa Meter
        @test 1.0u"°" isa Deg
        @test 1.0u"rad" isa Rad
        @test 1.0u"m" isa Meter
        @test isbitstype(Rad) && isbitstype(Deg) && isbitstype(Meter)
        @test sizeof(Rad) == sizeof(Float64)
    end

    @testset "normalize degrees" begin
        for (x, want) in [
            (0, "0°"), (1, "1°"), (-1, "359°"), (359, "359°"),
            (361, "1°"), (360, "0°"), (-360, "0°"),
        ]
            @test fixed(normalize(deg(x)), 0) == want
        end
        @test fixed(normalize(deg(1 / 60)), 4) == "0.0167°"
        @test fixed(normalize(deg(-1 / 60)), 4) == "359.9833°"
    end

    @testset "plus or minus pi" begin
        for (x, want) in [
            (0, 0), (180, 180), (-180, -180), (181, -179), (-181, 179),
            (360, 0), (-360, 0), (540, 180), (-540, -180), (90, 90),
            (-90, -90), (270, -90), (-270, 90), (721, 1),
        ]
            @test ustrip(plus_minus_pi(deg(x))) ≈ want atol = 1e-9
        end
        @test isnan(ustrip(plus_minus_pi(deg(NaN))))
    end

    @testset "plus or minus half pi" begin
        for (x, want) in [(0, 0), (90, 90), (-90, -90), (270, -90), (450, 90)]
            @test ustrip(plus_minus_half_pi(deg(x))) ≈ want atol = 1e-9
        end
        @test plus_minus_half_pi(deg(91)) === nothing
        @test plus_minus_half_pi(deg(-91)) === nothing
        @test plus_minus_half_pi(rad(2)) === nothing
        @test plus_minus_half_pi(rad(1)) ≈ rad(1)
    end

    @testset "radians round trip" begin
        for x in [0, 1, -1, 45, 90, 180, 359.999]
            @test ustrip(to_deg(to_rad(deg(x)))) ≈ x atol = 1e-12
        end
        @test to_deg(rad(π)) == deg(180)
        @test ustrip(to_deg(normalize(rad(-π / 2)))) ≈ 270 atol = 1e-9
        @test ustrip(to_deg(plus_minus_pi(rad(3π / 2)))) ≈ -90 atol = 1e-9
        @test to_rad(rad(1)) === rad(1)
        @test to_deg(deg(1)) === deg(1)
    end

    @testset "rotate" begin
        @test rotate(deg(350), deg(20)) ≈ deg(10)
        @test ustrip(rotate(rad(3π / 2), rad(π))) ≈ π / 2
    end

    @testset "conversions between units" begin
        @test uconvert(u"arcsecond", 1.0u"arcminute") ≈ 60u"arcsecond"
        @test uconvert(u"arcsecond", 1.0u"°") ≈ 3600u"arcsecond"
        @test uconvert(u"arcminute", 1.0u"°") ≈ 60u"arcminute"
        @test uconvert(u"°", 60.0u"arcminute") ≈ 1u"°"
        @test uconvert(u"°", 3600.0u"arcsecond") ≈ 1u"°"
        @test uconvert(u"m", 1.5u"km") === meter(1500)
        # Our own conversion agrees with Unitful's.
        @test to_rad(deg(51.5007)) ≈ uconvert(u"rad", 51.5007u"°")
        # Lengths and angles don't mix.
        @test_throws Unitful.DimensionError meter(1) + rad(1)
    end

    @testset "formatting" begin
        @test fixed(meter(1.5)) == "1.5m"
        @test fixed(meter(5574840.456848554)) == "5574840.456848554m"
        @test fixed(meter(5574840.456848554), 3) == "5574840.457"
        @test fixed(deg(51.5007)) == "51.5007°"
        @test fixed(deg(1.234), 2) == "1.23°"
        @test format_float(6378137.0) == "6378137"
        @test format_float(1.0e22) == "10000000000000000000000"
        @test format_float(1.5e-7) == "0.00000015"
        @test format_float(-0.1246) == "-0.1246"
        @test format_float(0.0) == "0"
        @test format_float(299.1528128) == "299.1528128"
    end
end
