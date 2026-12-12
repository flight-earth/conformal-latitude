@testset "vincenty" begin
    v = Vincenty(wgs84)
    latlng(lat, lng) = LatLng(deg(lat), deg(lng))
    degof(x) = ustrip(to_deg(x))

    @testset "defaults" begin
        @test Vincenty() === Vincenty(wgs84, 1e-12)
        @test Vincenty(hayford).accuracy == 1e-12
    end

    # Distances along the equator on WGS84 from the doctests of the Haskell
    # original, in metres.
    @testset "equatorial distances" begin
        for (lng, want) in [
            (100, 11131949.07932264),
            (10, 1113194.907932264),
            (1, 111319.490793226),
            (0.1, 11131.949077921),
            (0.01, 1113.194907792),
            (0.001, 111.319486598),
            (0.0001, 11.13194866),
            (0.00001, 1.113194866),
            (0.000001, 0.111318239),
            (0.0000001, 0.011131824),
            (0.00000001, 0.001109463),
            (0.000000001, 0.000110946),
        ]
            got = distance(v, latlng(0, 0), latlng(0, lng))
            # The doctests show 12 significant figures in km.
            @test ustrip(got) ≈ want atol = max(want * 1e-9, 1e-9)
        end
    end

    @testset "near the pole and date line" begin
        x = LatLng(DMS(-45), DMS(180))
        @test ustrip(distance(v, x, LatLng(DMS(-44, 59, 59), DMS(180)))) ≈ 30.869937417 atol = 1e-6
        @test ustrip(distance(v, x, LatLng(DMS(-44, 59, 59), DMS(180, 0, 1)))) ≈ 37.850343635 atol = 1e-6
    end

    @testset "coincident points" begin
        x = latlng(-32.46363, 148.989)
        @test distance(v, x, x) === meter(0)
        @test degof(azimuth_rev(v, x, x)) ≈ 180 atol = 1e-12
    end

    @testset "longitude normalized" begin
        x = latlng(10, 170)
        d1 = distance(v, x, latlng(-10, -170))
        d2 = distance(v, x, latlng(-10, 190))
        @test ustrip(d1) ≈ ustrip(d2) atol = 1e-6
    end

    @testset "latitude out of range" begin
        @test_throws LatitudeError distance(v, latlng(91, 0), latlng(0, 0))
        @test_throws LatitudeError direct(v, DirectProblem(latlng(-100, 0), rad(0), meter(1)))
    end

    @testset "antipodal" begin
        @test_throws Union{AntipodalError,ConvergenceError} distance(v, latlng(0, 0), latlng(0, 180))
        @test_throws GeodesyError azimuth_fwd(v, latlng(0, 0), latlng(0, 180))
    end

    # Going out from the Bodangora airstrip in NSW, Australia with the direct
    # solution and coming back with the inverse solution should agree to
    # within a tenth of a millimetre and a millionth of a degree.
    @testset "direct inverse round trip" begin
        x = latlng(-32.46363, 148.989)
        for az in [0, 45, 90, 135, 180, 225, 270, 315], s in [40, 1000, 250000]
            prob = DirectProblem(x, to_rad(deg(az)), meter(s))
            dir = direct(v, prob)
            inv = inverse(v, InverseProblem(x, dir.y))

            @test ustrip(inv.s) ≈ s atol = 1e-4
            @test degof(abs_diff_dms(DMS(inv.az1), DMS(prob.az1))) <= 1e-6
            @test degof(abs_diff_dms(DMS(inv.az2), DMS(dir.az2))) <= 1e-6
        end
    end

    @testset "no cost from units" begin
        x = latlng(-32.46363, 148.989)
        y = latlng(-33, 150)
        ip = InverseProblem(x, y)
        dp = DirectProblem(x, rad(1), meter(1000))
        @test (@inferred inverse(v, ip)) isa InverseSolution
        @test (@inferred direct(v, dp)) isa DirectSolution
        @test (@inferred distance(v, x, y)) isa Meter
        @test (@inferred azimuth_fwd(v, x, y)) isa Rad
        @test (@inferred azimuth_rev(v, x, y)) isa Rad
        @test @allocated(inverse(v, ip)) == 0
        @test @allocated(direct(v, dp)) == 0
        @test @allocated(distance(v, x, y)) == 0
    end
end
