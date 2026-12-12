@testset "earth" begin
    @test earth_sphere.radius === meter(6371000)

    @test flattening(wgs84) ≈ 1 / 298.257223563
    # The WGS84 semi-minor axis is 6356752.314245 m.
    @test polar_r(wgs84) isa Meter
    @test ustrip(polar_r(wgs84)) ≈ 6356752.314245 atol = 1e-6

    @test nad83.equatorial_r === wgs84.equatorial_r
    @test bedford_clarke.equatorial_r === clarke.equatorial_r
    for e in [wgs84, nad83, bessel, hayford, clarke, bedford_clarke]
        @test polar_r(e) < e.equatorial_r
        @test 0 < flattening(e) < 1
    end

    @test string(wgs84) == "R=6378137, 1/ƒ=298.257223563"
    @test string(bessel) == "R=6377397.155, 1/ƒ=299.1528128"
    @test string(hayford) == "R=6378388, 1/ƒ=297"
end
