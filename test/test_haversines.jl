@testset "haversines" begin
    h = Haversines()
    london = LatLng(deg(51.5007), deg(-0.1246))
    newyork = LatLng(deg(40.6892), deg(-74.0445))

    @testset "London to New York" begin
        @test distance(h, london, newyork) isa Meter
        @test ustrip(distance(h, london, newyork)) ≈ 5574840.456848554 atol = 1e-6

        inv = inverse(h, InverseProblem(london, newyork))
        @test ustrip(inv.s) ≈ 5574840.456848554 atol = 1e-6
        @test ustrip(inv.az1) ≈ -1.250757751225103 atol = 1e-12
        @test ustrip(inv.az2) ≈ 4.035112115037735 atol = 1e-12
        @test string(inv) == "(s=5574840.457, az1=-71.66°, az2=231.19°)"
    end

    @testset "direct round trip" begin
        inv = inverse(h, InverseProblem(london, newyork))
        dir = direct(h, DirectProblem(london, inv.az1, inv.s))

        @test ustrip(distance(h, dir.y, newyork)) <= 1e-6
        @test ustrip(dir.az2) ≈ ustrip(normalize(inv.az2)) atol = 1e-9
    end

    @testset "equatorial quarter circle" begin
        x = LatLng(deg(0), deg(0))
        y = LatLng(deg(0), deg(90))
        @test ustrip(distance(h, x, y)) ≈ 6371000 * π / 2 atol = 1e-6
        @test ustrip(to_deg(azimuth_fwd(h, x, y))) ≈ 90 atol = 1e-9
        @test ustrip(to_deg(normalize(azimuth_rev(h, x, y)))) ≈ 90 atol = 1e-9
    end

    @testset "another sphere" begin
        unit = Haversines(Sphere(meter(1)))
        x = LatLng(deg(0), deg(0))
        y = LatLng(deg(0), deg(90))
        @test ustrip(distance(unit, x, y)) ≈ π / 2
    end

    @testset "no cost from units" begin
        ip = InverseProblem(london, newyork)
        dp = DirectProblem(london, rad(-1.25), meter(5.5e6))
        @test (@inferred inverse(h, ip)) isa InverseSolution
        @test (@inferred direct(h, dp)) isa DirectSolution
        @test (@inferred distance(h, london, newyork)) isa Meter
        @test (@inferred azimuth_fwd(h, london, newyork)) isa Rad
        @test (@inferred azimuth_rev(h, london, newyork)) isa Rad
        @test @allocated(inverse(h, ip)) == 0
        @test @allocated(direct(h, dp)) == 0
    end
end
