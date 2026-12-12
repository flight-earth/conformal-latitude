@testset "geodesy" begin
    london = LatLng(deg(51.5007), deg(-0.1246))
    newyork = LatLng(deg(40.6892), deg(-74.0445))

    @testset "latlng" begin
        @test string(london) == "(51.5007°, -0.1246°)"
        @test string(newyork) == "(40.6892°, -74.0445°)"
        @test LatLng(DMS(51, 30), DMS(0, -7, 30)) == LatLng(deg(51.5), deg(-0.125))
        @test LatLng(rad(0.5), rad(-0.25)).lat === rad(0.5)
        @test to_deg(london)[1] ≈ deg(51.5007)
        @test DMS(LatLng(deg(-33.5), deg(108.25))) == (DMS(-33, 30), DMS(108, 15))
        # A bare number is not an angle.
        @test_throws MethodError LatLng(51.5007, -0.1246)
        @test isbitstype(LatLng)
    end

    @testset "problems and solutions" begin
        dp = DirectProblem(london, to_rad(deg(-71.66)), meter(5574840.457))
        @test string(dp) == "(x=(51.5007°, -0.1246°), az1=-71.66°, s=5574840.457)"
        @test string(InverseProblem(london, newyork)) ==
              "(x=(51.5007°, -0.1246°), y=(40.6892°, -74.0445°))"

        @test string(DirectSolution(newyork, to_rad(deg(231.19)))) ==
              "(y=(40.6892°, -74.0445°), az2=231.19°)"
        @test string(DirectSolution(newyork, nothing)) == "(y=(40.6892°, -74.0445°))"

        is = InverseSolution(meter(5574840.456848554), rad(-1.250757751225103), rad(4.035112115037735))
        @test string(is) == "(s=5574840.457, az1=-71.66°, az2=231.19°)"
        @test string(InverseSolution(is.s, is.az1, nothing)) == "(s=5574840.457, az1=-71.66°)"

        # Fields convert between units of the same dimension.
        @test DirectProblem(london, 90.0u"°", 1.5u"km").s === meter(1500)
        @test DirectProblem(london, 90.0u"°", 1.5u"km").az1 ≈ rad(π / 2)
        # A length is not an angle.
        @test_throws Unitful.DimensionError DirectProblem(london, meter(1), meter(1))

        @test isbitstype(DirectProblem) && isbitstype(InverseProblem)
    end

    @testset "errors" begin
        @test LatitudeError(to_rad(deg(91))) isa GeodesyError
        @test AntipodalError() isa GeodesyError
        @test ConvergenceError() isa GeodesyError
        @test sprint(showerror, LatitudeError(to_rad(DMS(91)))) ==
              "LatitudeError: latitude of 91°0'0\" is outside -90° .. 90° range"
        @test occursin("antipodal", sprint(showerror, AntipodalError()))
        @test occursin("converge", sprint(showerror, ConvergenceError()))
    end
end
