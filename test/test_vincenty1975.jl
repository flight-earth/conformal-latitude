@testset "vincenty 1975 published data" begin
    V = Vincenty1975
    degof(x) = ustrip(to_deg(x))

    @testset "data shape" begin
        n = length(V.lines)
        @test n == 5
        for xs in [
            V.ellipsoids, V.distances, V.x_azimuths, V.y_azimuths,
            V.indirect_distance_tolerances, V.inverse_problems(),
            V.inverse_solutions(), V.direct_problems(), V.direct_solutions(),
        ]
            @test length(xs) == n
        end
    end

    @testset "inverse checks" begin
        checks = V.inverse_checks()
        @test length(checks) == 15
        for c in checks
            @test V.passed(c)
        end
    end

    @testset "direct checks" begin
        checks = V.direct_checks()
        @test length(checks) == 10
        for c in checks
            @test V.passed(c)
        end
    end

    @testset "inverse distances and azimuths" begin
        az_tol = degof(V.az_tolerance)
        for (e, prob, want, tol) in zip(V.ellipsoids, V.inverse_problems(), V.inverse_solutions(), V.indirect_distance_tolerances)
            soln = inverse(Vincenty(e), prob)
            @test abs(soln.s - want.s) <= tol
            @test degof(abs_diff_dms(DMS(soln.az1), DMS(want.az1))) <= az_tol
            @test degof(abs_diff_dms(DMS(soln.az2), DMS(want.az2))) <= az_tol
        end
    end

    @testset "check printing" begin
        @test string(V.inverse_checks()[1]) ==
              "(55°45'0\", 0°0'0\") to (-33°26'0\", 108°13'0\") = 14110526.170 ± 0.404mm: ok"
        @test string(V.inverse_checks()[2]) ==
              "(55°45'0\", 0°0'0\") to (-33°26'0\", 108°13'0\") -> 96°36'8.79960\" ± 0°0'0.016667\" (96°36'8.79960\"): ok"
        @test string(V.direct_checks()[1]) ==
              "(55°45'0\", 0°0'0\") 96°36'8.79960\" 14110526.170 = (-33°26'0\", 108°13'0\") ± 0.800mm: ok"
        @test string(V.Check("a", "expected: 2 <= 1")) == "a: FAIL\n  expected: 2 <= 1"
    end
end
