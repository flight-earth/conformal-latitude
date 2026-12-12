# Solves some problems of geodesy and checks Vincenty's solutions against the
# data published with them in 1975.
#
#   julia --project examples/main.jl

using ConformalLatitude

function main()
    london = LatLng(deg(51.5007), deg(-0.1246))
    newyork = LatLng(deg(40.6892), deg(-74.0445))
    println("London: ", london)
    println("New York: ", newyork)

    h = Haversines()
    println("Distance LON -> NYC: ", fixed(distance(h, london, newyork), 3))
    println("Inverse Solution LON NYC ", inverse(h, InverseProblem(london, newyork)))

    println("DMS: ", DMS(90, 12, 0.999))

    failed = 0
    println("Vincenty 1975 Published Data Checks")
    foreach(println, Vincenty1975.ellipsoids)

    println("Inverse Problem of Geodesy")
    for c in Vincenty1975.inverse_checks()
        println(c)
        Vincenty1975.passed(c) || (failed += 1)
    end

    println("Direct Problem of Geodesy")
    for c in Vincenty1975.direct_checks()
        println(c)
        Vincenty1975.passed(c) || (failed += 1)
    end

    if failed > 0
        println(stderr, failed, " checks failed")
        exit(1)
    end
end

main()
