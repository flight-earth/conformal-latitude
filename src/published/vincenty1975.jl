"""
The test data from ...

Direct and Inverse Solutions of Geodesics on the Ellipsoid with Applications
of Nested Equations, Survey Review XXII, 176, T. Vincenty, April 1975.

The five lines are those Rainsford used in 1955 to check his own inverse
solution. The first is on the Bessel ellipsoid and the rest are on the Hayford
or International ellipsoid.
"""
module Vincenty1975

using ..ConformalLatitude
using Printf: @sprintf
using Unitful: ustrip

"The ellipsoids for each line."
const ellipsoids = [bessel, hayford, hayford, hayford, hayford]

"The lengths of each line."
const distances = meter.([
    14110526.170,
    4085966.703,
    8084823.839,
    19960000.000,
    19780006.558,
])

"The azimuths at the departure point of each line."
const x_azimuths = [
    DMS(96, 36, 8.79960),
    DMS(95, 27, 59.63089),
    DMS(15, 44, 23.74850),
    DMS(89, 0, 0.0),
    DMS(4, 59, 59.99995),
]

"""
The azimuths at the arrival point of each line, in the direction of the line
produced.
"""
const y_azimuths = [
    DMS(137, 52, 22.01454),
    DMS(118, 5, 58.96161),
    DMS(144, 55, 39.92147),
    DMS(91, 0, 6.11733),
    DMS(174, 59, 59.88481),
]

"The departure and arrival points of each line."
const lines = [
    (LatLng(DMS(55, 45, 0.00000), DMS(0)), LatLng(DMS(-33, 26, 0.00000), DMS(108, 13, 0.00000))),
    (LatLng(DMS(37, 19, 54.95367), DMS(0)), LatLng(DMS(26, 7, 42.83946), DMS(41, 28, 35.50729))),
    (LatLng(DMS(35, 16, 11.24862), DMS(0)), LatLng(DMS(67, 22, 14.77638), DMS(137, 47, 28.31435))),
    (LatLng(DMS(1, 0, 0.00000), DMS(0)), LatLng(DMS(0, -59, 53.83076), DMS(179, 17, 48.02997))),
    (LatLng(DMS(1, 0, 0.00000), DMS(0)), LatLng(DMS(1, 1, 15.18952), DMS(179, 46, 17.84244))),
]

"The departure and arrival points of each line."
inverse_problems() = [InverseProblem(x, y) for (x, y) in lines]

"The distance and azimuths of each line."
function inverse_solutions()
    [InverseSolution(s, to_rad(az1), to_rad(az2)) for (s, az1, az2) in zip(distances, x_azimuths, y_azimuths)]
end

"The departure point, azimuth and distance of each line."
function direct_problems()
    [DirectProblem(x, to_rad(az1), s) for ((x, _), az1, s) in zip(lines, x_azimuths, distances)]
end

"The arrival point and azimuth there of each line."
function direct_solutions()
    [DirectSolution(y, to_rad(az2)) for ((_, y), az2) in zip(lines, y_azimuths)]
end

"The tolerance for distances, 0.8 mm."
const distance_tolerance = meter(0.0008)

"""
The tolerances for the distance of each line found by solving the inverse
problem. From the paper, Vincenty's errors were mm of -0.4, -0.4, -0.7, -0.2
and -0.8.
"""
const indirect_distance_tolerances = meter.([
    0.000404,
    0.000387,
    0.000703,
    0.000197,
    0.000787,
])

"The tolerance for azimuths, 0.016667\"."
const az_tolerance = DMS(0, 0, 0.016667)

"""
    Check(name, err)

The outcome of comparing a solution with the published data, with `name`
describing what was checked and `err` being `nothing` when the check passed.
"""
struct Check
    name::String
    err::Union{Nothing,String}
end

"True when the check passed."
passed(c::Check) = c.err === nothing

function Base.show(io::IO, c::Check)
    print(io, c.name, passed(c) ? ": ok" : ": FAIL\n  " * c.err)
end

function show_point(x::LatLng)
    lat, lng = DMS(x)
    "(" * fixed(round(lat; digits=5), 5) * ", " * fixed(round(lng; digits=5), 5) * ")"
end

show_mm(d::Meter) = @sprintf("%.3fmm", ustrip(d) * 1000)
show_az(az::Rad) = fixed(round(DMS(az); digits=5), 5)

function describe_inverse_distance(x, y, s, tolerance)
    string(show_point(x), " to ", show_point(y), " = ", fixed(s, 3), " ± ", show_mm(tolerance))
end

function describe_direct(x, az, s, y, tolerance)
    string(show_point(x), " ", show_az(az), " ", fixed(s, 3), " = ", show_point(y), " ± ", show_mm(tolerance))
end

function describe_azimuth(x, y, arrow, actual, expected, tolerance)
    string(show_point(x), " to ", show_point(y), " ", arrow, " ", show_az(expected), " ± ", tolerance,
        " (", fixed(round(normalize(DMS(actual)); digits=5), 5), ")")
end

check_less_eq(actual, expected) = actual <= expected ? nothing : "expected: $actual <= $expected"

# The check, or a failed check if finding it throws a GeodesyError.
function attempt(f, name)
    try
        Check(name, f())
    catch e
        e isa GeodesyError || rethrow()
        Check(name, sprint(showerror, e))
    end
end

"""
    inverse_checks() -> Vector{Check}

Compares the inverse solutions with the published distances and azimuths, each
line on its own ellipsoid and within its own tolerance.
"""
function inverse_checks()
    checks = Check[]
    az_tol = to_deg(az_tolerance)

    for (e, prob, soln, dist_tol) in zip(ellipsoids, inverse_problems(), inverse_solutions(), indirect_distance_tolerances)
        v = Vincenty(e)
        x, y = prob.x, prob.y

        push!(checks, attempt(describe_inverse_distance(x, y, soln.s, dist_tol)) do
            check_less_eq(abs(distance(v, x, y) - soln.s), dist_tol)
        end)

        try
            az1 = azimuth_fwd(v, x, y)
            d = abs_diff_dms(DMS(soln.az1), DMS(az1))
            push!(checks, Check(
                describe_azimuth(x, y, "->", az1, soln.az1, az_tolerance),
                check_less_eq(to_deg(d), az_tol)))

            az2 = azimuth_rev(v, x, y)
            d = abs_diff_dms(DMS(az2), DMS(soln.az2))
            push!(checks, Check(
                describe_azimuth(x, y, "<-", az2, soln.az2, az_tolerance),
                check_less_eq(to_deg(d), az_tol)))
        catch err
            err isa GeodesyError || rethrow()
        end
    end

    checks
end

"""
    direct_checks() -> Vector{Check}

Solves the direct problem for each line and compares the arrival point with
the published one, measuring the distance between them on the same ellipsoid,
and compares the azimuth at arrival.
"""
function direct_checks()
    checks = Check[]
    az_tol = to_deg(az_tolerance)

    for (e, prob, soln) in zip(ellipsoids, direct_problems(), direct_solutions())
        v = Vincenty(e)
        name = describe_direct(prob.x, prob.az1, prob.s, soln.y, distance_tolerance)

        got = try
            direct(v, prob)
        catch err
            err isa GeodesyError || rethrow()
            push!(checks, Check(name, sprint(showerror, err)))
            continue
        end

        push!(checks, attempt(name) do
            check_less_eq(distance(v, got.y, soln.y), distance_tolerance)
        end)

        if got.az2 !== nothing && soln.az2 !== nothing
            d = abs_diff_dms(DMS(got.az2), DMS(soln.az2))
            push!(checks, Check(
                describe_azimuth(prob.x, soln.y, "->", got.az2, soln.az2, az_tolerance),
                check_less_eq(to_deg(d), az_tol)))
        end
    end

    checks
end

end
