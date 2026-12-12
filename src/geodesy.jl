# The direct and inverse problems of geodesy and their solutions.
#
# The direct or forward problem is to find the arrival point and the azimuth
# there given a departure point, an azimuth and a distance. The inverse or
# reverse problem is to find the distance and the azimuths at both ends given
# the departure and arrival points.

"""
    DirectProblem(x, az1, s)

The inputs for the direct or forward problem in geodesy: the departure point
`x`, the azimuth `az1` from there, clockwise from north, and the distance `s`
to the arrival point.
"""
struct DirectProblem
    x::LatLng
    az1::Rad
    s::Meter
end

"""
    DirectSolution(y, az2)

The outputs for the solution to the direct problem: the arrival point `y` and
the azimuth `az2` there, or `nothing` if it is not known.
"""
struct DirectSolution
    y::LatLng
    az2::Union{Rad,Nothing}
end

"""
    InverseProblem(x, y)

The inputs for the inverse or reverse problem in geodesy: the departure point
`x` and the arrival point `y`.
"""
struct InverseProblem
    x::LatLng
    y::LatLng
end

"""
    InverseSolution(s, az1, az2)

The outputs for the solution to the inverse problem: the distance `s` between
the points, the azimuth `az1` at the departure point and the azimuth `az2` at
the arrival point, or `nothing` if it is not known.
"""
struct InverseSolution
    s::Meter
    az1::Rad
    az2::Union{Rad,Nothing}
end

# Azimuths are shown in degrees to two decimal places and distances in metres
# to three.
show_az(az::Rad) = fixed(az, 2)
show_dist(s::Meter) = fixed(s, 3)

function Base.show(io::IO, p::DirectProblem)
    print(io, "(x=", p.x, ", az1=", show_az(p.az1), ", s=", show_dist(p.s), ")")
end

function Base.show(io::IO, p::InverseProblem)
    print(io, "(x=", p.x, ", y=", p.y, ")")
end

function Base.show(io::IO, s::DirectSolution)
    print(io, "(y=", s.y)
    s.az2 === nothing || print(io, ", az2=", show_az(s.az2))
    print(io, ")")
end

function Base.show(io::IO, s::InverseSolution)
    print(io, "(s=", show_dist(s.s), ", az1=", show_az(s.az1))
    s.az2 === nothing || print(io, ", az2=", show_az(s.az2))
    print(io, ")")
end

"The errors thrown when a problem of geodesy has no solution."
abstract type GeodesyError <: Exception end

"""
    LatitudeError(lat)

The error when a latitude is outside the range -90° .. 90°.
"""
struct LatitudeError <: GeodesyError
    lat::Rad
end

"""
The error when the points are antipodal or nearly so and the solution is
indeterminate.
"""
struct AntipodalError <: GeodesyError end

"The error when an iterative solution fails to converge."
struct ConvergenceError <: GeodesyError end

function Base.showerror(io::IO, e::LatitudeError)
    print(io, "LatitudeError: latitude of ", DMS(e.lat), " is outside -90° .. 90° range")
end

function Base.showerror(io::IO, ::AntipodalError)
    print(io, "AntipodalError: points are antipodal, the solution is indeterminate")
end

function Base.showerror(io::IO, ::ConvergenceError)
    print(io, "ConvergenceError: the solution failed to converge")
end

"""
A way of solving the problems of geodesy on a model of the earth, such as
`Haversines` on the sphere and `Vincenty` on the ellipsoid.
"""
abstract type GeodesyMethod end

"""
    direct(method, p::DirectProblem) -> DirectSolution

Solves the direct problem.
"""
function direct end

"""
    inverse(method, p::InverseProblem) -> InverseSolution

Solves the inverse problem.
"""
function inverse end

"""
    distance(method, x::LatLng, y::LatLng) -> Meter

The distance between two points.
"""
function distance end

"""
    azimuth_fwd(method, x::LatLng, y::LatLng) -> Rad

The azimuth at the departure point `x` towards `y`.
"""
function azimuth_fwd end

"""
    azimuth_rev(method, x::LatLng, y::LatLng) -> Rad

The azimuth at the arrival point `y`, in the direction `x` to `y` produced.
"""
function azimuth_rev end
