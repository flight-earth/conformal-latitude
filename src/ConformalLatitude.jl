"""
Geodesy problems and their solutions.

Solutions to the direct and inverse problems of geodesy using the haversine
formula on the sphere and Vincenty's formulae on the ellipsoid as models of
the Earth. Angles and lengths carry units from Unitful.
"""
module ConformalLatitude

using Printf: @sprintf
using Unitful: Unitful, @u_str, uconvert, ustrip
using UnitfulAngles: UnitfulAngles

export Rad, Deg, Meter, rad, deg, meter, to_rad, to_deg
export normalize, plus_minus_pi, plus_minus_half_pi, rotate
export DMS, diff_dms, abs_diff_dms, diff_dms180, abs_diff_dms180
export fixed, format_float
export LatLng
export Sphere, Ellipsoid, earth_sphere, flattening, polar_r
export wgs84, nad83, bessel, hayford, clarke, bedford_clarke
export DirectProblem, DirectSolution, InverseProblem, InverseSolution
export GeodesyError, LatitudeError, AntipodalError, ConvergenceError
export GeodesyMethod, direct, inverse, distance, azimuth_fwd, azimuth_rev
export Haversines, Vincenty, Vincenty1975

include("units.jl")
include("dms.jl")
include("latlng.jl")
include("earth.jl")
include("geodesy.jl")
include("haversines.jl")
include("vincenty.jl")
include("published/vincenty1975.jl")

end
