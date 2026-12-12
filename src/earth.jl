# Models of the earth as a sphere and as ellipsoids.

"""
    Sphere(radius)

A spherical model of the earth.
"""
struct Sphere
    radius::Meter
end

"The earth modelled as a sphere of its mean radius."
const earth_sphere = Sphere(meter(6371000))

"""
    Ellipsoid(equatorial_r, recip_f)

An oblate spheroid model of the earth, with `equatorial_r` the equatorial
radius or semi-major axis and `recip_f` the reciprocal of the flattening, 1/ƒ.
"""
struct Ellipsoid
    equatorial_r::Meter
    recip_f::Float64
end

"The flattening of the ellipsoid, ƒ = (a - b) / a."
flattening(e::Ellipsoid) = 1 / e.recip_f

"The polar radius or semi-minor axis of the ellipsoid, b = (1 - ƒ) a."
polar_r(e::Ellipsoid) = e.equatorial_r * (1 - flattening(e))

# The ellipsoid as R=6378137, 1/ƒ=298.257223563.
function Base.show(io::IO, e::Ellipsoid)
    print(io, "R=", format_float(ustrip(e.equatorial_r)), ", 1/ƒ=", format_float(e.recip_f))
end

"""
The World Geodetic System 1984 ellipsoid.

SEE: https://en.wikipedia.org/wiki/World_Geodetic_System
"""
const wgs84 = Ellipsoid(meter(6378137), 298.257223563)

"""
The ellipsoid as used by the National Geodetic Survey tool inverse when
selecting the ellipsoid 1) GRS80 / WGS84 (NAD83).

SEE: https://www.ngs.noaa.gov/PC_PROD/Inv_Fwd/
"""
const nad83 = Ellipsoid(wgs84.equatorial_r, 298.25722210088)

"""
The Bessel ellipsoid from Vincenty 1975. Note that the flattening from
Wikipedia for the Bessel ellipsoid is 299.1528153513233 not 299.1528128.

SEE: https://en.wikipedia.org/wiki/Bessel_ellipsoid
"""
const bessel = Ellipsoid(meter(6377397.155), 299.1528128)

"""
The International ellipsoid 1924 also known as the Hayford ellipsoid from
Vincenty 1975.

SEE: https://en.wikipedia.org/wiki/Hayford_ellipsoid
"""
const hayford = Ellipsoid(meter(6378388), 297.0)

"""
Clarke's 1866 ellipsoid approximated in metres. "Clarke actually defined his
1866 spheroid as a = 20,926,062 British feet, b = 20,855,121 British feet".

SEE: https://en.wikipedia.org/wiki/North_American_Datum
"""
const clarke = Ellipsoid(meter(6378206.4), 294.978698214)

"""
The ellipsoid used in Evaluation Direct and Inverse Geodetic Algorithms, by
Paul Delorme, Bedford Institute of Oceanography, Dartmouth, Nova Scotia,
Canada, 1978.
"""
const bedford_clarke = Ellipsoid(clarke.equatorial_r, 294.9786986)
