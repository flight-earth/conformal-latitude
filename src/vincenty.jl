# Solutions to the problems of geodesy on the ellipsoid using Vincenty's
# formulae.
#
# Direct and Inverse Solutions of Geodesics on the Ellipsoid with Applications
# of Nested Equations, Survey Review XXII, 176, T. Vincenty, April 1975.
#
# Symbol reference from Vincenty's paper.
#
#   a, b   = major and minor semiaxes of the ellipsoid
#   f      = flattening (a - b) / a
#   Φ      = geodetic latitude, positive north of the equator
#   L      = difference in longitude, positive east
#   s      = length of the geodesic
#   α₁, α₂ = azimuths of the geodesic, clockwise from the north: α₂ in the direction P₁ P₂ produced
#   α      = azimuth of the geodesic at the equator
#   U      = reduced latitude, defined by tan U = (1 - f) tan Φ
#   λ      = difference in longitude on an auxiliary sphere
#   σ      = angular distance P₁ P₂, on the sphere
#   σ1     = angular distance on the sphere from the equator to P₁
#   σm     = angular distance on the sphere from the equator to the midpoint of the line
#
# SEE: https://en.wikipedia.org/wiki/Vincenty%27s_formulae

"""
    Vincenty(ellipsoid=wgs84, accuracy=1e-12)

Solves the problems of geodesy on the ellipsoid using Vincenty's formulae,
with `accuracy` the tolerance in radians at which the iterations stop.
"""
struct Vincenty <: GeodesyMethod
    ellipsoid::Ellipsoid
    accuracy::Float64
end

"The accuracy used when a solution is not given one."
const default_accuracy = 1e-12

Vincenty(e::Ellipsoid) = Vincenty(e, default_accuracy)
Vincenty() = Vincenty(wgs84)

# Bounds the iterative solutions so that they always terminate.
const max_iterations = 1000

# cos(2σ1 + σ), the cosine of twice the angular distance from the equator to
# the midpoint of the line.
cos2σm(σ1, σ) = cos(2 * σ1 + σ)

# Vincenty's A from equation (3).
coef_a(u²) = 1 + u² / 16384 * (4096 + u² * (-768 + u² * (320 - 175 * u²)))

# Vincenty's B from equation (4).
coef_b(u²) = u² / 1024 * (256 + u² * (-128 + u² * (74 - 47 * u²)))

# Vincenty's C from equation (10).
coef_c(f, cos²α) = f / 16 * cos²α * (4 + f * (4 - 3 * cos²α))

# Vincenty's Δσ from equation (6).
function delta_sigma(B, sinσ, cosσ, sin²σ, cos2σm, cos²2σm)
    B * sinσ * (cos2σm + B / 4 * (cosσ * (-1 + 2 * cos²2σm) -
                                  B / 6 * cos2σm * (-3 + 4 * sin²σ) * (-3 + 4 * cos²2σm)))
end

# The reduced latitude on the auxiliary sphere, tan U = (1 - f) tan Φ.
aux_lat(f, φ) = atan((1 - f) * tan(φ))

# Iterates σ until the change is within tolerance.
function iterate_angular_distance(tolerance, A, B, s, b, σ1, σ)
    for _ in 1:max_iterations
        c = cos2σm(σ1, σ)
        sinσ, cosσ = sincos(σ)
        Δσ = delta_sigma(B, sinσ, cosσ, sinσ^2, c, c^2)
        σ′ = s / (b * A) + Δσ

        abs(σ - σ′) < tolerance && return σ
        σ = σ′
    end
    throw(ConvergenceError())
end

"""
    direct_unchecked(v::Vincenty, p::DirectProblem) -> DirectSolution

Solves the direct problem with the input latitude unchecked and the longitude
not normalized.
"""
function direct_unchecked(v::Vincenty, p::DirectProblem)
    φ1, L1 = ustrip(p.x.lat), ustrip(p.x.lng)
    α1 = ustrip(p.az1)
    s = ustrip(p.s)

    e = v.ellipsoid
    a = ustrip(e.equatorial_r)
    b = ustrip(polar_r(e))
    f = flattening(e)

    # Initial setup
    U1 = aux_lat(f, φ1)
    sinU1, cosU1 = sincos(U1)
    sinα1, cosα1 = sincos(α1)
    σ1 = atan(tan(U1), cosα1)

    sinα = cosU1 * sinα1
    sin²α = sinα^2
    cos²α = 1 - sin²α

    u² = cos²α * (a^2 - b^2) / b^2
    A = coef_a(u²)
    B = coef_b(u²)

    # Solution
    σ = iterate_angular_distance(v.accuracy, A, B, s, b, σ1, s / (b * A))
    sinσ, cosσ = sincos(σ)

    vv = sinU1 * cosσ + cosU1 * sinσ * cosα1

    j = sinU1 * sinσ - cosU1 * cosσ * cosα1
    j′ = -sinU1 * sinσ + cosU1 * cosσ * cosα1

    w = (1 - f) * sqrt(sin²α + j^2)
    φ2 = atan(vv, w)
    λ = atan(sinσ * sinα1, cosU1 * cosσ - sinU1 * sinσ * cosα1)
    C = coef_c(f, cos²α)

    c = cos2σm(σ1, σ)
    y = c + C * cosσ * (-1 + 2 * c^2)
    x = σ + C * sinσ * y
    L = λ - (1 - C) * f * sinα * x
    L2 = L1 + L

    DirectSolution(LatLng(rad(φ2), rad(L2)), atan(u"rad", sinα, j′))
end

# Rejects latitudes outside -90° .. 90° and brings longitudes into the range
# -180° .. 180°.
function normalize_latlng(x::LatLng)
    lat = plus_minus_half_pi(x.lat)
    lat === nothing && throw(LatitudeError(x.lat))
    LatLng(lat, plus_minus_pi(x.lng))
end

# Solves the direct problem with the input latitude rejected outside the range
# -90° .. 90°, the longitude normalized to -180° .. 180° and the azimuth
# normalized to 0° .. 360°.
function direct(v::Vincenty, p::DirectProblem)
    direct_unchecked(v, DirectProblem(normalize_latlng(p.x), normalize(p.az1), p.s))
end

# Brings the longitude into the range 0 .. 2π with a floored modulo, so that
# -π/2 becomes 3π/2.
function normalize_lng(lng::Float64)
    x = rem(lng, 2π)
    x < 0 ? x + 2π : x
end

# Solves the inverse problem with the inputs unchecked.
#
# Throws an AntipodalError when λ leaves the range -π .. π, as happens with
# antipodal or nearly antipodal points, and a ConvergenceError when the
# iteration does not settle.
function inverse(v::Vincenty, p::InverseProblem)
    φ1, L1 = ustrip(p.x.lat), ustrip(p.x.lng)
    φ2, L2 = ustrip(p.y.lat), ustrip(p.y.lng)

    e = v.ellipsoid
    a = ustrip(e.equatorial_r)
    b = ustrip(polar_r(e))
    f = flattening(e)

    U1 = aux_lat(f, φ1)
    U2 = aux_lat(f, φ2)

    L = L2 - L1
    if abs(L) > π
        L = normalize_lng(L2) - normalize_lng(L1)
    end

    sinU1, cosU1 = sincos(U1)
    sinU2, cosU2 = sincos(U2)
    sinU1sinU2 = sinU1 * sinU2
    cosU1cosU2 = cosU1 * cosU2

    λ = L
    for _ in 1:max_iterations
        abs(λ) > π && throw(AntipodalError())

        sinλ, cosλ = sincos(λ)

        # WARNING: The sign of numerator and denominator are important in
        # atan. The sign of each term below follows Vincenty's 1975 paper. By
        # contrast Delorme's 1978 paper "Evaluation Direct and Inverse
        # Geodetic Algorithms" has the signs of i' and j' reversed.
        i′ = cosU1 * sinλ
        j′ = -sinU1 * cosU2 + cosU1 * sinU2 * cosλ

        i = cosU2 * sinλ
        j = cosU1 * sinU2 - sinU1 * cosU2 * cosλ

        sin²σ = i^2 + j^2
        sinσ = sqrt(sin²σ)
        cosσ = sinU1sinU2 + cosU1cosU2 * cosλ

        σ = atan(sinσ, cosσ)

        sinα = cosU1cosU2 * sinλ / sinσ
        cos²α = 1 - sinα^2
        C = coef_c(f, cos²α)
        u² = cos²α * (a^2 - b^2) / b^2

        # NOTE: Start and end points on the equator, cos²α = 0.
        c = cos²α == 0 ? 0.0 : cosσ - 2 * sinU1sinU2 / cos²α

        A = coef_a(u²)
        B = coef_b(u²)

        Δσ = delta_sigma(B, sinσ, cosσ, sin²σ, c, c^2)

        x = c + C * cosσ * (-1 + 2 * c^2)
        λ′ = L + (1 - C) * f * sinα * (σ + C * sinσ * x)

        if abs(λ - λ′) >= v.accuracy
            λ = λ′
            continue
        end

        return InverseSolution(meter(b * A * (σ - Δσ)), atan(u"rad", i, j), atan(u"rad", i′, j′))
    end

    throw(ConvergenceError())
end

# Solves the inverse problem, short-circuiting coincident points.
function inverse_coincident(v::Vincenty, p::InverseProblem)
    p.x == p.y ? InverseSolution(meter(0), rad(0), rad(π)) : inverse(v, p)
end

# The distance between two points on the ellipsoid.
#
# Latitudes outside -90° .. 90° are an error and longitudes are normalized to
# -180° .. 180° before solving the inverse problem.
function distance(v::Vincenty, x::LatLng, y::LatLng)
    inverse_coincident(v, InverseProblem(normalize_latlng(x), normalize_latlng(y))).s
end

azimuth_fwd(v::Vincenty, x::LatLng, y::LatLng) = inverse_coincident(v, InverseProblem(x, y)).az1

function azimuth_rev(v::Vincenty, x::LatLng, y::LatLng)
    inverse_coincident(v, InverseProblem(x, y)).az2::Rad
end
