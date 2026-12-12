# Solutions to the problems of geodesy on the sphere using the haversine
# formula.
#
# SEE: https://en.wikipedia.org/wiki/Haversine_formula
# SEE: https://www.movable-type.co.uk/scripts/latlong.html

"""
    Haversines(sphere=earth_sphere)

Solves the problems of geodesy on the sphere using the haversine formula.
"""
struct Haversines <: GeodesyMethod
    sphere::Sphere
end

Haversines() = Haversines(earth_sphere)

# hav(θ) = sin²(θ/2).
haversine(θ::Float64) = sin(θ / 2)^2

# hav(Δφ) + cos φ₁ cos φ₂ hav(Δλ).
function a_of_haversine(x::LatLng, y::LatLng)
    φ1, λ1 = ustrip(x.lat), ustrip(x.lng)
    φ2, λ2 = ustrip(y.lat), ustrip(y.lng)
    haversine(φ2 - φ1) + cos(φ1) * cos(φ2) * haversine(λ2 - λ1)
end

# The great circle distance between two points on the sphere.
function distance(h::Haversines, x::LatLng, y::LatLng)
    h.sphere.radius * (2 * asin(sqrt(a_of_haversine(x, y))))
end

# The initial bearing from x towards y, in the range -π .. π.
function azimuth_fwd(::Haversines, x::LatLng, y::LatLng)
    φ1, λ1 = ustrip(x.lat), ustrip(x.lng)
    φ2, λ2 = ustrip(y.lat), ustrip(y.lng)
    Δλ = λ2 - λ1
    xx = sin(Δλ) * cos(φ2)
    yy = cos(φ1) * sin(φ2) - sin(φ1) * cos(φ2) * cos(Δλ)
    atan(u"rad", xx, yy)
end

# The bearing at y from x, in the direction x to y produced, in the range
# 0 .. 2π.
azimuth_rev(h::Haversines, x::LatLng, y::LatLng) = azimuth_fwd(h, y, x) + rad(π)

function direct(h::Haversines, p::DirectProblem)
    φ1, λ1 = ustrip(p.x.lat), ustrip(p.x.lng)
    α1 = ustrip(p.az1)
    δ = p.s / h.sphere.radius

    φ2 = asin(sin(φ1) * cos(δ) + cos(φ1) * sin(δ) * cos(α1))
    λ2 = λ1 + atan(sin(α1) * sin(δ) * cos(φ1), cos(δ) - sin(φ1) * sin(φ2))

    y = LatLng(rad(φ2), rad(λ2))
    DirectSolution(y, normalize(azimuth_rev(h, p.x, y)))
end

function inverse(h::Haversines, p::InverseProblem)
    InverseSolution(distance(h, p.x, p.y), azimuth_fwd(h, p.x, p.y), azimuth_rev(h, p.x, p.y))
end
