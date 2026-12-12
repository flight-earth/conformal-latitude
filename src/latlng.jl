"""
    LatLng(lat, lng)

A point on the earth with latitude and longitude held in radians. It can be
made from a pair of angles in radians, in degrees or as `DMS`.
"""
struct LatLng
    lat::Rad
    lng::Rad
    LatLng(lat::Rad, lng::Rad) = new(lat, lng)
end

LatLng(lat::Deg, lng::Deg) = LatLng(to_rad(lat), to_rad(lng))
LatLng(lat::DMS, lng::DMS) = LatLng(to_rad(lat), to_rad(lng))

"The latitude and longitude in decimal degrees."
to_deg(x::LatLng) = (to_deg(x.lat), to_deg(x.lng))

"The latitude and longitude in degrees, minutes and seconds."
DMS(x::LatLng) = (DMS(x.lat), DMS(x.lng))

# The point in decimal degrees as (51.5007°, -0.1246°).
function Base.show(io::IO, x::LatLng)
    lat, lng = to_deg(x)
    print(io, "(", fixed(lat), ", ", fixed(lng), ")")
end
