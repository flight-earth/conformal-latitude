# Angular and length units with conversions between them and the
# normalization of angles.

"An angle in radians, a `Float64` with the unit in its type."
const Rad = typeof(1.0u"rad")

"An angle in degrees, a `Float64` with the unit in its type."
const Deg = typeof(1.0u"°")

"A length in metres, a `Float64` with the unit in its type."
const Meter = typeof(1.0u"m")

"`rad(x)` is `x` radians."
rad(x::Real) = Float64(x) * u"rad"

"`deg(x)` is `x` degrees."
deg(x::Real) = Float64(x) * u"°"

"`meter(x)` is `x` metres."
meter(x::Real) = Float64(x) * u"m"

"""
    to_rad(x)

Converts an angle to radians. From degrees this is `x * (π / 180)`, the same
arithmetic as the sibling ports so that results agree to the last bit.
"""
to_rad(x::Rad) = x
to_rad(x::Deg) = rad(ustrip(x) * (π / 180))

"""
    to_deg(x)

Converts an angle to degrees. From radians this is `x * (180 / π)`.
"""
to_deg(x::Deg) = x
to_deg(x::Rad) = deg(ustrip(x) * (180 / π))

iseven_float(x::Float64) = rem(abs(x), 2.0) == 0

"""
    normalize(x)

Brings the angle into the range 0 <= x < 360°.
"""
function normalize(d::Deg)
    x = rem(ustrip(d), 360.0)
    if x == 0
        deg(0)
    elseif x < 0
        deg(360 + x)
    else
        deg(x)
    end
end

normalize(r::Rad) = to_rad(normalize(to_deg(r)))

"""
    plus_minus_pi(x)

Brings the angle into the range -180° <= x <= 180°.
"""
function plus_minus_pi(d::Deg)
    x = ustrip(d)
    isnan(x) && return d

    a = abs(x)
    n = floor(a / 180)
    r = a - n * 180
    m = sign(x)

    if r == 0
        return iseven_float(n) ? deg(0) : deg(m * 180)
    end

    mr = m * r
    if iseven_float(n)
        deg(mr)
    elseif x >= 0
        deg(mr - 180)
    else
        deg(mr + 180)
    end
end

plus_minus_pi(r::Rad) = to_rad(plus_minus_pi(to_deg(r)))

"""
    plus_minus_half_pi(x)

Brings the angle into the range -90° <= x <= 90°, or is `nothing` if the angle
is outside that range after being brought into the range -180° <= x <= 180°.
"""
function plus_minus_half_pi(d::Deg)
    x = plus_minus_pi(d)
    -90 <= ustrip(x) <= 90 ? x : nothing
end

function plus_minus_half_pi(r::Rad)
    d = plus_minus_half_pi(to_deg(r))
    d === nothing ? nothing : to_rad(d)
end

"""
    rotate(x, other)

Adds the other angle and normalizes the result.
"""
rotate(x::Deg, other::Deg) = normalize(x + other)
rotate(x::Rad, other::Rad) = normalize(x + other)

"""
    format_float(x)

Formats a float in plain decimal notation with the fewest digits needed to
represent it exactly, never in exponent form and with no trailing `.0`.
"""
function format_float(x::Float64)
    isfinite(x) || return string(x)

    s = string(abs(x))
    mantissa, exponent = if occursin('e', s)
        m, e = split(s, 'e')
        m, parse(Int, e)
    else
        s, 0
    end
    whole, frac = occursin('.', mantissa) ? split(mantissa, '.') : (mantissa, "")

    digits = whole * frac
    point = length(whole) + exponent
    if point <= 0
        digits = "0"^(1 - point) * digits
        point = 1
    elseif point > length(digits)
        digits *= "0"^(point - length(digits))
    end

    whole = lstrip(digits[1:point], '0')
    frac = rstrip(digits[point+1:end], '0')
    isempty(whole) && (whole = "0")

    sgn = signbit(x) ? "-" : ""
    isempty(frac) ? sgn * whole : sgn * whole * "." * frac
end

"""
    fixed(x, digits)

Formats a quantity with a fixed number of decimal places: degrees with a
trailing degree sign as `1.23°`, metres as a bare number and `DMS` with the
places applied to the seconds.
"""
fixed(d::Deg, digits::Integer) = @sprintf("%.*f°", digits, ustrip(d))
fixed(r::Rad, digits::Integer) = fixed(to_deg(r), digits)
fixed(m::Meter, digits::Integer) = @sprintf("%.*f", digits, ustrip(m))

"""
    fixed(x)

Formats a quantity with the fewest digits needed: degrees as `51.5007°` and
metres as `1.5m`.
"""
fixed(d::Deg) = format_float(ustrip(d)) * "°"
fixed(r::Rad) = fixed(to_deg(r))
fixed(m::Meter) = format_float(ustrip(m)) * "m"
