"""
    DMS(deg, min, sec)

An angle in degrees, minutes and seconds of arc.

The sign of a negative angle is carried by the first non-zero field, so
-0°1'0" is `DMS(0, -1, 0)` and -0°0'1" is `DMS(0, 0, -1)`.
"""
struct DMS
    deg::Int
    min::Int
    sec::Float64
end

DMS(d::Integer) = DMS(d, 0, 0.0)
DMS(d::Integer, m::Integer) = DMS(d, m, 0.0)

Base.:(==)(x::DMS, y::DMS) = x.deg == y.deg && x.min == y.min && x.sec == y.sec
Base.hash(x::DMS, h::UInt) = hash((x.deg, x.min, x.sec + 0.0), hash(:DMS, h))

"""
    DMS(x)

Converts an angle to degrees, minutes and seconds. The angle can be in any
angular unit, such as `u"rad"`, `u"°"`, `u"arcminute"` or `u"turn"`.
"""
function DMS(x::Deg)
    d = ustrip(x)
    dabs = abs(d)
    dd = floor(dabs)
    dfrac = dabs - dd
    mm = floor(dfrac * 60)
    mfrac = dfrac * 60 - mm
    ss = mfrac * 60

    di, mi = Int(dd), Int(mm)
    if d >= 0
        DMS(di, mi, ss)
    elseif di == 0 && mi == 0
        DMS(0, 0, -ss)
    elseif di == 0
        DMS(0, -mi, ss)
    else
        DMS(-di, mi, ss)
    end
end

DMS(x::Rad) = DMS(to_deg(x))
DMS(x::Unitful.DimensionlessQuantity) = DMS(deg(ustrip(uconvert(u"°", x))))

"True if any field of the angle is negative."
isnegative(x::DMS) = x.deg < 0 || x.min < 0 || x.sec < 0

function to_deg(x::DMS)
    s = isnegative(x) ? -1.0 : 1.0
    deg(s * (abs(x.deg) + abs(x.min) / 60 + abs(x.sec) / 3600))
end

to_rad(x::DMS) = to_rad(to_deg(x))

normalize(x::DMS) = DMS(normalize(to_deg(x)))
plus_minus_pi(x::DMS) = DMS(plus_minus_pi(to_deg(x)))

function plus_minus_half_pi(x::DMS)
    d = plus_minus_half_pi(to_deg(x))
    d === nothing ? nothing : DMS(d)
end

rotate(x::DMS, other::DMS) = DMS(rotate(to_deg(x), to_deg(other)))

"The normalized difference y - x, in the range 0 <= x < 360°."
diff_dms(x::DMS, y::DMS) = DMS(normalize(to_deg(y) - to_deg(x)))

"The smaller angle between x and y, in the range 0 <= x <= 180°."
function abs_diff_dms(x::DMS, y::DMS)
    d = diff_dms(x, y)
    ustrip(to_deg(d)) > 180 ? diff_dms(d, DMS(360)) : d
end

"""
    diff_dms180(x, y)

The normalized difference between x and the angle 180° on from y.

Reverse azimuths are often given in the direction of travel, from the arrival
point to the departure point, while other sources give them as the azimuth
from the departure point produced through the arrival point. The two
conventions differ by 180°.
"""
diff_dms180(x::DMS, y::DMS) = diff_dms(rotate(DMS(180), y), x)

"The smaller angle between x and the angle 180° on from y."
abs_diff_dms180(x::DMS, y::DMS) = abs_diff_dms(rotate(DMS(180), y), x)

function show_dms(x::DMS, sec::Function)
    sgn = isnegative(x) ? "-" : ""
    s = abs(x.sec)
    secs = s == 0 ? "0" : sec(s)
    string(sgn, abs(x.deg), "°", abs(x.min), "'", secs, "\"")
end

# The angle as 90°12'0.999" with the places applied to the seconds, so that
# 1°0'59.9" to 0 places is 1°0'60".
fixed(x::DMS, digits::Integer) = show_dms(x, s -> @sprintf("%.*f", digits, s))
fixed(x::DMS) = show_dms(x, format_float)

Base.show(io::IO, x::DMS) = print(io, fixed(x))

"""
    round(x::DMS; digits=0)

Rounds the seconds to the given number of decimal places, carrying into the
minutes and degrees, so that 25'59.9999999" rounded to 5 places is 26'0.00000"
rather than 25'60.00000".
"""
function Base.round(x::DMS; digits::Integer=0)
    neg = isnegative(x)
    scale = 10.0^digits

    d = abs(x.deg)
    m = abs(x.min)
    s = round(abs(x.sec) * scale, RoundNearestTiesAway) / scale

    if s >= 60
        s -= 60
        m += 1
    end
    if m >= 60
        m -= 60
        d += 1
    end

    if !neg
        DMS(d, m, s)
    elseif d == 0 && m == 0
        DMS(0, 0, -s)
    elseif d == 0
        DMS(0, -m, s)
    else
        DMS(-d, m, s)
    end
end
