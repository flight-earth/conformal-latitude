# Conformal Latitude

![julia](https://github.com/flight-earth/conformal-latitude/workflows/julia/badge.svg)

Geodesy problems and their solutions, in Julia.

Here are solutions to the direct and inverse geodesy problems using the
[haversine formula](https://en.wikipedia.org/wiki/Haversine_formula) on the
sphere and [Vincenty's formulae](https://en.wikipedia.org/wiki/Vincenty%27s_formulae)
on the ellipsoid as models of the Earth. It is a port of the geodesy packages of
[flight-earth](https://github.com/flight-earth/flight-earth), which has siblings
in F#, Rust, Koka, Lean 4, OCaml, Go, C++ and Unison.

## The Package

There is one module, `ConformalLatitude`.

| Source | What it has |
| --- | --- |
| `src/units.jl` | Radians, degrees and metres as `Rad`, `Deg` and `Meter`. Normalizing angles to `0 <= x < 360°`, `-180° <= x <= 180°` and `-90° <= x <= 90°`. |
| `src/dms.jl` | Degrees, minutes and seconds as `DMS`. Differences between angles. |
| `src/latlng.jl` | A point as a latitude and longitude in radians, `LatLng`. |
| `src/earth.jl` | The mean radius of the spherical earth and the WGS84, NAD83, Bessel, Hayford and Clarke ellipsoids. |
| `src/geodesy.jl` | The direct and inverse problems and their solutions, and errors. |
| `src/haversines.jl` | Direct and inverse solutions on the sphere with `Haversines`. |
| `src/vincenty.jl` | Direct and inverse solutions on the ellipsoid with `Vincenty`. |
| `src/published/vincenty1975.jl` | The five lines from Vincenty's 1975 paper with checks against them, in the submodule `Vincenty1975`. |

The direct or forward problem is to find the arrival point and the azimuth
there given a departure point, an azimuth and a distance. The inverse or
reverse problem is to find the distance and the azimuths at both ends given the
departure and arrival points.

```julia
struct DirectProblem
    x::LatLng   # The departure point.
    az1::Rad    # The azimuth from the departure point.
    s::Meter    # The distance to the arrival point.
end

struct DirectSolution
    y::LatLng                # The arrival point.
    az2::Union{Rad,Nothing}  # The azimuth at the arrival point, if known.
end

struct InverseProblem
    x::LatLng  # The departure point.
    y::LatLng  # The arrival point.
end

struct InverseSolution
    s::Meter                 # The distance between the departure and arrival points.
    az1::Rad                 # The azimuth at the departure point.
    az2::Union{Rad,Nothing}  # The azimuth at the arrival point, if known.
end
```

The same functions solve the problems on either model of the Earth, picking
the solution by the type of their first argument.

```julia
julia> using ConformalLatitude

julia> london = LatLng(deg(51.5007), deg(-0.1246));

julia> newyork = LatLng(deg(40.6892), deg(-74.0445));

julia> inverse(Haversines(), InverseProblem(london, newyork))
(s=5574840.457, az1=-71.66°, az2=231.19°)

julia> inverse(Vincenty(wgs84), InverseProblem(london, newyork))
(s=5589857.368, az1=-71.62°, az2=-128.78°)

julia> distance(Vincenty(hayford), london, newyork)
5.590114510882142e6 m
```

A problem without a solution throws a `GeodesyError`: a `LatitudeError` for a
latitude outside -90° .. 90°, an `AntipodalError` for points that are antipodal
or nearly so and a `ConvergenceError` if an iteration does not settle.

## Units

`Rad`, `Deg` and `Meter` are `Float64` quantities from
[Unitful](https://github.com/JuliaPhysics/Unitful.jl) with the unit in the
type, so they cost nothing at runtime and a length cannot be passed for an
angle. Make them with `rad(x)`, `deg(x)` and `meter(x)` or with Unitful's own
`1.0u"rad"`, `1.0u"°"` and `1.0u"m"`.
[UnitfulAngles](https://github.com/yakir12/UnitfulAngles.jl) adds further
angular units, such as `u"arcminute"` and `u"arcsecond"`.

Unitful treats angles as dimensionless, so adding degrees to radians or to a
bare number is not an error there. The structs and functions here ask for
`Rad` or `Deg` by name to guard against that.

## Building and Testing

```
$ julia --version
julia version 1.13.5
$ julia --project -e 'using Pkg; Pkg.test()'
```

## Running

The program finds the distance from Big Ben, London to the Statue of Liberty,
New York on the sphere and then checks the solutions on the ellipsoid against
the distances and azimuths that Vincenty published in 1975 in "Direct and
Inverse Solutions of Geodesics on the Ellipsoid with Applications of Nested
Equations", each line on its own ellipsoid and within his own reported errors.

```
$ julia --project examples/main.jl
London: (51.5007°, -0.1246°)
New York: (40.6892°, -74.0445°)
Distance LON -> NYC: 5574840.457
Inverse Solution LON NYC (s=5574840.457, az1=-71.66°, az2=231.19°)
DMS: 90°12'0.999"
Vincenty 1975 Published Data Checks
R=6377397.155, 1/ƒ=299.1528128
R=6378388, 1/ƒ=297
R=6378388, 1/ƒ=297
R=6378388, 1/ƒ=297
R=6378388, 1/ƒ=297
Inverse Problem of Geodesy
(55°45'0", 0°0'0") to (-33°26'0", 108°13'0") = 14110526.170 ± 0.404mm: ok
(55°45'0", 0°0'0") to (-33°26'0", 108°13'0") -> 96°36'8.79960" ± 0°0'0.016667" (96°36'8.79960"): ok
(55°45'0", 0°0'0") to (-33°26'0", 108°13'0") <- 137°52'22.01454" ± 0°0'0.016667" (137°52'22.01453"): ok
(37°19'54.95367", 0°0'0") to (26°7'42.83946", 41°28'35.50729") = 4085966.703 ± 0.387mm: ok
(37°19'54.95367", 0°0'0") to (26°7'42.83946", 41°28'35.50729") -> 95°27'59.63089" ± 0°0'0.016667" (95°27'59.63089"): ok
(37°19'54.95367", 0°0'0") to (26°7'42.83946", 41°28'35.50729") <- 118°5'58.96161" ± 0°0'0.016667" (118°5'58.96161"): ok
(35°16'11.24862", 0°0'0") to (67°22'14.77638", 137°47'28.31435") = 8084823.839 ± 0.703mm: ok
(35°16'11.24862", 0°0'0") to (67°22'14.77638", 137°47'28.31435") -> 15°44'23.74850" ± 0°0'0.016667" (15°44'23.74850"): ok
(35°16'11.24862", 0°0'0") to (67°22'14.77638", 137°47'28.31435") <- 144°55'39.92147" ± 0°0'0.016667" (144°55'39.92147"): ok
(1°0'0", 0°0'0") to (-0°59'53.83076", 179°17'48.02997") = 19960000.000 ± 0.197mm: ok
(1°0'0", 0°0'0") to (-0°59'53.83076", 179°17'48.02997") -> 89°0'0" ± 0°0'0.016667" (88°59'59.99897"): ok
(1°0'0", 0°0'0") to (-0°59'53.83076", 179°17'48.02997") <- 91°0'6.11733" ± 0°0'0.016667" (91°0'6.11836"): ok
(1°0'0", 0°0'0") to (1°1'15.18952", 179°46'17.84244") = 19780006.558 ± 0.787mm: ok
(1°0'0", 0°0'0") to (1°1'15.18952", 179°46'17.84244") -> 4°59'59.99995" ± 0°0'0.016667" (4°59'59.99995"): ok
(1°0'0", 0°0'0") to (1°1'15.18952", 179°46'17.84244") <- 174°59'59.88481" ± 0°0'0.016667" (174°59'59.88480"): ok
Direct Problem of Geodesy
(55°45'0", 0°0'0") 96°36'8.79960" 14110526.170 = (-33°26'0", 108°13'0") ± 0.800mm: ok
(55°45'0", 0°0'0") to (-33°26'0", 108°13'0") -> 137°52'22.01454" ± 0°0'0.016667" (137°52'22.01453"): ok
(37°19'54.95367", 0°0'0") 95°27'59.63089" 4085966.703 = (26°7'42.83946", 41°28'35.50729") ± 0.800mm: ok
(37°19'54.95367", 0°0'0") to (26°7'42.83946", 41°28'35.50729") -> 118°5'58.96161" ± 0°0'0.016667" (118°5'58.96161"): ok
(35°16'11.24862", 0°0'0") 15°44'23.74850" 8084823.839 = (67°22'14.77638", 137°47'28.31435") ± 0.800mm: ok
(35°16'11.24862", 0°0'0") to (67°22'14.77638", 137°47'28.31435") -> 144°55'39.92147" ± 0°0'0.016667" (144°55'39.92150"): ok
(1°0'0", 0°0'0") 89°0'0" 19960000.000 = (-0°59'53.83076", 179°17'48.02997") ± 0.800mm: ok
(1°0'0", 0°0'0") to (-0°59'53.83076", 179°17'48.02997") -> 91°0'6.11733" ± 0°0'0.016667" (91°0'6.11733"): ok
(1°0'0", 0°0'0") 4°59'59.99995" 19780006.558 = (1°1'15.18952", 179°46'17.84244") ± 0.800mm: ok
(1°0'0", 0°0'0") to (1°1'15.18952", 179°46'17.84244") -> 174°59'59.88481" ± 0°0'0.016667" (174°59'59.88481"): ok
```

## License

```
Copyright © Phil de Joux 2017-2026
Copyright © Block Scope Limited 2017-2026
```

This software is subject to the terms of the Mozilla Public License, v2.0. If
a copy of the MPL was not distributed with this file, you can obtain one at
http://mozilla.org/MPL/2.0/.
