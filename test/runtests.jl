using ConformalLatitude
using Test
using Unitful
using UnitfulAngles

@testset "ConformalLatitude" begin
    include("test_units.jl")
    include("test_dms.jl")
    include("test_earth.jl")
    include("test_geodesy.jl")
    include("test_haversines.jl")
    include("test_vincenty.jl")
    include("test_vincenty1975.jl")
end
