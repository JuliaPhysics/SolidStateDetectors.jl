abstract type AbstractWorld{T, N} end

"""
    struct SSDInterval{T <: SSDFloat, L, R, BL, BR} <: IntervalSets.TypedEndpointsInterval{L,R,T}
        
Interval containing boundary conditions of left and right boundary as parametric type (`BL` and `BR`).

## Parametric types
* `T`: Precision type.
* `L`: Boundary type of the left endpoint.
* `R`: Boundary type of the right endpoint.
* `BL`: Boundary condition at the left endpoint.
* `BR`: Boundary condition at the right endpoint.

The boundary types of an `SSDInterval` can be `L, R ∈ {:closed, :open}`.

The boundary conditions of an `SSDInterval` can be
`BL, BR ∈ {:periodic, :reflecting, :infinite, :r0, :fixed}`.

## Fields
* `left::T`: Value of the left endpoint.
* `right::T`: Value of the right endpoint.
"""
struct SSDInterval{T <: SSDFloat, L, R, BL, BR} <: IntervalSets.TypedEndpointsInterval{L,R,T}
    left::T
    right::T
end

function get_boundary_types(int::SSDInterval{T, L, R, BL, BR}) where {T <:SSDFloat, L, R, BL, BR}
    return L, R, BL, BR
end

const boundary_condition_mapping = Dict{String, Symbol}(
    "r0" => :r0,
    "inf" => :infinite,
    "infinite" => :infinite,
    "fixed" => :fixed,
    "fix" => :fixed,
    "reflecting" => :reflecting,
    "periodic" => :periodic,
)

"""
    struct World{T <: SSDFloat, N, S} <: AbstractWorld{T, N} 
        
Definition of the finite volume on which a [`Simulation`](@ref) is performed.

## Parametric types
* `T`: Precision type.
* `N`: Dimensions of the world.
* `S`: Coordinate system (`Cartesian` or `Cylindrical`).
        
## Fields 
* `intervals::NTuple{N, SSDInterval{T}}`: A set of [`SSDInterval`](@ref) defining the dimensions of the world.
* `spacing_surface_refinement::NTuple{N, T}`: Grid spacing used for the refinement close to surfaces (`NaN` if not set).
* `surroundings_potential::T`: Potential of the surroundings (default `0`, grounded), towards which the electric potential
    decays at `:infinite` boundaries and to which it is fixed beyond `:fixed` boundaries.
    Set via `surroundings_potential` in the `grid` section of the configuration file, `calculate_electric_potential!(sim; surroundings_potential)`
    or `SolidStateDetectors.World(sim.world; surroundings_potential)`.
"""
struct World{T <: SSDFloat, N, S} <: AbstractWorld{T, N} 
    intervals::NTuple{N, SSDInterval{T}}
    spacing_surface_refinement::NTuple{N, T}
    surroundings_potential::T
    # Typed, so that `World{T, N, S}(int_1, int_2, int_3; kwargs...)` below is not caught by a default constructor
    World{T, N, S}(intervals::NTuple{N, SSDInterval{T}}, spacing_surface_refinement::NTuple{N, T}, surroundings_potential::T) where {T <: SSDFloat, N, S} =
        new{T, N, S}(intervals, spacing_surface_refinement, surroundings_potential)
end

function World{T, N, S}(intervals::Vararg{SSDInterval{T}, N}; spacing_surface_refinement::NTuple{N,T} = ntuple(i -> T(NaN), N), surroundings_potential::Real = 0) where {T <: SSDFloat, N, S}
    return World{T, N, S}(intervals, spacing_surface_refinement, T(surroundings_potential))
end

World{T, N, S}(intervals::NTuple{N, SSDInterval{T}}, spacing_surface_refinement::NTuple{N, T}; surroundings_potential::Real = 0) where {T <: SSDFloat, N, S} =
    World{T, N, S}(intervals, spacing_surface_refinement, T(surroundings_potential))

# Copy of `w` with a different potential of the surroundings.
World(w::World{T, N, S}; surroundings_potential::Real = w.surroundings_potential) where {T, N, S} =
    World{T, N, S}(w.intervals, w.spacing_surface_refinement, T(surroundings_potential))

# optional `surroundings_potential` in the `grid` section of the config file, in the units of `units.potential`; default 0 (grounded)
function _parse_surroundings_potential(::Type{T}, grid_dict::AbstractDict, input_units::NamedTuple)::T where {T}
    return haskey(grid_dict, "surroundings_potential") ? _parse_value(T, grid_dict["surroundings_potential"], input_units.potential) : T(0)
end

function World(T, dict::AbstractDict, input_units::NamedTuple)::World
    
    spacing_surface_refinement = if haskey(dict, "spacing_surface_refinement")
        ntuple(i -> _parse_value(T, dict["spacing_surface_refinement"][i], input_units.length), 3)
    else
        ntuple(i -> T(NaN), 3)
    end

    surroundings_potential = _parse_surroundings_potential(T, dict, input_units)
    
    if dict["coordinates"] == "cylindrical"
        return CylindricalWorld(T, dict["axes"], input_units; spacing_surface_refinement, surroundings_potential)
    elseif dict["coordinates"] == "cartesian"
        return CartesianWorld(T, dict["axes"], input_units; spacing_surface_refinement, surroundings_potential)
    else
        error("Gridtype must be \"cylindrical\" or \"cartesian\"")
    end
end

function IntervalSets.endpoints(int::SSDInterval{T, L, R, BL, BR}) where {T <:SSDFloat, L, R, BL, BR} # this defines width(::SSDInterval)
    (int.left, int.right) 
end

function get_interval_boundary_types(dict::AbstractDict)
    BL, BR = missing, missing
    if haskey(dict, "boundaries")
        if typeof(dict["boundaries"]) == String
            BL = boundary_condition_mapping[dict["boundaries"]]
            BR = boundary_condition_mapping[dict["boundaries"]]
        else
            BL = boundary_condition_mapping[dict["boundaries"]["left"]]
            BR = boundary_condition_mapping[dict["boundaries"]["right"]]
        end
    end
    if !ismissing(BL)
        if BL == :periodic || BR == :periodic
            if !(BL == :periodic && BR == :periodic) && !((BL == :periodic && BR == :reflecting) || (BL == :reflecting && BR == :periodic))
                throw(ConfigFileError("both or none endings must be \"periodic\" for an interval. Or, \"periodic\" and \"reflecting\" (for periodic behaviour plus mirror symmetry)."))
            end
        end
    end
    return BL, BR
end

function is_periodic_plus_mirror_symmetric(BL::Symbol, BR::Symbol)::Bool
    return (BL == :periodic && BR == :reflecting) || (BL == :reflecting && BR == :periodic) || (BL == :reflecting && BR == :reflecting)
end

function get_r_SSDInterval(T, dict, input_units::NamedTuple)
    if isa(dict, AbstractDict)
        from::T = 0 
        if "from" in keys(dict) @warn "ConfigFileWarning: \"from\" is not used in r-axis. It is fixed to 0." end
        to::T = "to" in keys(dict) ? _parse_value(T, dict["to"], input_units.length) : throw(ConfigFileError("No \"to\" given for r-axis."))
        if from < 0 throw(ConfigFileError("left boundary of r-axis cannot be negative.")) end 
        if to < 0 throw(ConfigFileError("right boundary of r-axis cannot be negative.")) end 
        L, BL = :closed, :r0
        R, BR = :closed, :infinite
        if "boundaries" in keys(dict)
            BR = boundary_condition_mapping[dict["boundaries"]]
        end      
        return SSDInterval{T, L, R, BL, BR}(from, to)
    else
        SSDInterval{T, :closed, :closed, :r0, :infinite}(0, _parse_value(T, dict, input_units.length))
    end
end
function get_φ_SSDInterval(T, dict::AbstractDict, input_units::NamedTuple)
    if haskey(dict, "phi")
        dp = dict["phi"]
        from::T = "from" in keys(dp) ?  _parse_value(T, dp["from"], input_units.angle) : T(0)
        to::T = "to" in keys(dp) ? _parse_value(T, dp["to"], input_units.angle) : T(2π)
        if to < from 
            throw(ConfigFileError("The φ interval of the world has a right endpoint smaller than the left endpoint"))
        end
        Δφ::T = to - from
        L = :closed
        R = :open
        BL = :periodic
        BR = :periodic
        cfBL, cfBR = get_interval_boundary_types(dp)
        if !ismissing(cfBL) BL = cfBL; BR = cfBR; end
        if from == to # 2D
            L = :closed; R = :closed;
            BL = :reflecting; BR = :reflecting
        elseif is_periodic_plus_mirror_symmetric(BL, BR)
            L = :closed; R = :closed;
            BL = :reflecting; BR = :reflecting
            # A double-reflecting interval needs to be expandable to π
            if !(round(T(π) / Δφ) * Δφ ≈ T(π)) 
                throw(ConfigFileError("The double-reflecting φ interval of the world cannot be expanded to π"))
            end
        elseif BL == :periodic && BR == :periodic && !(round(T(2π) / Δφ) * Δφ ≈ T(2π))
            # A double-reflecting interval needs to be expandable to 2π
            throw(ConfigFileError("The double-periodic φ interval of the world cannot be expanded to 2π"))
        end 
        return SSDInterval{T, L, R, BL, BR}(from, to)
    else
        return SSDInterval{T, :closed, :open, :periodic, :periodic}(T(0), T(2π))
    end
end

function get_cartesian_SSDInterval(T, dict::AbstractDict, input_units::NamedTuple)
    from::T = "from" in keys(dict) ? _parse_value(T, dict["from"], input_units.length) : 0
    to = "to" in keys(dict) ? _parse_value(T, dict["to"], input_units.length) : throw(ConfigFileError("No \"to\" given for z-axis."))
    L = :closed
    R = :closed
    BL, BR = :infinite, :infinite
    cfBL, cfBR = get_interval_boundary_types(dict)
    if !ismissing(cfBL) BL = cfBL; BR = cfBR; end
    if BL == BR == :periodic
        L = :closed; R = :open
    end
    return SSDInterval{T, L, R, BL, BR}(from, to)
end

function CylindricalWorld(T, dict::AbstractDict, input_units::NamedTuple; kwargs...)::World
    r_int = get_r_SSDInterval(T, dict["r"], input_units)
    φ_int = get_φ_SSDInterval(T, dict, input_units)
    z_int = get_cartesian_SSDInterval(T, dict["z"], input_units)
    return World{T, 3, Cylindrical}( r_int, φ_int, z_int; kwargs... )
end


function CartesianWorld(T, dict::AbstractDict, input_units::NamedTuple; kwargs...)::World
    x_int = get_cartesian_SSDInterval(T, dict["x"], input_units)
    y_int = get_cartesian_SSDInterval(T, dict["y"], input_units)
    z_int = get_cartesian_SSDInterval(T, dict["z"], input_units)
    return World{T, 3, Cartesian}( x_int, y_int, z_int; kwargs...)
end

function CartesianWorld(xl::T, xr::T, yl::T, yr::T, zl::T, zr::T; kwargs...)::World where {T <: SSDFloat}
    Δx::T = (xr - xl) / 10
    Δy::T = (yr - yl) / 10
    Δz::T = (zr - zl) / 10
    x_int = SSDInterval{T, :closed, :closed, :infinite, :infinite}(xl - Δx, xr + Δx)
    y_int = SSDInterval{T, :closed, :closed, :infinite, :infinite}(yl - Δy, yr + Δy)
    z_int = SSDInterval{T, :closed, :closed, :infinite, :infinite}(zl - Δz, zr + Δz)
    return World{T, 3, Cartesian}( x_int, y_int, z_int; kwargs... )
end

function CylindricalWorld(r_max::T, zl::T, zr::T; kwargs...)::World where {T <: SSDFloat}
    r_int = SSDInterval{T, :closed, :closed, :r0, :infinite}(T(0), abs(r_max * T(1.1)))
    φ_int = SSDInterval{T, :closed, :open, :periodic, :periodic}(T(0), T(2π))
    Δz::T = zr - zl
    z_int = SSDInterval{T, :closed, :closed, :infinite, :infinite}(zl - (Δz / 10), zr + (Δz / 10))
    return World{T, 3, Cylindrical}( r_int, φ_int, z_int; kwargs... )
end

function World(::Type{Cylindrical}, limits::NTuple{6, T}; kwargs...)::World where {T <: SSDFloat}
    return CylindricalWorld(limits[2], limits[5], limits[6]; kwargs...)
end
function World(::Type{Cartesian}, limits::NTuple{6, T}; kwargs...)::World where {T <: SSDFloat}
    return CartesianWorld(limits...; kwargs...)
end

function max_tick_distance_default(w::World{T, 3, Cylindrical}; n = 50) where {T}
    Δw = width.(w.intervals)
    return max(Δw[1], Δw[3]) * internal_length_unit / n
end
function max_tick_distance_default(w::World{T, 3, Cartesian}; n = 50) where {T}
    Δw = width.(w.intervals)
    return max(Δw...) * internal_length_unit / n
end
