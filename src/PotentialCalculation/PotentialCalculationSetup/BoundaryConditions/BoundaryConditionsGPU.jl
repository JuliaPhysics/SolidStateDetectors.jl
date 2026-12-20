# This file is a part of SolidStateDetectors.jl, licensed under the MIT License (MIT).

# GPU boundary-condition path: the CPU implementation applies the ghost-face
# updates as ~10 view broadcasts per red-black color, whose per-call host
# overhead dominates the GPU iteration loop. Here each face update is encoded
# as (active, source index, factor) with ghost = factor * pot[source] and all
# six faces are applied by one kernel launch per color.
#
# The op tables below are 1:1 transcriptions of the broadcast methods in
# BoundaryConditionsCylindrical.jl / BoundaryConditionsCartesian.jl.
# Ghost entries with more than one ghost coordinate are never read by the SOR
# stencil, so the faces may be applied concurrently.

const _GhostFaceOp{T} = Tuple{Bool, Int, T}
_no_ghost_op(::Type{T}) where {T} = (false, 1, one(T))

# faces of the compressed (red-black) dimension: neighbors sit at rows 2 / end-1
_ghost_ops_compressed(::DiscreteAxis{T, :fixed, :fixed}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), _no_ghost_op(T))
_ghost_ops_compressed(::DiscreteAxis{T, :infinite, :infinite}, n::Int, gbf) where {T} =
    ((true, 2, gbf[1]), (true, n - 1, gbf[2]))
_ghost_ops_compressed(::DiscreteAxis{T, :fixed, :infinite}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), (true, n - 1, gbf[2]))
_ghost_ops_compressed(::DiscreteAxis{T, :infinite, :fixed}, n::Int, gbf) where {T} =
    ((true, 2, gbf[1]), _no_ghost_op(T))
_ghost_ops_compressed(::DiscreteAxis{T, :infinite, :reflecting}, n::Int, gbf) where {T} =
    ((true, 2, gbf[1]), (true, n - 1, one(T)))
_ghost_ops_compressed(::DiscreteAxis{T, :reflecting, :infinite}, n::Int, gbf) where {T} =
    ((true, 2, one(T)), (true, n - 1, gbf[2]))
_ghost_ops_compressed(::DiscreteAxis{T, :reflecting, :reflecting}, n::Int, gbf) where {T} =
    ((true, 2, one(T)), (true, n - 1, one(T)))
_ghost_ops_compressed(::DiscreteAxis{T, :fixed, :reflecting}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), (true, n - 1, one(T)))
_ghost_ops_compressed(::DiscreteAxis{T, :reflecting, :fixed}, n::Int, gbf) where {T} =
    ((true, 2, one(T)), _no_ghost_op(T))
_ghost_ops_compressed(::DiscreteAxis{T, :periodic, :periodic}, n::Int, gbf) where {T} =
    ((true, n - 1, one(T)), (true, 2, one(T)))

# faces of the non-compressed dimensions: reflecting neighbors sit at rows 3 / end-2
_ghost_ops(::DiscreteAxis{T, :fixed, :fixed}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), _no_ghost_op(T))
_ghost_ops(::DiscreteAxis{T, :infinite, :infinite}, n::Int, gbf) where {T} =
    ((true, 2, gbf[1]), (true, n - 1, gbf[2]))
_ghost_ops(::DiscreteAxis{T, :fixed, :infinite}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), (true, n - 1, gbf[2]))
_ghost_ops(::DiscreteAxis{T, :infinite, :fixed}, n::Int, gbf) where {T} =
    ((true, 2, gbf[1]), _no_ghost_op(T))
_ghost_ops(::DiscreteAxis{T, :infinite, :reflecting}, n::Int, gbf) where {T} =
    ((true, 2, gbf[1]), (true, n - 2, one(T)))
_ghost_ops(::DiscreteAxis{T, :reflecting, :infinite}, n::Int, gbf) where {T} =
    ((true, 3, one(T)), (true, n - 1, gbf[2]))
_ghost_ops(::DiscreteAxis{T, :reflecting, :reflecting}, n::Int, gbf) where {T} =
    ((true, 3, one(T)), (true, n - 2, one(T)))
_ghost_ops(::DiscreteAxis{T, :fixed, :reflecting}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), (true, n - 2, one(T)))
_ghost_ops(::DiscreteAxis{T, :reflecting, :fixed}, n::Int, gbf) where {T} =
    ((true, 3, one(T)), _no_ghost_op(T))
_ghost_ops(::DiscreteAxis{T, :periodic, :periodic}, n::Int, gbf) where {T} =
    ((true, n - 1, one(T)), (true, 2, one(T)))
# the radial axis: no left face (r = 0 is handled separately), and the
# infinite/reflecting right face reads row end-2 (as in the broadcast methods)
_ghost_ops(::DiscreteAxis{T, :r0, :infinite}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), (true, n - 2, gbf[2]))
_ghost_ops(::DiscreteAxis{T, :r0, :reflecting}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), (true, n - 2, one(T)))
_ghost_ops(::DiscreteAxis{T, :r0, :fixed}, n::Int, gbf) where {T} =
    (_no_ghost_op(T), _no_ghost_op(T))

# The SOR runs in the frame shifted by `gauge_ref_potential`, so `:infinite` faces decay
# towards `Δ = boundary_ref_potential - gauge_ref_potential` instead of 0:
# ghost = factor * (pot[source] - Δ) + Δ, as `_decay` does on the CPU.
# For factor 1 (reflecting, periodic) this reduces to ghost = pot[source].
@kernel function faces_bc_kernel!(rbpot::AbstractArray{T, 4}, rbi::Int, Δ::T,
        a1l::Bool, s1l::Int, f1l, a1r::Bool, s1r::Int, f1r,
        a2l::Bool, s2l::Int, f2l, a2r::Bool, s2r::Int, f2r,
        a3l::Bool, s3l::Int, f3l, a3r::Bool, s3r::Int, f3r) where {T}
    i, j = @index(Global, NTuple)
    n1 = size(rbpot, 1); n2 = size(rbpot, 2); n3 = size(rbpot, 3)
    @inbounds begin
        if i <= n1 && j <= n2
            if a3l rbpot[i, j,  1, rbi] = f3l * (rbpot[i, j, s3l, rbi] - Δ) + Δ end
            if a3r rbpot[i, j, n3, rbi] = f3r * (rbpot[i, j, s3r, rbi] - Δ) + Δ end
        end
        if i <= n1 && j <= n3
            if a2l rbpot[i,  1, j, rbi] = f2l * (rbpot[i, s2l, j, rbi] - Δ) + Δ end
            if a2r rbpot[i, n2, j, rbi] = f2r * (rbpot[i, s2r, j, rbi] - Δ) + Δ end
        end
        if i <= n2 && j <= n3
            if a1l rbpot[ 1, i, j, rbi] = f1l * (rbpot[s1l, i, j, rbi] - Δ) + Δ end
            if a1r rbpot[n1, i, j, rbi] = f1r * (rbpot[s1r, i, j, rbi] - Δ) + Δ end
        end
    end
end

function _apply_faces_bc!(rbpot::GPUArrays.AbstractGPUArray{T, 4}, rbi::Int, Δ::T,
        ops1::NTuple{2, _GhostFaceOp{T}}, ops2::NTuple{2, _GhostFaceOp{T}}, ops3::NTuple{2, _GhostFaceOp{T}}) where {T}
    kernel = faces_bc_kernel!(_ka_get_backend(rbpot))
    n1, n2, n3 = size(rbpot, 1), size(rbpot, 2), size(rbpot, 3)
    _ka_synchronize(kernel, kernel(rbpot, rbi, Δ,
        ops1[1]..., ops1[2]..., ops2[1]..., ops2[2]..., ops3[1]..., ops3[2]...,
        ndrange = (max(n1, n2), max(n2, n3))))
    nothing
end

function apply_boundary_conditions!(pcs::PotentialCalculationSetup{T, Cylindrical, 3, <:GPUArrays.AbstractGPUArray},
        update_even_points::Val{even_points}, only2d::Val{only_2d}) where {T, even_points, only_2d}
    rbi::Int = even_points ? rb_even::Int : rb_odd::Int
    rbpot = pcs.potential
    if !only_2d
        axφ = pcs.grid.axes[2]
        LB, RB, _, _ = get_boundary_types(axφ)
        if !((LB == RB == :periodic   && axφ.interval isa Interval{:closed, :open, T}) ||
             (LB == RB == :reflecting && axφ.interval isa Interval{:closed, :closed, T}))
            throw(ArgumentError("The boundary types of the φ-axis in the potential calculation on a cylindrical grid need to be either double-periodic or double-reflecting"))
        end
        apply_boundary_conditions_at_r0!(rbpot, rbi, size(pcs.ϵ_r, 3) - 1, pcs.geom_weights[2], update_even_points)
    end
    # red-black dimension order is (z, φ, r)
    ops_z = _ghost_ops_compressed(pcs.grid.axes[3], size(rbpot, 1), pcs.grid_boundary_factors[3])
    ops_φ = only_2d ? (_no_ghost_op(T), _no_ghost_op(T)) : _ghost_ops(pcs.grid.axes[2], size(rbpot, 2), pcs.grid_boundary_factors[2])
    ops_r = _ghost_ops(pcs.grid.axes[1], size(rbpot, 3), pcs.grid_boundary_factors[1])
    Δ::T = pcs.boundary_ref_potential - pcs.gauge_ref_potential
    _apply_faces_bc!(rbpot, rbi, Δ, ops_z, ops_φ, ops_r)
    nothing
end

function apply_boundary_conditions!(pcs::PotentialCalculationSetup{T, Cartesian, 3, <:GPUArrays.AbstractGPUArray},
        update_even_points::Val{even_points}, only2d::Val{only_2d}) where {T, even_points, only_2d}
    rbi::Int = even_points ? rb_even::Int : rb_odd::Int
    rbpot = pcs.potential
    ops_x = _ghost_ops_compressed(pcs.grid.axes[1], size(rbpot, 1), pcs.grid_boundary_factors[1])
    ops_y = _ghost_ops(pcs.grid.axes[2], size(rbpot, 2), pcs.grid_boundary_factors[2])
    ops_z = _ghost_ops(pcs.grid.axes[3], size(rbpot, 3), pcs.grid_boundary_factors[3])
    Δ::T = pcs.boundary_ref_potential - pcs.gauge_ref_potential
    _apply_faces_bc!(rbpot, rbi, Δ, ops_x, ops_y, ops_z)
    nothing
end
