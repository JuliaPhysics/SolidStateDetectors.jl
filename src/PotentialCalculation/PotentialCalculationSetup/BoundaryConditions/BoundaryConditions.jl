# This file is a part of SolidStateDetectors.jl, licensed under the MIT License (MIT).

# Decay of the potential beyond an `:infinite` boundary: the ghost cell is `factor * (v - Δ) + Δ`, i.e. the
# deviation of the neighbouring cell `v` from `Δ` decays, where `Δ` is the potential of the surroundings
# in the frame the SOR runs in (shifted by `gauge_ref_potential`). Same rule as `faces_bc_kernel!` on the GPU.
@inline _decay(factor::T, v::T, Δ::T) where {T} = factor * (v - Δ) + Δ

include("BoundaryConditionsCylindrical.jl")
include("BoundaryConditionsCartesian.jl")
include("BoundaryConditionsGPU.jl")