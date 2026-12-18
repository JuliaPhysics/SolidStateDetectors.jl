# This file is a part of SolidStateDetectors.jl, licensed under the MIT License (MIT).

using Test
using SolidStateDetectors

@info "Running tests with $(Base.Threads.nthreads()) Julia threads active."

include("test_utils.jl")

@timed_testset "Comparison to analytic solutions" begin
    include("test_analytic_solutions.jl")
end

@timed_testset "SOR GPU Backend" begin
    if Sys.WORD_SIZE == 64 include("test_gpu_backend.jl") end
end

@timed_testset "SOR boundary conditions" begin
    include("test_boundary_conditions.jl")
end

@timed_testset "ConstructiveSolidGeometry" begin
    include("ConstructiveSolidGeometry/CSG_IO.jl")
    include("ConstructiveSolidGeometry/CSG_coordinates.jl")
    include("ConstructiveSolidGeometry/CSG_primitives.jl")
    include("ConstructiveSolidGeometry/CSG_bounding_sphere.jl")
end

@timed_testset "Electric field" begin
    include("test_electric_field.jl")
end

@timed_testset "Test real detectors" begin
    include("test_real_detectors.jl")
end

@timed_testset "Test charge drift" begin
    include("test_charge_drift_models.jl")
end

@timed_testset "Isochrone" begin
    include("test_isochrone.jl")
end

@timed_testset "IO" begin
    include("test_io.jl")
end

@timed_testset "Config file robustness" begin
    include("test_config_robustness.jl")
end

@timed_testset "Depletion estimation" begin
    include("test_depletion.jl")
end

@timed_testset "Gauge invariance" begin
    include("test_gauge_invariance.jl")
end

@timed_testset "Two step potential refinement" begin
    include("test_refine_existing_potential.jl")
end

@timed_testset "Test impurity densities" begin
    include("test_impurity_densities.jl")
end

@timed_testset "Test position-dependent diffusion" begin
    include("test_diffusion.jl")
end

@timed_testset "Test platonic solids" begin
    include("test_platonic_solids.jl")
end

@timed_testset "Geant4 extension" begin
    if Sys.WORD_SIZE == 64 && !Sys.iswindows() include("test_geant4.jl") end
end

display(testtimer())
