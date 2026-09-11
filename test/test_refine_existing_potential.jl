using SolidStateDetectors
using Test

@timed_testset "Test simulating in two refinement steps" begin

    T = Float32
    sim = Simulation{T}(joinpath(@__DIR__, "test_config_files", "BEGe_01.yaml"))
    timed_calculate_electric_potential!(sim, refinement_limits = [0.2, 0.1], depletion_handling = true)

    sim2 = Simulation{T}(joinpath(@__DIR__, "test_config_files", "BEGe_01.yaml"))
    timed_calculate_electric_potential!(sim2, refinement_limits = [0.2], depletion_handling = true)
    timed_calculate_electric_potential!(sim2, refinement_limits = [0.1], depletion_handling = true, initialize = false)

    @test size(sim.electric_potential.data) == size(sim2.electric_potential.data)
    @test all(isapprox.(sim.electric_potential.data, sim2.electric_potential.data))
    @test sim.electric_potential.grid == sim2.electric_potential.grid

    timed_calculate_weighting_potential!(sim, 1, refinement_limits = [0.2, 0.1], depletion_handling = true)
    timed_calculate_weighting_potential!(sim2, 1, refinement_limits = [0.2], depletion_handling = true)
    timed_calculate_weighting_potential!(sim2, 1, refinement_limits = [0.1], depletion_handling = true, initialize = false)

    @test size(sim.weighting_potentials[1].data) == size(sim2.weighting_potentials[1].data)
    @test sim.weighting_potentials[1].grid == sim2.weighting_potentials[1].grid
    @test all(isapprox.(sim.weighting_potentials[1].data, sim2.weighting_potentials[1].data, atol = 1e-5))
end

@timed_testset "Test compute min_tick_distance" begin

    T = Float64
    
    #Test for compute_min_tick_distance
    axr = SolidStateDetectors.DiscreteAxis(
        0.0, 0.01, :left, :right, :L, :R, collect(range(0.0, stop=0.01, length=10)))              # r: 0 → 10 mm
    axφ = SolidStateDetectors.DiscreteAxis(
        0.0, 2.094, :left, :right, :L, :R, collect(range(0.0, stop=2.094, length=6)))             # φ: 0 → 120° in radians
    axz = SolidStateDetectors.DiscreteAxis(
        -0.0005, 0.0005, :left, :right, :L, :R, collect(range(-0.0005, stop=0.0005, length=20)))  # z: -500 µm → 500 µm
    
    grid_small = SolidStateDetectors.CylindricalGrid{T}((axr, axφ, axz))
    min_tick_small = SolidStateDetectors.compute_min_tick_distance(grid_small)
    @test min_tick_small[3] ≈ 1e-6

    axr_large = SolidStateDetectors.DiscreteAxis(
        0.0, 0.1, :left, :right, :L, :R, collect(range(0.0, stop=0.1, length=10)))                # r: 0 → 100 mm
    axφ_large = SolidStateDetectors.DiscreteAxis(  
        0.0, 2.094, :left, :right, :L, :R, collect( range(0.0, stop=2.094, length=6)))            # φ: 0 → 120° in radians
    axz_large = SolidStateDetectors.DiscreteAxis(  
        0.0, 0.1, :left, :right, :L, :R, collect(range(0.0, stop=0.1, length=10)))                # z: 0 → 100 mm
    
    grid_large = SolidStateDetectors.CylindricalGrid{T}((axr_large, axφ_large, axz_large))
    min_tick_large = SolidStateDetectors.compute_min_tick_distance(grid_large)
    @test min_tick_large[3] == 1.0e-5

    axx = SolidStateDetectors.DiscreteAxis(
        0.0, 0.01, :left, :right, :L, :R, collect(range(0.0, stop=0.01, length=10)) )              # x: 0 → 10 mm
    axy = SolidStateDetectors.DiscreteAxis(
        0.0, 0.01, :left, :right, :L, :R, collect(range(0.0, stop=0.01, length=10)) )              # y: 0 → 10 mm
    axz = SolidStateDetectors.DiscreteAxis(
        -0.0005, 0.0005, :left, :right, :L, :R, collect(range(-0.0005, stop=0.0005, length=20)) )  # z: -500 µm → 500 µm
    
    grid_small = SolidStateDetectors.CartesianGrid3D{T}((axx, axy, axz))
    min_tick_small = SolidStateDetectors.compute_min_tick_distance(grid_small)
    @test min_tick_small[3] ≈ 1e-6
    
    axx_large = SolidStateDetectors.DiscreteAxis(
        0.0, 0.1, :left, :right, :L, :R, collect(range(0.0, stop=0.1, length=10)) )                # x: 0 → 100 mm
    axy_large = SolidStateDetectors.DiscreteAxis(
        0.0, 0.1, :left, :right, :L, :R, collect(range(0.0, stop=0.1, length=10)) )                # y: 0 → 100 mm
    axz_large = SolidStateDetectors.DiscreteAxis(
        0.0, 0.1, :left, :right, :L, :R, collect(range(0.0, stop=0.1, length=10)) )                # z: 0 → 100 mm
    
    grid_large = SolidStateDetectors.CartesianGrid3D{T}((axx_large, axy_large, axz_large))
    min_tick_large = SolidStateDetectors.compute_min_tick_distance(grid_large)
    @test min_tick_large[3] == 1.0e-5
    
    #Test for compute_min_tick_distance in simulation 
    # Cylindrical Case
    cf = SolidStateDetectors.parse_config_file(joinpath(@__DIR__, "test_config_files", "BEGe_01.yaml"))
    
    cf["units"]["length"] = "µm"
    cf["detectors"][1]["semiconductor"]["impurity_density"] = Dict(
        "name" => "constant",
        "value" => 0
    )
    
    # BEGe_01's contacts are {-3000V, 0V} (not {0V, +V}), so
    # minimum_applied_potential = -3000V genuinely matters for the gauge-consistency
    # even with zeroimpurity density / depletion_handling=false: the `:infinite` boundary
    # and the interior initial state now correctly reference -3000V instead
    # of a hardcoded 0V, which changes where the adaptive refinement decides
    # more resolution is needed near the domain edges.
    sim = Simulation{T}(cf)
    timed_calculate_electric_potential!(sim)
    @test length(sim.electric_potential.grid[1]) == 48
    @test length(sim.electric_potential.grid[2]) == 1
    @test length(sim.electric_potential.grid[3]) == 78

    # Cartesian Case um
    cf_cart = deepcopy(cf)
    cf_cart["grid"]["coordinates"] = "cartesian"
    cf_cart["grid"]["axes"] = Dict(
        "x" => Dict("to" => 60),
        "y" => Dict("to" => 60),
        "z" => Dict("to" => 60)
    )
    cf_cart["units"]["length"] = "µm"
    cf_cart["detectors"][1]["semiconductor"]["impurity_density"] = Dict(
        "name" => "constant",
        "value" => 0
    )
    sim_cart = Simulation{T}(cf_cart)
    timed_calculate_electric_potential!(sim_cart)

    # See the -3000V/0V gauge-consistency note above.
    @test length(sim_cart.electric_potential.grid[1]) == 90
    @test length(sim_cart.electric_potential.grid[2]) == 90
    @test length(sim_cart.electric_potential.grid[3]) == 58

    grid_lengths = length.(sim_cart.electric_potential.grid)
    @test maximum(grid_lengths) - minimum(grid_lengths) <= 2

    # Cartesian Case mm
    cf_cart_mm = deepcopy(cf_cart)
    cf_cart_mm["units"]["length"] = "mm"
    sim_cart_mm = Simulation{T}(cf_cart_mm)
    timed_calculate_electric_potential!(sim_cart_mm)

    @test length(sim_cart_mm.electric_potential.grid[1]) == 86
    @test length(sim_cart_mm.electric_potential.grid[2]) == 86
    @test length(sim_cart_mm.electric_potential.grid[3]) == 58
end

@testset "Surface refinement edge cases" begin
    T = Float64
    # Surface model but no spacing_surface_refinement
    begin
        sim = @test_nowarn Simulation{T}(SSD_examples[:TrueCoaxial])
        
        @test_logs (:warn, r"Surface model detected but `spacing_surface_refinement` is not defined") begin
            timed_calculate_electric_potential!(sim, verbose = false, depletion_handling = true)
        end
    end
    
    # Wrong refinement limits
    begin
        config_dict = SolidStateDetectors.parse_config_file(SSD_examples[:IVCIlayer])
        config_dict["grid"]["spacing_surface_refinement"] = ["1mm", "1mm", "1mm"]
        sim_2d = @test_nowarn Simulation{T}(config_dict)

        # Test normal behaviour 2D
        timed_calculate_electric_potential!(sim_2d, verbose = false, depletion_handling = true, convergence_limit = 1e-5)
        grid_ax1_2d = length(sim_2d.electric_potential.grid[1])
        grid_ax2_2d = length(sim_2d.electric_potential.grid[2])
        grid_ax3_2d = length(sim_2d.electric_potential.grid[3])

        @test iseven(grid_ax1_2d)
        @test grid_ax2_2d == 1
        @test iseven(grid_ax3_2d)
        
        # --- Case: < 3 refinements ---
        bad_limits = [0.2, 0.1]
        @test_logs (:warn, r"Surface model detected") (:warn, r"Falling back to default") match_mode=:any begin
            timed_calculate_electric_potential!(sim_2d, refinement_limits=bad_limits, verbose = false, depletion_handling = true)
        end
        
        # --- Case: last refinement > 0.05 ---
        bad_limits = [0.2, 0.1, 0.09]
        @test_logs (:warn, r"Surface model detected:") (:warn, r"Falling back to default") match_mode=:any begin
            timed_calculate_electric_potential!(sim_2d, refinement_limits=bad_limits, verbose = false, depletion_handling = true)
        end

        # Test normal behaviour Cylindrical
        config_dict["grid"]["coordinates"] = "cylindrical"
        config_dict["grid"]["axes"]["r"] = Dict(
            "to"   => "40",
            "boundaries"   => "inf"
        )
        config_dict["grid"]["axes"]["phi"] = Dict(
            "from" => "0",
            "to"   => "360",
            "boundaries"   => "periodic"
        )
        config_dict["grid"]["axes"]["z"] = Dict(
            "from" => "-10",
            "to"   => "90",
            "boundaries"   => "inf"
        )
        sim_cyl = @test_nowarn Simulation{T}(config_dict)
        timed_calculate_electric_potential!(sim_cyl, verbose = false, depletion_handling = true, convergence_limit = 1e-5)
        grid_ax1_cyl = length(sim_cyl.electric_potential.grid[1])
        grid_ax2_cyl = length(sim_cyl.electric_potential.grid[2])
	    grid_ax3_cyl = length(sim_cyl.electric_potential.grid[3])
        
        @test iseven(grid_ax1_cyl)
        @test iseven(grid_ax2_cyl)
        @test iseven(grid_ax3_cyl)

        # Test normal behaviour Cartesian
        config_dict["grid"]["coordinates"] = "cartesian"
        config_dict["grid"]["axes"]["x"] = Dict(
            "from" => "-40",
            "to"   => "40",
            "boundaries"   => "inf"
        )
        config_dict["grid"]["axes"]["y"] = Dict(
            "from" => "-40",
            "to"   => "40",
            "boundaries"   => "inf"
        )
        config_dict["grid"]["axes"]["z"] = Dict(
            "from" => "-10",
            "to"   => "90",
            "boundaries"   => "inf"
        )
        sim_cart = @test_nowarn Simulation{T}(config_dict)
        timed_calculate_electric_potential!(sim_cart, verbose = false, depletion_handling = true, convergence_limit = 1e-5)
        grid_ax1_cart = length(sim_cart.electric_potential.grid[1])
        grid_ax2_cart = length(sim_cart.electric_potential.grid[2])
	    grid_ax3_cart = length(sim_cart.electric_potential.grid[3])
        
        @test iseven(grid_ax1_cart)
        @test iseven(grid_ax2_cart)
        @test iseven(grid_ax3_cart)
    end
    
    # Spacing out of bounds
    config_dict = SolidStateDetectors.parse_config_file(SSD_examples[:IVCIlayer])
    config_dict["grid"]["spacing_surface_refinement"] = ["10mm", "10mm", "10mm"]
    sim = @test_nowarn Simulation{T}(config_dict)
    
    @test_logs (
        (:warn, r"out of bounds"s)
    ) match_mode=:any begin
        timed_calculate_electric_potential!(sim, verbose=false, depletion_handling=true)
    end
          
    # Cylindrical grid: φ-axis not refined
    begin
        config_dict = SolidStateDetectors.parse_config_file(SSD_examples[:IVCIlayer])
        
        config_dict["grid"]["axes"]["phi"] = Dict(
            "from" => "0",
            "to"   => "120"
        )
        
        sim_phi = @test_nowarn Simulation{T}(config_dict)
        
        delete!(config_dict["grid"], "spacing_surface_refinement")
        sim_phi_noref = @test_nowarn Simulation{T}(config_dict)
        timed_calculate_electric_potential!(sim_phi_noref, verbose = false, depletion_handling = true)
        notref_phi_len = length(sim_phi_noref.electric_potential.grid.axes[2].ticks)

        config_dict["grid"]["spacing_surface_refinement"] = ["1mm","1mm","1mm"]
        sim_phi_ref = @test_nowarn Simulation{T}(config_dict)
        timed_calculate_electric_potential!(sim_phi_ref, verbose = false, depletion_handling = true)
        ref_phi_len = length(sim_phi_ref.electric_potential.grid.axes[2].ticks)
        
        @test ref_phi_len == notref_phi_len
    end
end
