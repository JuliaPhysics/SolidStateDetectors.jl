# This file is a part of SolidStateDetectors.jl, licensed under the MIT License (MIT).

using SolidStateDetectors
using Test

using SolidStateDetectors: DiscreteAxis, CylindricalGrid, PointTypes, update_bit,
    get_electric_field_from_potential, searchsortednearest

@testset "Cylindrical E field at the periodic φ wrap" begin
    T = Float64
    nr, nφ, nz = 6, 36, 5
    rmax, zmax = 0.05, 0.04
    A = 100.0  # V/m
    axr = DiscreteAxis(0.0, rmax, :r0, :infinite, :closed, :closed, collect(range(0.0, rmax, length = nr)))
    axφ = DiscreteAxis(0.0, 2π, :periodic, :periodic, :closed, :open, collect(range(0.0, 2π, length = nφ + 1))[1:end-1])
    axz = DiscreteAxis(0.0, zmax, :infinite, :infinite, :closed, :closed, collect(range(0.0, zmax, length = nz)))
    grid = CylindricalGrid{T}((axr, axφ, axz))

    # V = A * r * cos(φ) = A * x, so E = -∇V = (-A, 0, 0) everywhere
    pot = [A * r * cos(φ) for r in axr.ticks, φ in axφ.ticks, z in axz.ticks]
    epot = ElectricPotential(pot, grid)
    point_types = PointTypes([update_bit for r in axr.ticks, φ in axφ.ticks, z in axz.ticks], grid)

    ef = get_electric_field_from_potential(epot, point_types)
    for iφ in (1, nφ ÷ 2, nφ), ir in (2, nr), iz in (2,)
        E = ef.data[ir, iφ, iz]
        @test E[1] ≈ -A rtol = 0.02
        @test abs(E[2]) < 0.02 * A
        @test abs(E[3]) < 1e-9 * A
    end
end

@testset "Interpolation on reflecting φ wedges mirrors at the interval boundaries" begin
    axr = DiscreteAxis(0.0, 0.02, :r0, :infinite, :closed, :closed, collect(range(0.0, 0.02, length = 3)))
    axz = DiscreteAxis(0.0, 0.03, :infinite, :infinite, :closed, :closed, collect(range(0.0, 0.03, length = 3)))
    wedge(φticks) = CylindricalGrid{Float64}((axr, DiscreteAxis(0.0, π/6, :reflecting, :reflecting, :closed, :closed, φticks), axz))
    f(r, φ, z) = 1 + r + φ + z    # linear in φ: interpolation is exact and the mirror images are known 
    # 0°-30° wedge: extended midpoints grid as for `sim.ϵ_r` of :Coax (ticks beyond 0° and 30°),
    # and a grid whose ticks (2°-28°) do not reach the boundaries                                             
    for g in (SolidStateDetectors.get_extended_midpoints_grid(wedge(collect(range(0.0, π/6, length = 7)))),
              wedge(collect(range(deg2rad(2), deg2rad(28), length = 6))))
        ϵ = DielectricDistribution([f(r, φ, z) for r in g.axes[1].ticks, φ in g.axes[2].ticks, z in g.axes[3].ticks], g)
	itp = SolidStateDetectors.interpolated_scalarfield(ϵ)
        for φ in range(deg2rad(2), deg2rad(28), length = 7)
            @test itp(0.01, φ, 0.015)        ≈ f(0.01, φ, 0.015)    # inside: unchanged                                                                 
            @test itp(0.01, π/3 - φ, 0.015)  ≈ f(0.01, φ, 0.015)    # mirrored at 30°                                                                   
            @test itp(0.01, -φ, 0.015)       ≈ f(0.01, φ, 0.015)    # mirrored at 0°                                                                    
        end
    end
end

@testset "Cylindrical E field on a full-circle φ interval not starting at 0" begin
    T = Float64
    nr, nφ, nz = 6, 36, 5
    rmax, zmax = 0.05, 0.04
    A = 100.0  # V/m
    φ0 = π / 6
    axr = DiscreteAxis(0.0, rmax, :r0, :infinite, :closed, :closed, collect(range(0.0, rmax, length = nr)))
    axφ = DiscreteAxis(φ0, φ0 + 2π, :periodic, :periodic, :closed, :open, collect(range(φ0, φ0 + 2π, length = nφ + 1))[1:end-1])
    axz = DiscreteAxis(0.0, zmax, :infinite, :infinite, :closed, :closed, collect(range(0.0, zmax, length = nz)))
    grid = CylindricalGrid{T}((axr, axφ, axz))

    # V = A * r * cos(φ) = A * x, so E = -∇V = (-A, 0, 0) everywhere
    pot = [A * r * cos(φ) for r in axr.ticks, φ in axφ.ticks, z in axz.ticks]
    epot = ElectricPotential(pot, grid)
    point_types = PointTypes([update_bit for r in axr.ticks, φ in axφ.ticks, z in axz.ticks], grid)

    ef = get_electric_field_from_potential(epot, point_types)
    for iφ in (1, nφ ÷ 2, nφ), ir in (2, nr), iz in (2,)
        E = ef.data[ir, iφ, iz]
        @test E[1] ≈ -A rtol = 0.02
        @test abs(E[2]) < 0.02 * A
        @test abs(E[3]) < 1e-9 * A
    end

    itp = SolidStateDetectors.interpolated_scalarfield(epot)
    for φ in (0.0, φ0, 2π - 0.01, φ0 + 2π + 0.01)  # incl. evaluation through the wrap
        @test itp(0.8 * rmax, φ, zmax / 2) ≈ A * 0.8 * rmax * cos(φ) rtol = 0.02
    end
end

@testset "Scalar interpolation on a periodic wedge wraps with the wedge period" begin
    axr = DiscreteAxis(0.0, 0.02, :r0, :infinite, :closed, :closed, collect(range(0.0, 0.02, length = 3)))
    axz = DiscreteAxis(0.0, 0.03, :infinite, :infinite, :closed, :closed, collect(range(0.0, 0.03, length = 3)))
    nφ = 24
    axφ = DiscreteAxis(0.0, 2π/3, :periodic, :periodic, :closed, :open, collect(range(0.0, 2π/3, length = nφ + 1))[1:end-1])
    grid = CylindricalGrid{Float64}((axr, axφ, axz))

    # V = r * sin(3φ) + z is exactly 3-fold periodic
    ep = ElectricPotential([r * sin(3φ) + z for r in axr.ticks, φ in axφ.ticks, z in axz.ticks], grid)
    itp = SolidStateDetectors.interpolated_scalarfield(ep)
    r, z = 0.02, 0.015
    for φ in (2π/3 - 0.01, 2π/3, 2π/3 + 0.3, 5.0)  # wedge end and beyond
        @test itp(r, φ, z) ≈ r * sin(3φ) + z atol = 1e-3
    end
end

@testset "Periodic axis searchsortednearest wraps at the seam" begin
    ax = DiscreteAxis(0.0, 2π, :periodic, :periodic, :closed, :open, collect(range(0.0, 2π, length = 37))[1:end-1])
    @test searchsortednearest(ax, 0.01) == 1
    @test searchsortednearest(ax, 2π - 0.01) == 1       # closest through the wrap
    @test searchsortednearest(ax, 2π + 0.01) == 1
    @test searchsortednearest(ax, -0.01) == 1
    @test searchsortednearest(ax, ax.ticks[end] + 0.01) == 36
end

@testset "Periodic BC on the compressed red-black dimension" begin
    nr, nφ, nz = 3, 4, 6
    axr = DiscreteAxis(0.0, 1.0, :r0, :infinite, :closed, :closed, collect(range(0.0, 1.0, length = nr)))
    axφ = DiscreteAxis(0.0, 2π, :periodic, :periodic, :closed, :open, collect(range(0.0, 2π, length = nφ + 1))[1:end-1])
    axz = DiscreteAxis(0.0, 1.0, :periodic, :periodic, :closed, :open, collect(range(0.0, 1.0, length = nz + 1))[1:end-1])
    grid = CylindricalGrid{Float64}((axr, axφ, axz))
    a = [1000.0 * ir + 100.0 * iφ + iz for ir in 1:nr, iφ in 1:nφ, iz in 1:nz]
    rb = SolidStateDetectors.RBExtBy2Array(a, grid)
    for rbi in (SolidStateDetectors.rb_even, SolidStateDetectors.rb_odd)
        SolidStateDetectors.apply_boundary_conditions_on_x_axis!(rb, rbi, axz, axz.interval, (1.0, 1.0), 0.0)
    end
    for ir in 1:nr, iφ in 1:nφ
        # the ghost below real z=1 must hold real z=nz of the matching color, and vice versa
        c_zN = iseven(nz + iφ + ir) ? SolidStateDetectors.rb_even : SolidStateDetectors.rb_odd
        c_z1 = iseven(1 + iφ + ir) ? SolidStateDetectors.rb_even : SolidStateDetectors.rb_odd
        @test rb[1, iφ + 1, ir + 1, c_zN] == a[ir, iφ, nz]
        @test rb[end, iφ + 1, ir + 1, c_z1] == a[ir, iφ, 1]
    end
end

@testset "get_2π_potential extensions" begin
    axr = DiscreteAxis(0.0, 0.02, :r0, :infinite, :closed, :closed, collect(range(0.0, 0.02, length = 3)))
    axz = DiscreteAxis(0.0, 0.03, :infinite, :infinite, :closed, :closed, collect(range(0.0, 0.03, length = 3)))

    # periodic wedge with 3-fold symmetry: V = r sin(3φ) + z
    axφw = DiscreteAxis(0.0, 2π/3, :periodic, :periodic, :closed, :open, collect(range(0.0, 2π/3, length = 4))[1:end-1])
    gw = CylindricalGrid{Float64}((axr, axφw, axz))
    epw = ElectricPotential([r * sin(3φ) + z for r in axr.ticks, φ in axφw.ticks, z in axz.ticks], gw)
    epw2 = SolidStateDetectors.get_2π_potential(epw)
    @test epw2.grid[2].interval.right ≈ 2π
    @test length(epw2.grid[2]) == 9
    @test all(isapprox.(epw2.data,
        [r * sin(3φ) + z for r in axr.ticks, φ in epw2.grid[2].ticks, z in axz.ticks]; atol = 1e-12))

    # reflecting half-plane with mirror symmetry: V = r cos(φ) + z
    axφm = DiscreteAxis(0.0, Float64(π), :reflecting, :reflecting, :closed, :closed, collect(range(0.0, π, length = 5)))
    gm = CylindricalGrid{Float64}((axr, axφm, axz))
    epm = ElectricPotential([r * cos(φ) + z for r in axr.ticks, φ in axφm.ticks, z in axz.ticks], gm)
    epm2 = SolidStateDetectors.get_2π_potential(epm)
    @test epm2.grid[2].interval.right ≈ 2π
    @test all(isapprox.(epm2.data,
        [r * cos(φ) + z for r in axr.ticks, φ in epm2.grid[2].ticks, z in axz.ticks]; atol = 1e-12))
end

@testset "get_2π_potential of a reflecting wedge whose ticks do not reach the boundaries" begin
    # The mirroring needs ticks on both mirror planes (0° and 30°): they are added, and all ticks,
    # including the outermost ones (2°, 28°), get their mirror images (58°, 32°)
    axr = DiscreteAxis(0.0, 0.02, :r0, :infinite, :closed, :closed, collect(range(0.0, 0.02, length = 3)))
    axz = DiscreteAxis(0.0, 0.03, :infinite, :infinite, :closed, :closed, collect(range(0.0, 0.03, length = 3)))
    axφ = DiscreteAxis(0.0, π/6, :reflecting, :reflecting, :closed, :closed, collect(range(deg2rad(2), deg2rad(28), length = 6)))
    g = CylindricalGrid{Float64}((axr, axφ, axz))
    ep2 = SolidStateDetectors.get_2π_potential(ElectricPotential([1 + φ for r in axr.ticks, φ in axφ.ticks, z in axz.ticks], g))
    φ2 = ep2.grid[2].ticks
    @test any(≈(π/6), φ2)                                   # tick added on the mirror plane
    for φ in axφ.ticks                                      # mirror image at 60° - φ has the same value
        j = findfirst(≈(π/3 - φ), φ2)
        @test !isnothing(j) && ep2.data[2, j, 2] ≈ 1 + φ
    end
end

@testset "get_2π_potential of a double-reflecting wedge not containing φ = 0 keeps an even number of ticks" begin
    axr = DiscreteAxis(0.0, 0.02, :r0, :infinite, :closed, :closed, collect(range(0.0, 0.02, length = 3)))
    axz = DiscreteAxis(0.0, 0.03, :infinite, :infinite, :closed, :closed, collect(range(0.0, 0.03, length = 3)))
    # mirror wedge 15°-45° (expandable to 2π): mirrored and repeated, its ticks never fall on φ = 0
    axφ = DiscreteAxis(deg2rad(15), deg2rad(45), :reflecting, :reflecting, :closed, :closed, collect(deg2rad.(15:10:45)))
    g = CylindricalGrid{Float64}((axr, axφ, axz))
    f(φ) = cos(6 * (φ - deg2rad(15)))           # mirror-symmetric about 15° and 45°, 60°-periodic
    ep2 = SolidStateDetectors.get_2π_potential(ElectricPotential([f(φ) for r in axr.ticks, φ in axφ.ticks, z in axz.ticks], g))
    φ2 = ep2.grid[2].ticks
    @test length(φ2) == 36                       # (2·4 - 2) ticks per 60°, 6 times (37 with an inserted tick at φ = 0)
    @test allunique(φ2)
    @test all(isapprox.(ep2.data[2, :, 2], f.(φ2), atol = 1e-12))
end
