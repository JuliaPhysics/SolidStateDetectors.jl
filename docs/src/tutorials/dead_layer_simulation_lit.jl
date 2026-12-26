# # Inactive layer simulation: True coaxial detector

# ## Set the physical models for the inactive layer (dead layer) simulation with YAML
# - using drift model for the inactive layer
# - using constant lifetime trapping model
# - using mobility-tied diffusion model (by calling the `calculate_mobility` function with the drift model)

using Plots
using Unitful
using SolidStateDetectors
T = Float64;

# the geometry parameters of the model for following display
det_rin = 1u"mm"
det_z = det_r = 10u"mm"
z_draw = det_z/2
pn_r = 8.957282u"mm" # this one was calculated by searching the zero impurity point (displayed in the following section)

cfn = SSD_examples[:TrueCoaxial]
print(open(f -> read(f, String), cfn))

# The inactive layer needs a fine grid close to the surface: the surface refinement is enabled by setting the
# maximum grid spacing there, `spacing_surface_refinement`, in the `grid` section of the configuration:
config_dict = SolidStateDetectors.parse_config_file(cfn)
config_dict["grid"]["spacing_surface_refinement"] = ["10µm", "10µm", "100µm"]
sim = Simulation{T}(config_dict)
plot(sim.detector, xunit = u"mm", yunit = u"mm", zunit = u"mm")
#jl savefig("tutorial_det_dl.pdf") # hide
#md savefig("tutorial_det_dl.pdf") # hide
#md savefig("tutorial_det_dl.svg"); nothing # hide
#md # [![tutorial_det_dl](tutorial_det_dl.svg)](tutorial_det_dl.pdf)

# > In the configuration file shown above, the position of the PN junction boundary `pn_r` was calculated as the position where the density is zero.

# ## Display the impurity profile defined

r_list = 0u"mm":0.01u"mm":det_r
imp_list = map(r -> let pt::CylindricalPoint{T} = CylindricalPoint(r, 0u"°", z_draw)
    SolidStateDetectors.get_impurity_density(sim.detector.semiconductor.impurity_density_model, pt) * 1e-6u"cm^-3"
end, r_list)
plot(r_list, imp_list, xlabel = "r / mm", ylabel = "Impurity density / cm\$^{-3}\$", unitformat = :nounit, label = "",
    color = :darkblue, lw = 2, grid = :on, xlims = (0, 10), ylims = (-2e10, 1e11))
vline!([pn_r], lw = 2, ls = :dash, color = :darkred, label = "PN junction boundary")
#jl savefig("tutorial_imp_dl.pdf") # hide
#md savefig("tutorial_imp_dl.pdf") # hide
#md savefig("tutorial_imp_dl.svg"); nothing # hide
#md # [![tutorial_imp_dl](tutorial_imp_dl.svg)](tutorial_imp_dl.pdf)

# ## Display the mobility curve
using SolidStateDetectors: Electron, Hole
cdm = sim.detector.semiconductor.charge_drift_model
depth_list = 0u"mm":0.01u"mm":(det_r-pn_r)
mobility_list = map(depth -> let pt::CartesianPoint{T} = CartesianPoint(det_r - depth, 0, z_draw)
    (µe = SolidStateDetectors.calculate_mobility(cdm, pt, Electron) * 10000u"cm^2/(V*s)",
     µh = SolidStateDetectors.calculate_mobility(cdm, pt, Hole) * 10000u"cm^2/(V*s)")
end, depth_list)
plot(depth_list,  getfield.(mobility_list, :µh), label = "Hole", lw = 4)
plot!(depth_list, getfield.(mobility_list, :µe), label = "Electron", lw = 4)
plot!(xlabel = "Depth to surface / mm", ylabel = "Mobility / cm\$^2\$/Vs", unitformat = :nounit, legend = :topleft, xlims = (0u"mm", det_r-pn_r))
#jl savefig("tutorial_mob_dl.pdf") # hide
#md savefig("tutorial_mob_dl.pdf") # hide
#md savefig("tutorial_mob_dl.svg"); nothing # hide
#md # [![tutorial_mob_dl](tutorial_mob_dl.svg)](tutorial_mob_dl.pdf)

# ## Calculate the electric field
# The surface refinement needs at least three `refinement_limits`, the last one ≤ 0.05.
calculate_electric_potential!(sim, refinement_limits = [0.2, 0.1, 0.05], depletion_handling = true)
calculate_electric_field!(sim)
calculate_weighting_potential!(sim, 1, depletion_handling = true)
calculate_weighting_potential!(sim, 2, depletion_handling = true);
plot(
    begin
        imp = plot(sim.imp_scale, φ = 0, xunit = u"mm", yunit = u"mm", title = "impurity scale")
        vline!([pn_r], lw = 2, ls = :dash, color = :darkred, label = "PN junction boundary", legendfontsize = 6)
    end,
    begin
        plot(sim.point_types, φ = 0, xunit = u"mm", yunit = u"mm", title = "point types")
        vline!([pn_r], lw = 2, ls = :dash, color = :darkred, label = "PN junction boundary", legendfontsize = 6)
    end,
    begin
        plot(sim.electric_potential, xunit = u"mm", yunit = u"mm", title = "electric potential")
        vline!([pn_r], lw = 2, ls = :dash, color = :darkred, label = "PN junction boundary", legendfontsize = 6)
    end,
    begin
        plot(sim.electric_field, xunit = u"mm", yunit = u"mm", title = "electric field", clims = (0, 100*2000))
        vline!([pn_r], lw = 2, ls = :dash, color = :darkred, label = "PN junction boundary", legendfontsize = 6)
    end,
    size = (800, 600), layout = (2, 2),
)
#jl savefig("tutorial_ef_dl.pdf") # hide
#md savefig("tutorial_ef_dl.pdf") # hide
#md savefig("tutorial_ef_dl.svg"); nothing # hide
#md # [![tutorial_ef_dl](tutorial_ef_dl.svg)](tutorial_ef_dl.pdf)

# ## Pulse shape and CCE simulation
depth_list = 0.1u"mm":0.1u"mm":(det_r-pn_r)
totTime = 5u"µs"
totEnergy = 1u"keV" # --> simulating ~339 carrier pairs
N = Int(totEnergy÷2.95u"eV")

pulse_plot = plot()
eff_list = map(depth -> begin
    r = det_r-depth
    energy_depos = fill(2.95u"eV", N)
    starting_positions = repeat([CartesianPoint(r, 0, z_draw)], N)
    evt = Event(starting_positions, energy_depos)
    simulate!(evt, sim, Δt = 1u"ns", max_nsteps = round(Int, totTime / 1u"ns"), diffusion = true, end_drift_when_no_field = false, self_repulsion = false)
    pulse = evt.waveforms[1]
    plot!(pulse_plot, pulse, label = "Depth: $(round(typeof(depth), depth, digits = 1))", lw = 2, yunit = u"eV/V")
    maximum(pulse.signal)/N
end, depth_list)
plot!(pulse_plot, legend = :topright, xlabel = "Time / ns", ylabel = "Amplitude / e", unitformat = :nounit)
cce_plot = plot(depth_list, eff_list, xlabel = "Depth to surface / mm", ylabel = "Charge collection efficiency", lw = 2, color = :black, label = "", unitformat = :nounit)
plot(pulse_plot, cce_plot, layout = (1, 2), size = (1000, 400), margin = 5Plots.mm)
#jl savefig("tutorial_pulse_cce_dl.pdf") # hide
#md savefig("tutorial_pulse_cce_dl.pdf") # hide
#md savefig("tutorial_pulse_cce_dl.svg"); nothing # hide
#md # [![tutorial_pulse_cce_dl](tutorial_pulse_cce_dl.svg)](tutorial_pulse_cce_dl.pdf)
