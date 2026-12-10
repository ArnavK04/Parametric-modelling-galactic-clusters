using LensFactory
using JLD2
using CairoMakie
using LensFactory.LFUtils
using LensFactory.Constants
using LensFactory.LensModel.LensModelIO
using LaTeXStrings
using Interpolations
using FITSIO
using LinearAlgebra

path = "/home/arnav/Parametric/Hera_outputs/Hera_Parametric_20261110/"
NAME = "Hera_Parametric_20261110"
all_systems_jldfile = "/home/arnav/Parametric/Ares_outputs/Ares_MaxEnt_20261117/Ares_MaxEnt_20261117.jld2"  # correct this
N_constraints = 130     # 65 total images
Total_systems = 19
println("N_constrain = $N_constraints")
clustername = "Hera"
solo_file_flag = false
plot_individual_src = false
save_td_flag = false
jackknife_flag = true
r_factor_flag = false
r_factors = []

if clustername == "SMACS0723"
    X_lim_plot = 50.0
    Y_lim_plot = 50.0
    kappa_range = (0, 2.0)
elseif clustername == "Hera"
    X_lim_plot = 70.0
    Y_lim_plot = 70.0
    X_lim = 100.0
    Y_lim = 100.0
    kappa_range = (0, 2.70)
elseif clustername == "Ares"
    X_lim_plot = 100.0
    Y_lim_plot = 100.0
    X_lim = 120.0
    Y_lim = 120.0
    kappa_range = (0, 3.0)
elseif clustername == "AS1063"
    X_lim_plot = 75.0
    Y_lim_plot = 75.0
    kappa_range = (0, 2.25)
else
    X_lim_plot = 100.0
    Y_lim_plot = 100.0
    kappa_range = (0, 3.0)
end
kappa_dev_range = (-2.0, 2.0)
mag_dev_range = (-4.0, 4.0)

function load_fitsfile(filename::String)

    local gridx_fits, gridy_fits, kappa, gamma1, gamma2

    FITS("/home/arnav/FreeFormModelling/$(filename)_data/kappa_z9_0.fits") do f
        hdr = read_header(f[1])
        kappa = read(f[1])

        NX = hdr["NAXIS1"]
        NY = hdr["NAXIS2"]

        pixel_scale = hdr["CDELT1"] * 3600.0  # Convert degrees to arcseconds
        CRVAL1 = hdr["CRVAL1"] * 3600.0
        CRVAL2 = hdr["CRVAL2"] * 3600.0
        CRPIX1 = hdr["CRPIX1"]
        CRPIX2 = hdr["CRPIX2"]

        X_max = (NX - CRPIX1) * pixel_scale + CRVAL1
        Y_max = (NY - CRPIX2) * pixel_scale + CRVAL2

        gridx_fits, gridy_fits = Lenses.get_meshgrid(X_max, Y_max, pixel_scale)
    end

    FITS("/home/arnav/FreeFormModelling/$(filename)_data/gammax_z9_0.fits") do f
        gamma1 = read(f[1])
    end

    FITS("/home/arnav/FreeFormModelling/$(filename)_data/gammay_z9_0.fits") do f
        gamma2 = read(f[1])
    end

    return gridx_fits[2:end, 2:end], gridy_fits[2:end, 2:end], kappa, gamma1, gamma2    # because the fits arrays are 2048, but grid_fits are 2049
end

function refine_map(map_coarse::M, gridx::M, gridy::M, new_grid_limx::T, new_grid_limy::T, resolution::T, order::Int) where {T <:RV, M <: ROA}

    x_nodes = range(gridx[1, 1], stop=gridx[end, 1], length=size(gridx, 2))
    y_nodes = range(gridy[1, 1], stop=gridy[1, end], length=size(gridy, 1))

    if order == 1
        itp = interpolate(map_coarse, BSpline(Linear()))
    elseif order == 2
        itp = interpolate(map_coarse, BSpline(Quadratic(Line(OnGrid()))))
    elseif order == 3
        itp = interpolate(map_coarse, BSpline(Cubic(Line(OnGrid()))))
    else
        error("Unsupported interpolation order $order. upto cubic(3) is allowed.")
    end
    
    itp = scale(itp, x_nodes, y_nodes)

    x_fine, y_fine = Lenses.get_meshgrid(new_grid_limx, new_grid_limy, resolution)

    map_fine = itp.(x_fine, y_fine)

    return map_fine, x_fine, y_fine

end

# check this function
function get_time_delays_all(model, lens, adis, x_grid, y_grid, cosmo; match_tol = 2.0)

    zd = model.observation.z_d
    Dd = Cosmology.angular_diameter_distance(cosmo, 0.0, zd)

    all_delays = Vector{Vector{Float64}}()      # one entry per knot, in observed-image order

    ax_grid, ay_grid = Lenses.get_deflection(lens, x_grid, y_grid)

    for (sid, src) in enumerate(model.source_config.sources)
        adis_value = adis[sid]

        for knot in src.knots
            β_knot = LensModel._get_source_position(lens, knot, adis_value)
            images = Lenses.get_image(lens, x_grid, y_grid, ax_grid, ay_grid, adis_value, β_knot)

            delays = fill(NaN, length(knot.x))

            if !isempty(images)
                imx = [p[1] for p in images]
                imy = [p[2] for p in images]
                t = Lenses.get_time_delay(lens, imx, imy, adis_value, zd, Dd, β_knot)

                used = falses(length(imx))      # predicted images already matched

                for j in eachindex(knot.x)
                    d = hypot.(imx .- knot.x[j], imy .- knot.y[j])
                    d[used] .= Inf              # exclude already-matched images
                    k = argmin(d)
                    if d[k] <= match_tol        # also false if everything is Inf
                        delays[j] = t[k]
                        used[k] = true          # only consume it on a real match
                    else
                        @warn "No match found for knot $j of source $sid (min distance = $(d[k]))"
                    end
                end

                # relative to the earliest-arriving matched image
                valid = filter(!isnan, delays)
                isempty(valid) || (delays .-= minimum(valid))
            end
            println("got time-delays for $(sid)")
            flush(stdout)
            push!(all_delays, delays)
        end
    end

    return all_delays
end

function add_clusterimages(model::LensModel.ModelConfig) 
    """
    returns list of makie points for cluster images.
    """
    makie_points = []
    for (sid, src) in enumerate(model.source_config.sources)
        for knot in src.knots
            x = knot.x
            y = knot.y
            images_obs = [(xi, yi) for (xi, yi) in zip(x, y)]
            append!(makie_points, [Point2f(pt) for pt in images_obs])
        end
    end
    return makie_points
end

function main()

    if jackknife_flag
        iter_list = 1:Total_systems
    elseif r_factor_flag
        iter_list = r_factors
    elseif solo_file_flag
        iter_list = [0]  # Only one iteration for the solo file
    else
        println("Invalid flag specified.")
        exit(1)
    end

    for item in iter_list

        time_ex_start = time()
        
        if jackknife_flag
            if item > 27
                name = "Hera_Parametric_JK_$(item)_20261201"
            else
                name = "Hera_Parametric_JK_$(item)_20261130"
            end
        elseif r_factor_flag
            name = "Hera_Parametric_r_$(item)_20261129"
        elseif solo_file_flag
            name = "$(NAME)"
        end

        # Read the JLD2 file
        jldopen("$(path)$(name).jld2", "r") do data
            # Read data
            model = data["model"]
            results = data["optimizer"]
            chains = data["chains"]
            logL = data["logL"]

            if jackknife_flag
                # loading the all_systems file
                data_all = load(all_systems_jldfile)
                model_all = data_all["model"]
                results_all = data_all["optimizer"]
                chains_all = data_all["chains"]
                logL_all = data_all["logL"]
            end
            
            free_params = LensModel.free_parameter_names(model)
            t0 = time()
            k = length(free_params)
            println("Number of free parameters: $k")
            println("Free parameters loaded: $free_params")
            println("----------------------------------------")
            best_theta, log_post, lower_err, upper_err = LensModel.get_best_fit_parameters(logL, chains=chains, burn_in=0.2, with_errors=true, thin=1)
            println("Best fit parameters loaded: $best_theta")
            println("Time taken to load best fit parameters: $(time() - t0) seconds")
            println("----------------------------------------")
            flush(stdout)

            # Get the best fit lens model
            best_lens, best_logL = LensModel.get_best_model(model, chains, logL)
            best_lens_all, best_logL_all = LensModel.get_best_model(model_all, chains_all, logL_all)
            println("Best log-likelihood in source plane is : $(best_logL)")

            # Construct grid
            FOV = model.observation.FOV
            pixel_scale = model.observation.pixel_scale
            x_grid, y_grid = Lenses.get_meshgrid(0.5 * FOV[1], 0.5 * FOV[2], pixel_scale)
            X_lim = 0.5*FOV[1]
            Y_lim = 0.5*FOV[2]

            param_ref = Dict(p.key => p.refer for p in model.parameters)
            pvals     = LensModel.LensModelUtils.param_dict(model, best_theta, param_ref)
            param_ref_all = Dict(p.key => p.refer for p in model_all.parameters)
            cosmo     = LensModel.LensModelUtils.current_cosmology(model, param_ref)
            cosmo_all = LensModel.LensModelUtils.current_cosmology(model_all, param_ref_all)
            adis      = LensModel.LensModelUtils.adis_current(model, param_ref, cosmo)
            adis_all  = LensModel.LensModelUtils.adis_current(model_all, param_ref_all, cosmo_all)
            ax_all, ay_all    = LensModel.LensModelUtils.lens_quantities_def(model, best_lens)
            A_all     = LensModel.LensModelUtils.lens_quantities_jac(model, best_lens)

            zs_ = 9
            zd_ = model.observation.z_d
            cosmo = Cosmology.init_cosmology()      # default cosmo
            Dds_ = Cosmology.angular_diameter_distance(cosmo, zd_, zs_)
            Ds_ = Cosmology.angular_diameter_distance(cosmo, 0.0, zs_)
            adis_9 = Dds_ / Ds_

            cc_fig, cc_axes = Lenses.plot_image_plane(best_lens, x_grid, y_grid, adis_9, two_panel = true, figure_size = (1200,600))        # saving critical curves
            xlims!(cc_axes[1], -X_lim_plot, X_lim_plot)
            ylims!(cc_axes[1], -Y_lim_plot, Y_lim_plot)
            xlims!(cc_axes[2], -X_lim_plot, X_lim_plot)
            ylims!(cc_axes[2], -Y_lim_plot, Y_lim_plot)
            save("$(path)$(name)_critical_curves.png", cc_fig)

            kappa_plot = time()
            best_kappa9, best_gamma19, best_gamma29 = Lenses.get_kappa_gamma(best_lens, x_grid, y_grid, adis_9)

            kappa_fig, kappa_axes = Lenses.plot_sky(0.5*FOV[1], 0.5*FOV[2], figure_size = (500, 400))
            hm = heatmap!(kappa_axes, x_grid[:,1], y_grid[1,:], best_kappa9, colormap = :turbo, colorrange = kappa_range)
            cb = Colorbar(kappa_fig[1,2], hm; label = L"\kappa")
            xlims!(kappa_axes, -X_lim_plot, X_lim_plot)
            ylims!(kappa_axes, -Y_lim_plot, Y_lim_plot)
            save("$(path)$(name)_kappa_map.png", kappa_fig) 
            println("kappa maps plotted in $(time() - kappa_plot) sec")

            mag_plot = time()
            best_mag9 = Lenses.get_magnification_image(best_lens, x_grid, y_grid, adis_9)

            mag_fig, mag_axes = Lenses.plot_sky(0.5*FOV[1], 0.5*FOV[2], figure_size = (500, 400))
            hm = heatmap!(mag_axes, x_grid[:,1], y_grid[1,:], abs.(best_mag9), colormap = :turbo, colorrange = (0,100))
            cb = Colorbar(mag_fig[1,2], hm; label = L"|\mu|")
            xlims!(mag_axes, -X_lim_plot, X_lim_plot)
            ylims!(mag_axes, -Y_lim_plot, Y_lim_plot)
            save("$(path)$(name)_magnification_map.png", mag_fig)
            println("magnification maps plotted in $(time() - mag_plot) sec")

            if jackknife_flag
                # plot and find rms of excluded system.
                time_plt_JK_start = time()
                LensModel.plot_best_model(model_all, chains_all, logL_all, two_panel = true, source=item, plot_name="$(path)$(name)_JKexcluded_$(item).png")
                println("JK 2-panel plotting time: $(time() - time_plt_JK_start) seconds")
                excluded_src = model_all.source_config.sources[item]
                adis_excluded = adis_all[item]
                alpha_grid_start = time()
                ax_grid, ay_grid = Lenses.get_deflection(best_lens_all, x_grid, y_grid)
                println("Alpha grid calculation time: $(time() - alpha_grid_start) seconds")
                flush(stdout)
                for (k, knot) in enumerate(excluded_src.knots)
                    n = length(knot.x)
                    knot_dist = fill(NaN, n)

                    β_knot_ex = LensModel._get_source_position(best_lens_all, knot, adis_excluded)
                    images_ex = Lenses.get_image(best_lens_all, x_grid, y_grid, ax_grid, ay_grid, adis_excluded, β_knot_ex)
                    if isempty(images_ex)
                        @warn "No predicted images for knot $k of Jackknife $item"
                        println("Knot $k, Jackknife $item: RMS=N/A  matched=0/$n  missing=$n  n_pred=0")
                        continue
                    end
                    pred_x = Float64[p[1] for p in images_ex]
                    pred_y = Float64[p[2] for p in images_ex]
                    n_pred = length(pred_x)
                    x = knot.x
                    y = knot.y
                    sse = 0.0
                    n_matched = 0
                    n_missing = 0

                    for i in 1:n
                        if isempty(pred_x)
                            println("Distance for knot $k, image $i of Jackknife $item: MISSING")
                            n_missing += 1
                            continue
                        end

                        # Distances to all remaining candidates
                        dx = @. pred_x - x[i]
                        dy = @. pred_y - y[i]
                        dist_sq = @. dx^2 + dy^2

                        # Closest predicted image
                        best_idx = argmin(dist_sq)
                        d2 = dist_sq[best_idx]
                        dist = sqrt(d2)
                        sse += d2
                        n_matched += 1

                        knot_dist[i] = dist
                        println("Distance for knot $k, image $i of Jackknife $item: $dist")

                        # Remove this candidate so it can't be matched twice
                        deleteat!(pred_x, best_idx)
                        deleteat!(pred_y, best_idx)
                    end

                    knot_rms = n_matched > 0 ? sqrt(sse / n_matched) : NaN
                    println("RMS for knot $k for Jackknife $item: $knot_rms",
                            "  matched=$n_matched/$n  missing=$n_missing  n_pred=$n_pred")
                end
            end

            # plot deviation from the truth
            if clustername == "Hera" || clustername == "Ares"

                res = abs(x_grid[1,1] - x_grid[2,1])
                order = 3

                gridx_fits, gridy_fits, kappa, gamma1, gamma2 = load_fitsfile(clustername)
                Hera_offset = 0.0      # Hera image coordinates were offset by 12 in x direction, so we need to correct for that
                if clustername == "Hera"
                    gridx_fits .+= Hera_offset
                end
                kappa = Float64.(kappa)  # Ensure kappa is of type Float64
                gamma1 = Float64.(gamma1)  # Ensure gamma1 is of type Float64
                gamma2 = Float64.(gamma2)  # Ensure gamma2 is of type Float64

                flush(stdout)
                println("interpolating...")
                # interpolate to a particular grid

                refinestart = time()
                kappa_finefits, x_fine, y_fine = refine_map(kappa, gridx_fits, gridy_fits, X_lim, Y_lim, res, order)
                gamma1_finefits, _, _ = refine_map(gamma1, gridx_fits, gridy_fits, X_lim, Y_lim, res, order)
                gamma2_finefits, _, _ = refine_map(gamma2, gridx_fits, gridy_fits, X_lim, Y_lim, res, order)
                magstrt = time()
                println("interpolation done in ", magstrt - refinestart, " seconds.")
                mag_finefits = @. 1.0 / ((1.0 - kappa_finefits)^2 - (gamma1_finefits^2 + gamma2_finefits^2))
                println("magnification calculated in ", time() - magstrt, " seconds.")
                flush(stdout)

                sd_fig, sd_axes = Lenses.plot_sky(0.5*FOV[1], 0.5*FOV[2], figure_size = (500, 400))
                hm = heatmap!(sd_axes, x_grid[:,1], y_grid[1,:], (best_kappa9 .- kappa_finefits)./kappa_finefits, colormap = :BrBG, colorrange = kappa_dev_range)
                cb = Colorbar(sd_fig[1,2], hm; label = L"\delta \kappa/\kappa_{truth}")
                xlims!(sd_axes, -X_lim_plot, X_lim_plot)
                ylims!(sd_axes, -Y_lim_plot, Y_lim_plot)
                save("$(path)$(name)_best_kappareldev_map.png", sd_fig)

                mag_fig, mag_axes = Lenses.plot_sky(0.5*FOV[1], 0.5*FOV[2], figure_size = (500, 400))
                hm = heatmap!(mag_axes, x_grid[:,1], y_grid[1,:], (best_mag9 .- mag_finefits)./mag_finefits, colormap = :BrBG, colorrange = mag_dev_range)
                cb = Colorbar(mag_fig[1,2], hm; label = L"\delta \mu/\mu_{truth}")
                xlims!(mag_axes, -X_lim_plot, X_lim_plot)
                ylims!(mag_axes, -Y_lim_plot, Y_lim_plot)
                save("$(path)$(name)_best_magreldev_map.png", mag_fig)

            end

            logL_img, β_mod_s, θ_mod_s, all_converged = LensModel.Likelihood.logL_imageplane_fast(model, best_lens, adis, ax_all, ay_all, A_all)
            println("Log-likelihood for the best fit model in image plane is: $(logL_img)")
            println("All sources converged: $(all_converged)")
            flush(stdout)

            # Get rms
            println("Calculating best fit rms...")
            t0 = time()
            LensModel.get_best_fit_rms(model, chains, logL)
            println("Time taken to calculate best fit rms: $(time() - t0) seconds")
            println("----------------------------------------")
            flush(stdout)
            # get aic and bic
            AIC = LensModel.get_AIC(model, logL)
            BIC = LensModel.get_BIC(model, logL, N_constraints)
            println("# Free parameters: $k")
            println("# Constraints: $N_constraints")
            println("SOURCE PLANE AIC and BIC:")
            println("AIC: $AIC")
            println("BIC: $BIC")
            println("IMAGE PLANE  AIC and BIC:")
            img_AIC = -2.0 * logL_img + 2.0 * k
            img_BIC = -2.0 * logL_img + k * log(N_constraints)
            println("AIC: $img_AIC")
            println("BIC: $img_BIC")
            flush(stdout)

            # MCMC diagnostics
            println("----------------------------------------")
            t0 = time()
            println("MCMC diagnostics:")
            LensModel.print_gr_report(chains, free_param_names = free_params, burn_in=0.4)
            LensModel.autocorrelation(chains, free_param_names=free_params, burn_in=0.4)
            LensModel.acceptance_rate(chains, burn_in=0.4)
            println("Time taken for MCMC diagnostics: $(time() - t0) seconds")
            println("----------------------------------------")
            flush(stdout)

            # Model plots
            println("Plotting modelling results...")
            t0 = time()
            fig_corner = LensModel.plot_corner(chains, logL, free_parameter_names=free_params, burn_in=0.3, plot_name="$(path)$(name)_corner_plot.png")
            fig_trace = LensModel.plot_trace(chains, free_parameter_names=free_params, burn_in=0.3, plot_name="$(path)$(name)_trace_plot.png")
            println("Time taken to plot modelling results: $(time() - t0) seconds")
            println("Done plotting modelling results.")
            flush(stdout)

            if plot_individual_src
                t0 = time()
                # plotting each individual image system predictions
                n_sources = length(model.source_config.sources)
                plot_sids = collect(1:n_sources)
                for sid in plot_sids
                    LensModel.plot_best_model(model, chains, logL, two_panel = true, source=sid, plot_name="$(path)$(name)_best_model_$(sid).png")
                end
                println("Time taken to plot individual source predictions: $(time() - t0) seconds")
            end

            println("fits saved")

        end
    end
end

time_end = time()

println("Total time taken: $(time_end - time_start) seconds")
