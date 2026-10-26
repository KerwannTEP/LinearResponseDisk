function generate_modes_stellar_rotation!()

    println("--------------------------------")
    println("Creating stellar model ...")
    println("--------------------------------")

    model_even, FHT_even, basis_even, params_even, distributionfunction_even = stellar_model_setup_even()
    model_odd, FHT_odd, basis_odd, params_odd, distributionfunction_odd = stellar_model_setup_odd()

    println("--------------------------------")
    println("Constructing W matrices ...")
    # call the function to construct W matrices
    LinearResponse.RunWmat(model_even,FHT_even,basis_even,params_even)
    LinearResponse.RunWmat(model_odd,FHT_odd,basis_odd,params_odd)

    println("--------------------------------")
    println("Computing the G functions ...")
    # call the function to compute G(u) functions
    LinearResponse.RunGfunc(distributionfunction_even,FHT_even,params_even)
    LinearResponse.RunGfunc(distributionfunction_odd,FHT_odd,params_odd)

    println("--------------------------------")
    println("Computing the Xi decomposition coefficients ...")
    # call the function to compute Xi decomposition coefficients
    LinearResponse.compute_response_coefficients(FHT_even,params_even)
    LinearResponse.compute_response_coefficients(FHT_odd,params_odd)

    println("--------------------------------")
    println("Preparing the stellar matrix H ...")
    # Preparing the response matrix calculation
    matrixH_even, tabaHcoef_even, tabωminωmax_even = LinearResponse.PrepareM(params_even)
    matrixH_odd, tabaHcoef_odd, tabωminωmax_odd = LinearResponse.PrepareM(params_odd)

    # Total matrix : matrixH = matrixH_even + alphaM * matrixH_odd

    println("--------------------------------")
    println("Sampling the frequency space ...")
    println("--------------------------------")
    
    nbRe = 200
    nbIm = 200

    omegaReMin = pattern_speed_min
    omegaReMax = pattern_speed_max
    omegaImMin = growth_rate_min
    omegaImMax = growth_rate_max

    plt = plot_frequency_space_stellar_rotation(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                                       FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                       FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

    
    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")
    
    dRe = 0.01
    dIm = 0.01
    tol = 1e-15

    @time omega_dominant = find_fastest_mode_rotation(omegaReMin, omegaReMax, 
                            omegaImMin, omegaImMax, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd,
                            dRe, dIm, tol)


    println("--------------------------------")

    if (isnothing(omega_dominant))
        println("Dominant mode : No modes.")
    else
        println("Dominant mode : $(omega_dominant)")

        scatter!(plt, [real(omega_dominant)], [imag(omega_dominant)], 
                markercolor = :white,          # fill color
                markerstrokecolor = :black,    # border color
                markersize = 5,
                markerstrokewidth = 2,
                xlims=(omegaReMin, omegaReMax),
                ylims=(omegaImMin, omegaImMax),
                frame=:box,
                label="Mode",
                legend=true)

        mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
        savefig(plt, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/angle_detE_eps_mode_stars_fstar_$(f_star)_fdisk_$(f_disk)_alphaM_$(alphaM).pdf")
            
        display(plt)
        readline()


        println("--------------------------------")
        println("Computing the shape of the modes ...")
        println("--------------------------------")


        nbx = 400
        nby = 400

        plot_shape_modes_stellar_rotation!(Lmax, nbx, nby, omega_dominant, FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                                                           FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)


        test_dSigma_R_rotation!(0.0, Rmax_DF, 50, 100, 100, omega_dominant, 
                        model_even, basis_even, distributionfunction_even, 
                        FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                        distributionfunction_odd, 
                        FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)


        println("--------------------------------")
        println("Computing delta F ...")
        println("--------------------------------")

        k1 = -1
        nbR = 100
        nbV = 100
        plot_deltaFk_stellar_Ra_Va_rotation!(k1, Rmax_DF, nbR, nbV, omega_dominant, 
                                    model_even, basis_even, distributionfunction_even, 
                                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                    distributionfunction_odd, 
                                    FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

        nbR = 100
        nbvR = 100
        nbvphi = 100
        plot_deltaF_stellar_R_vR_rotation!(phi_DF, Rmax_DF, nbR, nbvR, nbvphi, omega_dominant,
                                    model_even, basis_even, distributionfunction_even, 
                                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                    distributionfunction_odd, 
                                    FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)


    end

    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")

    if (isnothing(omega_dominant))
        save_data_stellar!(0.0 + 0.0im)
    else
        save_data_stellar!(omega_dominant)
    end

    return nothing 

end


function compute_dominant_modes_stellar_rotation!()

    println("--------------------------------")
    println("Creating stellar model ...")
    println("--------------------------------")

    model_even, FHT_even, basis_even, params_even, distributionfunction_even = stellar_model_setup_even()
    model_odd, FHT_odd, basis_odd, params_odd, distributionfunction_odd = stellar_model_setup_odd()

    println("--------------------------------")
    println("Constructing W matrices ...")
    # call the function to construct W matrices
    LinearResponse.RunWmat(model_even,FHT_even,basis_even,params_even)
    LinearResponse.RunWmat(model_odd,FHT_odd,basis_odd,params_odd)

    println("--------------------------------")
    println("Computing the G functions ...")
    # call the function to compute G(u) functions
    LinearResponse.RunGfunc(distributionfunction_even,FHT_even,params_even)
    LinearResponse.RunGfunc(distributionfunction_odd,FHT_odd,params_odd)

    println("--------------------------------")
    println("Computing the Xi decomposition coefficients ...")
    # call the function to compute Xi decomposition coefficients
    LinearResponse.compute_response_coefficients(FHT_even,params_even)
    LinearResponse.compute_response_coefficients(FHT_odd,params_odd)

    println("--------------------------------")
    println("Preparing the stellar matrix H ...")
    # Preparing the response matrix calculation
    matrixH_even, tabaHcoef_even, tabωminωmax_even = LinearResponse.PrepareM(params_even)
    matrixH_odd, tabaHcoef_odd, tabωminωmax_odd = LinearResponse.PrepareM(params_odd)

    # Total matrix : matrixH = matrixH_even + alphaM * matrixH_odd

    
    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")

    omegaReMin = pattern_speed_min
    omegaReMax = pattern_speed_max
    omegaImMin = growth_rate_min
    omegaImMax = growth_rate_max
    
    dRe = 0.01
    dIm = 0.01
    tol = 1e-15

    @time omega_dominant = find_fastest_mode_rotation(omegaReMin, omegaReMax, 
                            omegaImMin, omegaImMax, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd,
                            dRe, dIm, tol)


    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")

    if (isnothing(omega_dominant))
        println("Dominant mode : No modes.")
        save_data_stellar!(0.0 + 0.0im)
    else
        println("Dominant mode : $(omega_dominant)")
        save_data_stellar!(omega_dominant)
    end

    println("--------------------------------")

    return nothing

end