function generate_modes_total_rotation!()

    ##############################
    # Gas component
    ##############################

    println("--------------------------------")
    println("Creating the gas model ...")
    println("gamma = ", pref_polytrope)

    params_model = ParametersGas(G, pref_polytrope, exp_polytrope)
    model_gas = ModelGas(_Sigma0_KP, _psi0_KP, 
                    _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                    _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                    _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                    params_model)


    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    println("--------------------------------")
    println("Constructing the basis ...")

    params_basis = ParametersBasis(G, ac)
    tables_basis = TableBasis(params_basis, m, nmax, nbxi,
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi))

    @time fill_tables!(tables_basis)
    @time matrix_arrays = MatrixArrays_create(model_gas, tables_basis)

    ##############################
    # Stellar component
    ##############################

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

    plt = plot_frequency_space_total_rotation(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                            model_gas, tables_basis, matrix_arrays, 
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
                            model_gas, tables_basis, matrix_arrays, 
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

        mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
        savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/angle_detE_eps_mode_total_alphaM_$(alphaM).pdf")
            
        display(plt)
        readline()

        println("--------------------------------")
        println("Computing the shape of the modes ...")
        println("--------------------------------")

        nbx = 400
        nby = 400

        plot_shape_modes_total_rotation!(Lmax, nbx, nby, omega_dominant, model_gas, tables_basis, matrix_arrays,
                                                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                                                FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

        test_dSigma_R_total_rotation!(0.0, Rmax_DF, 50, 100, 100, omega_dominant, 
                        model_gas, model_even, tables_basis, basis_even, matrix_arrays,
                        distributionfunction_even, FHT_even, tabaHcoef_even, tabωminωmax_even, params_even, 
                        distributionfunction_odd, FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)


        println("--------------------------------")
        println("Computing delta F ...")
        println("--------------------------------")

        k1 = -1
        nbR = 100
        nbV = 100
        plot_deltaFk_total_Ra_Va_rotation!(k1, Rmax_DF, nbR, nbV, omega_dominant, 
                                    model_gas, model_even, tables_basis, basis_even, matrix_arrays, 
                                    distributionfunction_even, FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                    distributionfunction_odd, FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

        nbR = 100
        nbvR = 100
        nbvphi = 100
        plot_deltaF_total_R_vR_rotation!(phi_DF, Rmax_DF, nbR, nbvR, nbvphi, omega_dominant,
                                    model_gas, model_even, tables_basis, basis_even, matrix_arrays, 
                                    distributionfunction_even, FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                    distributionfunction_odd, FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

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



function compute_dominant_modes_total_rotation!()

    ##############################
    # Gas component
    ##############################

    println("--------------------------------")
    println("Creating the gas model ...")
    println("gamma = ", pref_polytrope)

    params_model = ParametersGas(G, pref_polytrope, exp_polytrope)
    model_gas = ModelGas(_Sigma0_KP, _psi0_KP, 
                    _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                    _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                    _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                    params_model)


    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    println("--------------------------------")
    println("Constructing the basis ...")

    params_basis = ParametersBasis(G, ac)
    tables_basis = TableBasis(params_basis, m, nmax, nbxi,
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi))

    @time fill_tables!(tables_basis)
    @time matrix_arrays = MatrixArrays_create(model_gas, tables_basis)

    ##############################
    # Stellar component
    ##############################

    println("--------------------------------")
    println("Creating the stellar model ...")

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


    ##############################
    # Total component component
    ##############################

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
                            model_gas, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd,
                            dRe, dIm, tol)

    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")  

    if (isnothing(omega_dominant))
        println("Dominant mode : No modes.")
        save_data_total!(0.0 + 0.0im)
    else
        println("Dominant mode : $(omega_dominant)")

        overlap_rad, overlap_ang = compute_overlap_rotation(omega_dominant, model_gas,
                    tables_basis, matrix_arrays, 
                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                    FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

        println("Radial  overlap value : $(overlap_rad)")
        println("Angular overlap value : $(overlap_ang)")

        if (m != 0)
            angle_shift = acos(overlap_ang)/m
            println("Angular overlap angle : $(angle_shift*180/pi) °")
        else # m = 0
            angle_shift = 0.0
            println("Angular overlap angle : $(angle_shift*180/pi) °")
        end

        nbx = 400
        nby = 400

        @time gas_arm_width, stellar_arm_width = compute_arm_width_modes_total_rotation!(Lmax, nbx, nby, omega_dominant, model_gas, tables_basis, matrix_arrays,
                                                                        FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                                                        FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

        save_data_total!(omega_dominant, overlap_rad, overlap_ang, gas_arm_width, stellar_arm_width)
    end

    println("--------------------------------")

    return nothing 

end