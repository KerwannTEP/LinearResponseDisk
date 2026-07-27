function generate_modes!()

    if (HAS_GAS && !HAS_STARS) # Gas and no stars
        generate_modes_gas!()

    elseif (HAS_STARS && !HAS_GAS) # Stars and no gas
        if (alphaM == 0.0)
            generate_modes_stellar!()
        else
            generate_modes_stellar_rotation!()
        end

    else # Stars and gas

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

        println("--------------------------------")
        println("Constructing W matrices ...")
        # call the function to construct W matrices
        LinearResponse.RunWmat(model_even,FHT_even,basis_even,params_even)

        println("--------------------------------")
        println("Computing the G functions ...")
        # call the function to compute G(u) functions
        LinearResponse.RunGfunc(distributionfunction_even,FHT_even,params_even)

        println("--------------------------------")
        println("Computing the Xi decomposition coefficients ...")
        # call the function to compute Xi decomposition coefficients
        LinearResponse.compute_response_coefficients(FHT_even,params_even)

        println("--------------------------------")
        println("Preparing the stellar matrix H ...")
        matrixH_even, tabaHcoef_even, tabωminωmax_even = LinearResponse.PrepareM(params_even)


        ##############################
        # Total component component
        ##############################

        println("--------------------------------")
        println("Sampling the frequency space ...")
        println("--------------------------------")

        nbRe = 200
        nbIm = 200

        omegaReMin = -2.0
        omegaReMax = 2.0
        omegaImMin = 0.01
        omegaImMax = 2.0

        plt = plot_frequency_space_total(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                                model_gas, tables_basis, matrix_arrays, FHT_even, tabaHcoef_even,
                                tabωminωmax_even, params_even)


        println("--------------------------------")
        println("Searching for unstable modes ...")
        println("--------------------------------")
        
        tol = 1e-15

        dRe = 0.01
        dIm = 0.01

        @time omega_dominant = find_fastest_mode(omegaReMin, omegaReMax, 
                                omegaImMin, omegaImMax, 
                                model_gas, tables_basis, matrix_arrays, 
                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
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

            mkpath("data/figures/")
            savefig(plt, "data/figures/angle_detE_eps_mode_total.pdf")
                
            display(plt)
            readline()

            println("--------------------------------")
            println("Computing the shape of the modes ...")
            println("--------------------------------")

            Lmax = 0.75

            nbx = 100
            nby = 100

            ang_gas_max, ang_stellar_max = plot_shape_modes_total!(Lmax, nbx, nby, omega_dominant, model_gas, tables_basis, matrix_arrays,
                                                                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even)

            Rmin = 0.0
            Rmax = 2.0
            nbR = 200

            plot_shape_radial_modes_total!(Rmin, Rmax, nbR, ang_gas_max, ang_stellar_max, omega_dominant, model_gas, tables_basis, matrix_arrays,
                                        FHT_even, tabaHcoef_even, tabωminωmax_even, params_even)


        end

        
        println("--------------------------------")
        println("Saving data ...")
        println("--------------------------------")     

        if (isnothing(omega_dominant))
            save_data_total!(0.0 + 0.0im)
        else
            save_data_total!(omega_dominant)
        end

        return nothing

    end

end


function compute_dominant_modes!()

    if (HAS_GAS && !HAS_STARS) # Gas and no stars
        compute_dominant_modes_gas!()

    elseif (HAS_STARS && !HAS_GAS) # Stars and no gas
        if (alphaM == 0.0)
            compute_dominant_modes_stellar!()
        else
            compute_dominant_modes_stellar_rotation!()
        end

    else # Stars and gas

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

        println("--------------------------------")
        println("Constructing W matrices ...")
        # call the function to construct W matrices
        LinearResponse.RunWmat(model_even,FHT_even,basis_even,params_even)

        println("--------------------------------")
        println("Computing the G functions ...")
        # call the function to compute G(u) functions
        LinearResponse.RunGfunc(distributionfunction_even,FHT_even,params_even)

        println("--------------------------------")
        println("Computing the Xi decomposition coefficients ...")
        # call the function to compute Xi decomposition coefficients
        LinearResponse.compute_response_coefficients(FHT_even,params_even)

        println("--------------------------------")
        println("Preparing the stellar matrix H ...")
        matrixH_even, tabaHcoef_even, tabωminωmax_even = LinearResponse.PrepareM(params_even)


        ##############################
        # Total component component
        ##############################

        println("--------------------------------")
        println("Searching for unstable modes ...")
        println("--------------------------------")


        omegaReMin = -2.0
        omegaReMax = 2.0
        omegaImMin = 0.01
        omegaImMax = 2.0

        dRe = 0.01
        dIm = 0.01
        tol = 1e-15

        @time omega_dominant = find_fastest_mode(omegaReMin, omegaReMax, 
                                omegaImMin, omegaImMax, 
                                model_gas, tables_basis, matrix_arrays, 
                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                dRe, dIm, tol)

        println("--------------------------------")
        println("Saving data ...")
        println("--------------------------------")     

        if (isnothing(omega_dominant))
            println("Dominant mode : No modes.")
            save_data_total!(0.0 + 0.0im)
        else
            println("Dominant mode : $(omega_dominant)")

            overlap_rad, overlap_ang = compute_overlap(omega_dominant, model_gas,
                        tables_basis, matrix_arrays, FHT_even,
                        tabaHcoef_even, tabωminωmax_even,  params_even)

            println("Radial  overlap value : $(overlap_rad)")
            println("Angular overlap value : $(overlap_ang)")

            if (m != 0)
                angle_shift = acos(overlap_ang)/m
                println("Angular overlap angle : $(angle_shift*180/pi) °")
            else # m = 0
                angle_shift = 0.0
                println("Angular overlap angle : $(angle_shift*180/pi) °")
            end

            Lmax = 1.5
            nbx = 200
            nby = 200

            Rmin = 0.0
            Rmax = Lmax * sqrt(2)
            nbR = 200

            @time gas_arm_width, stellar_arm_width = compute_arm_width_modes_total!(Lmax, nbx, nby, Rmin, Rmax, nbR, omega_dominant, model_gas, tables_basis, matrix_arrays,
                                                                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even)

            save_data_total!(omega_dominant, overlap_rad, overlap_ang, gas_arm_width, stellar_arm_width)
        end

        println("--------------------------------")

        return nothing 

    end

end