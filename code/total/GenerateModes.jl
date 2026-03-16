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

        # omegaReMin = 0.001
        # omegaReMax = 1.0
        # omegaImMin = 0.001
        # omegaImMax = 0.1

        omegaReMin = 0.01
    omegaReMax = 2.0
    omegaImMin = 0.01
    omegaImMax = 2.0

        plot_frequency_space_total!(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                                model_gas, tables_basis, matrix_arrays, FHT_even, tabaHcoef_even,
                                tabωminωmax_even, params_even)


        println("--------------------------------")
        println("Searching for unstable modes ...")
        println("--------------------------------")

        # omegaReMin = 0.001
        # omegaReMax = 1.0
        # omegaImMin = 0.001
        # omegaImMax = 0.1

        nbRe = 10
        nbIm = 10
        separation = 0.01

        tab_modes = find_modes_total(omegaReMin, omegaReMax, nbRe,
                                omegaImMin, omegaImMax, nbIm,
                                model_gas, tables_basis, matrix_arrays, 
                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                separation)

        println("List of the unstable modes : ")
        display(tab_modes)


        println("--------------------------------")
        println("Plotting the unstable modes ...")
        println("--------------------------------")

        plt = scatter( real.(tab_modes), imag.(tab_modes),
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title="Modes of the gas+stars",
                xlims=(omegaReMin, omegaReMax),
                ylims=(omegaImMin, omegaImMax),
                c=:red,
                frame=:box,
                legend=false)

        mkpath("data/figures/")
        savefig(plt, "data/figures/modes_total.pdf")

        display(plt)
        readline()


        println("--------------------------------")
        println("Computing the shape of the modes ...")
        println("--------------------------------")

        Lmax = 2.0

        nbx = 100
        nby = 100

        plot_shape_modes_total!(Lmax, nbx, nby, tab_modes, model_gas, tables_basis, matrix_arrays,
                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even)

        
        println("--------------------------------")
        println("Saving data ...")
        println("--------------------------------")     

        save_data_total!(tab_modes, separation)

        return nothing

    end

end


function compute_dominant_modes!()

    if (HAS_GAS && !HAS_STARS) # Gas and no stars
        compute_dominant_modes_gas!()

    elseif (HAS_STARS && !HAS_GAS) # Stars and no gas
        compute_dominant_modes_stellar!()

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

        # omegaReMin = 0.0001
        # omegaReMax = 1.0
        # omegaImMin = 0.0001
        # omegaImMax = 0.1

                omegaReMin = 0.01
    omegaReMax = 2.0
    omegaImMin = 0.01
    omegaImMax = 2.0
    
        nbRe = 10
        nbIm = 10
        separation = 0.01

        # omega_dominant = find_dominant_modes_total(omegaReMin, omegaReMax, nbRe,
        #                         omegaImMin, omegaImMax, nbIm,
        #                         model_gas, tables_basis, matrix_arrays, 
        #                         FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
        #                         separation)

        omega_dominant = find_dominant_modes_total_opti(omegaReMin, omegaReMax, nbRe,
                                omegaImMin, omegaImMax, nbIm,
                                model_gas, tables_basis, matrix_arrays, 
                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                                separation)


        println("--------------------------------")
        println("Saving data ...")
        println("--------------------------------")     

        println("Dominant mode : $(omega_dominant)")

        save_dominant_mode_total!(omega_dominant, separation)

        return nothing 

    end

end