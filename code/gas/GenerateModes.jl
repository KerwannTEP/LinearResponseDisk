function generate_modes_gas!()

    println("--------------------------------")
    println("Creating gas model ...")
    println("gamma = ", pref_polytrope)

    println("M_g = $(M_g)")
    println("M_s = $(M_s)")
    println("M_h = $(M_h)")

    params_model = ParametersGas(G, pref_polytrope, exp_polytrope)
    model = ModelGas(_Sigma0_KP, _psi0_KP, 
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
    @time matrix_arrays = MatrixArrays_create(model, tables_basis)


    println("--------------------------------")
    println("Sampling the frequency space ...")
    println("--------------------------------")

    omegaReMin = 0.01
    omegaReMax = 2.0
    omegaImMin = 0.01
    omegaImMax = 2.0

    # omegaReMin = 0.0
    # omegaReMax = 1.0
    # omegaImMin = 0.0001
    # omegaImMax = 0.1

    nbRe = 200
    nbIm = 200

    plot_frequency_space_gas!(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                                model, tables_basis, matrix_arrays)


    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")

    omegaReMin = 0.01
    omegaReMax = 2.0
    omegaImMin = 0.01
    omegaImMax = 2.0

    nbRe = 10
    nbIm = 10
    separation = 0.01

    tab_modes = find_modes_gas(omegaReMin, omegaReMax, nbRe,
                            omegaImMin, omegaImMax, nbIm,
                            model, tables_basis, matrix_arrays, separation)

    println("List of the unstable modes : ")
    display(tab_modes)


    println("--------------------------------")
    println("Plotting the unstable modes ...")
    println("--------------------------------")

    plt = scatter( real.(tab_modes), imag.(tab_modes),
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title="Modes of the gas",
                xlims=(omegaReMin, omegaReMax),
                ylims=(omegaImMin, omegaImMax),
                c=:red,
                frame=:box,
                legend=false)

    mkpath("data/figures/")
    savefig(plt, "data/figures/modes_gas.pdf")

    display(plt)
    readline()


    println("--------------------------------")
    println("Computing the shape of the modes ...")
    println("--------------------------------")

    Lmax = 0.5

    nbx = 100
    nby = 100

    plot_shape_modes_gas!(Lmax, nbx, nby, tab_modes, model, tables_basis, matrix_arrays)


    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")

    save_data_gas!(tab_modes, separation)

    return nothing

end


function compute_dominant_modes_gas!()

    println("--------------------------------")
    println("Creating gas model ...")
    println("gamma = ", pref_polytrope)

    params_model = ParametersGas(G, pref_polytrope, exp_polytrope)
    model = ModelGas(_Sigma0_KP, _psi0_KP, 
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
    @time matrix_arrays = MatrixArrays_create(model, tables_basis)


    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")

    omegaReMin = 0.01
    omegaReMax = 2.0
    omegaImMin = 0.01
    omegaImMax = 2.0

    nbRe = 10
    nbIm = 10
    separation = 0.01

    # omega_dominant = find_dominant_modes_gas(omegaReMin, omegaReMax, nbRe,
    #                         omegaImMin, omegaImMax, nbIm,
    #                         model, tables_basis, matrix_arrays, separation) 
                            
    omega_dominant = find_dominant_modes_gas_opti(omegaReMin, omegaReMax, nbRe,
                            omegaImMin, omegaImMax, nbIm,
                            model, tables_basis, matrix_arrays, separation) 

    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")

    println("Dominant mode : $(omega_dominant)")

    save_dominant_mode_gas!(omega_dominant, separation)

    return nothing

end