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

    nbRe = 200
    nbIm = 200

    omegaReMin = pattern_speed_min
    omegaReMax = pattern_speed_max
    omegaImMin = growth_rate_min
    omegaImMax = growth_rate_max

    plt = plot_frequency_space_gas!(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                                model, tables_basis, matrix_arrays)


    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")
    
    dRe = 0.01
    dIm = 0.01
    tol = 1e-15

    @time omega_dominant = find_fastest_mode(omegaReMin, omegaReMax,
                            omegaImMin, omegaImMax,
                            model, tables_basis, matrix_arrays, dRe, dIm, tol)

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

        mkpath("data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
        savefig(plt, "data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/angle_detE_eps_mode_gas.pdf")
            
        display(plt)
        readline()

        println("--------------------------------")
        println("Computing the shape of the modes ...")
        println("--------------------------------")


        nbx = 100
        nby = 100

        plot_shape_modes_gas!(Lmax, nbx, nby, omega_dominant, model, tables_basis, matrix_arrays)
    end


    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")

    if (isnothing(omega_dominant))
        save_data_gas!(0.0 + 0.0im)
    else
        save_data_gas!(omega_dominant)
    end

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

    omegaReMin = pattern_speed_min
    omegaReMax = pattern_speed_max
    omegaImMin = growth_rate_min
    omegaImMax = growth_rate_max
    
    dRe = 0.01
    dIm = 0.01
    tol = 1e-15

    @time omega_dominant = find_fastest_mode(omegaReMin, omegaReMax,
                            omegaImMin, omegaImMax,
                            model, tables_basis, matrix_arrays, dRe, dIm, tol)

    println("--------------------------------")
    println("Saving data ...")
    println("--------------------------------")

    if (isnothing(omega_dominant))
        println("Dominant mode : No modes.")
        save_data_gas!(0.0 + 0.0im)
    else
        println("Dominant mode : $(omega_dominant)")
        save_data_gas!(omega_dominant)
    end

    println("--------------------------------")

    return nothing

end