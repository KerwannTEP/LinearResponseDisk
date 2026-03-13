function generate_modes_stellar_rotation!(alpha::Float64=alphaM)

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

    # Total matrix : matrixH = matrixH_even + alpha * matrixH_odd

    # println("--------------------------------")
    # println("Sampling the frequency space ...")
    # println("--------------------------------")
    
    # omegaReMin = 0.0
    # omegaReMax = 1.0
    # omegaImMin = 0.0001
    # omegaImMax = 0.1

    # nbRe = 200
    # nbIm = 200

    # plot_frequency_space_stellar_rotation!(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
    #                                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
    #                                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
    #                                    alpha)


    # CAUTION !!!!
    # FOR SOME REASON, REUSING omega MESSES UP WITH THE PLOTTING ABOVE !!!


    # println("--------------------------------")
    # println("Searching for unstable modes ...")
    # println("--------------------------------")

    # omegaReMin = 0.0
    # omegaReMax = 1.0
    # omegaImMin = 0.0001
    # omegaImMax = 0.1

    # nbRe = 20
    # nbIm = 20

    # separation = 0.01
    # tab_modes = find_modes_stellar(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
    #                                FHT_even, tabaHcoef_even, tabωminωmax_even, params_even, separation)

    # println("List of the unstable modes : ")
    # display(tab_modes)


    # println("--------------------------------")
    # println("Plotting the unstable modes ...")
    # println("--------------------------------")

    # plt = scatter( real.(tab_modes), imag.(tab_modes),
    #             xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
    #             title="Modes of the stars",
    #             xlims=(omegaReMin, omegaReMax),
    #             ylims=(omegaImMin, omegaImMax),
    #             c=:red,
    #             frame=:box,
    #             legend=false)

    # mkpath("data/figures/")
    # savefig(plt, "data/figures/modes_toomre.pdf")

    # display(plt)
    # readline()


    # println("--------------------------------")
    # println("Computing the shape of the modes ...")    
    # println("--------------------------------")

    # Lmax = 2.0

    # nbx = 100
    # nby = 100

    # plot_shape_modes_stellar!(Lmax, nbx, nby, tab_modes, FHT_even, tabaHcoef_even, tabωminωmax_even, params_even)


    # println("--------------------------------")
    # println("Saving data ...")
    # println("--------------------------------")

    # save_data_stellar!(tab_modes, separation)

    return nothing 

end


# function compute_dominant_modes_stellar!()

#     println("--------------------------------")
#     println("Creating stellar model ...")
#     println("--------------------------------")

#     model_even, FHT_even, basis_even, params_even, distributionfunction_even = stellar_model_setup_even()

#     println("--------------------------------")
#     println("Constructing W matrices ...")
#     # call the function to construct W matrices
#     LinearResponse.RunWmat(model_even,FHT_even,basis_even,params_even)

#     println("--------------------------------")
#     println("Computing the G functions ...")
#     # call the function to compute G(u) functions
#     LinearResponse.RunGfunc(distributionfunction_even,FHT_even,params_even)

#     println("--------------------------------")
#     println("Computing the Xi decomposition coefficients ...")
#     # call the function to compute Xi decomposition coefficients
#     LinearResponse.compute_response_coefficients(FHT_even,params_even)

#     println("--------------------------------")
#     println("Preparing the stellar matrix H ...")
#     # Preparing the response matrix calculation
#     matrixH_even, tabaHcoef_even, tabωminωmax_even = LinearResponse.PrepareM(params_even)


#     println("--------------------------------")
#     println("Searching for unstable modes ...")
#     println("--------------------------------")

#     omegaReMin = 0.0
#     omegaReMax = 1.0
#     omegaImMin = 0.0001
#     omegaImMax = 0.1

#     nbRe = 20
#     nbIm = 20

#     separation = 0.01
#     omega_dominant = find_dominant_modes_stellar(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
#                                    FHT_even, tabaHcoef_even, tabωminωmax_even, params_even, separation)


#     println("--------------------------------")
#     println("Saving data ...")
#     println("--------------------------------")

#     println("Dominant mode : $(omega_dominant)")

#     save_dominant_mode_stellar!(omega_dominant, separation)

#     return nothing 

# end