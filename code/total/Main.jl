using OrbitalElements
using AstroBasis
using DistributionFunctions
using FiniteHilbertTransform
using LinearResponse

using ArgParse
using Plots
using Plots.Measures
using LinearAlgebra
using LaTeXStrings
using ProgressMeter
using HDF5


include("Args.jl")
include("Multithreading.jl")
include("Tools.jl")

include("../gas/Main.jl")
include("../stellar/Main.jl")
# include("Matrix.jl")

const pos_threadid = get_pos_threadid()

function main()

    if (HAS_GAS && !HAS_STARS) # Gas and no stars
        main_gas()

    elseif (HAS_STARS && !HAS_GAS) # Stars and no gas
        main_stellar()

    else # Stars and gas

        ##############################
        # Gas component
        ##############################

        println("--------------------------------")
        println("Creating the gas model ...")
        println("gamma = ", pref_polytrope)

        params_model = ParametersGas(G, pref_polytrope, exp_polytrope,
                                    ad, ab, ah, Md, Mb, Mh)
        model = ModelGas(_Sigma0_KP, _psi0_KP, 
                        _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                        _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                        _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                        params_model)


        # Use Clutton-Brock+72
        # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

        println("--------------------------------")
        println("Constructing the basis ...")

        params_basis = ParametersBasis(G, ad)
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

        ##############################
        # Stellar component
        ##############################

        println("--------------------------------")
        println("Creating the stellar model ...")

        model, FHT, basis, params, distributionfunction = stellar_model_setup()

        println("--------------------------------")
        println("Constructing W matrices ...")
        # call the function to construct W matrices
        LinearResponse.RunWmat(model,FHT,basis,params)

        println("--------------------------------")
        println("Computing the G functions ...")
        # call the function to compute G(u) functions
        LinearResponse.RunGfunc(distributionfunction,FHT,params)

        println("--------------------------------")
        println("Computing the Xi decomposition coefficients ...")
        # call the function to compute Xi decomposition coefficients
        LinearResponse.compute_response_coefficients(FHT,params)

        println("--------------------------------")
        println("Preparing the stellar matrix H ...")
        matrixH, tabaHcoef, tabωminωmax = LinearResponse.PrepareM(params)


        ##############################
        # Total component component
        ##############################

        println("--------------------------------")
        println("Sampling the frequency space ...")
        println("--------------------------------")

        nbRe = 50
        nbIm = 50
        nbomega = nbRe * nbIm

        omegaReMin = 0.0
        omegaReMax = 1.0
        omegaImMin = 0.0001
        omegaImMax = 0.5

        tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
        tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

        tabLog10AbsDet = zeros(Float64, nbomega)
        tabAngDet = zeros(Float64, nbomega)

        # Set up the P and L matrices
        matrixP_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
        matrixL_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]

        # Set up the H matrix
        matrixH_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
        FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

        # Set up the full M matrix
        matrixM_list = [zeros(ComplexF64, 2*nbasis, 2*nbasis) for i=1:Threads.nthreads()]

        pos_threadid = get_pos_threadid()

        p = Progress(nbomega)

        Threads.@threads :static for index=1:nbomega
            # index = iRe + (iIm-1)*nbRe
            iIm = div(index-1, nbRe) + 1
            iRe = index - (iIm-1)*nbRe

            tid = Threads.threadid()
            k = pos_threadid[tid]

            omega = tabReOmega[iRe] + 1im * tabImOmega[iIm]

            # Fill matrices P and L
            fill_matrix_P_L!(matrixP_list[k], matrixL_list[k], omega, model, tables_basis, matrix_arrays)

            # Fill matrix H
            fill!(matrixH_list[k],0.0 + 0.0*im)
            LinearResponse.tabM!(omega,matrixH_list[k],tabaHcoef,tabωminωmax,FHT_list[k],params)

            # Construct the full matrix M
            matrixM_list[k] = [ (matrixP_list[k] + matrixL_list[k])    matrixL_list[k] ; 
                                 matrixH_list[k]                       matrixH_list[k] ]

            # Compute the dispersion relation det(I-M)
            logabsdetE, exp_ang = logabsdet(I - matrixM_list[k])
            tabLog10AbsDet[index] = logabsdetE / log(10.0)
            tabAngDet[index] = angle(exp_ang)

            next!(p)

        end

        println("--------------------------------")
        println("Plotting frequency space ...")
        println("--------------------------------")

        plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                    xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                    title=L"\log |\det (\mathbf{I} - \mathbf{H})|",
                    # size=(500,600), 
                    legend=true)

        mkpath("data/figures/")
        savefig(plt, "data/figures/logabs_detE_eps_kuzmin_eps_$(eps).pdf")

        display(plt)
        readline()

    
        plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                    xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                    title=L"\mathrm{arg} (\mathbf{I} - \mathbf{H})",
                    c=:hsv, linewidth=0, linecolor=:transparent,
                    # size=(500,600), 
                    legend=false)
                
        mkpath("data/figures/")
        savefig(plt, "data/figures/angle_detE_eps_kuzmin_eps_$(eps).pdf")

        display(plt)
        readline()

        # TODO : mode shape
        # TODO : save data

        return nothing

    end

end


main()