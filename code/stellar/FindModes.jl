########################################################################################################################
# Find location of the modes
########################################################################################################################

function find_modes_stellar(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                             omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                            FHT::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef::Array{Float64,4},
                            tabωminωmax::Matrix{Float64},
                            params::LinearResponse.LinearParameters,
                            separation::Float64=0.01)

    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tab_omega0 = [tabReOmega[i] + 1im * tabImOmega[j] for i=1:nbRe,j=1:nbIm]
    tab_omega = zeros(ComplexF64, nbomega)
    tab_log10absdetE = zeros(ComplexF64, nbomega)


    matrixH_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        startingomg = tab_omega0[index]

        tid = Threads.threadid()
        k = pos_threadid[tid]

        identity_matrix = LinearResponse.make_identity_matrix(nbasis)

        fill!(matrixH_list[k],0.0 + 0.0*im)
        bestomg,detval = LinearResponse.FindDeterminantZero(startingomg,identity_matrix,matrixH_list[k],FHT_list[k],tabaHcoef,tabωminωmax,params)

        if !isnan(bestomg)
            tab_omega[index] = bestomg 
            tab_log10absdetE[index] = detval
        else
            tab_omega[index] = -Inf
            tab_log10absdetE[index] = Inf
        end

                
        next!(p)

    end

    tab_modes = filter_modes(tab_omega, separation)

    return tab_modes

end



########################################################################################################################
# Plot the location of the modes
########################################################################################################################


function plot_frequency_space_stellar!(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                                       omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                                       FHT::FiniteHilbertTransform.AbstractFHT,
                                       tabaHcoef::Array{Float64,4},
                                       tabωminωmax::Matrix{Float64},
                                       params::LinearResponse.LinearParameters)

    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)


    matrixH_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads :static for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        tid = Threads.threadid()
        k = pos_threadid[tid]

        omega = tabReOmega[iRe] + 1im * tabImOmega[iIm]

        # Fill matrix H
        fill!(matrixH_list[k],0.0 + 0.0*im)
        LinearResponse.tabM!(omega,matrixH_list[k],tabaHcoef,tabωminωmax,FHT_list[k],params)

        logabsdetE, exp_ang = logabsdet(I - matrixH_list[k])
        tabLog10AbsDet[index] = logabsdetE / log(10.0)
        tabAngDet[index] = angle(exp_ang)

        next!(p)

    end


    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{H})|",
                legend=true)

    mkpath("data/figures/")
    savefig(plt, "data/figures/logabs_detE_toomre.pdf")

    display(plt)
    readline()

   
    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg}\, \det(\mathbf{I} - \mathbf{H})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                legend=false)
            
    mkpath("data/figures/")
    savefig(plt, "data/figures/angle_detE_toomre.pdf")

    display(plt)
    readline()

    return nothing

end