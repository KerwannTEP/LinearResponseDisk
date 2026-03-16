########################################################################################################################
# Find location of the modes
########################################################################################################################

function _log10detabsE(omega::ComplexF64, nbasis::Int64,
                       FHT::FiniteHilbertTransform.AbstractFHT,
                       tabaHcoef::Array{Float64,4},
                       tabωminωmax::Matrix{Float64},
                       params::LinearResponse.LinearParameters)

    matrixH = zeros(ComplexF64, nbasis, nbasis)
    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    log10absdetE = logabsdet(I - f_star * f_disk * matrixH)[1] / log(10.0)

    return log10absdetE

end


function local_minimize_log10absdetE(omega0::ComplexF64, nbasis::Int64,
                                    FHT::FiniteHilbertTransform.AbstractFHT,
                                    tabaHcoef::Array{Float64,4},
                                    tabωminωmax::Matrix{Float64},
                                    params::LinearResponse.LinearParameters;
                                    step=0.01, error_z::Float64=1e-5, logabsdet_cutoff::Float64=log(1e-15),
                                    maxiter=200)

    omega = omega0
    best = _log10detabsE(omega, nbasis, FHT, tabaHcoef, tabωminωmax, params)

    for k in 1:maxiter
        improved = false

        for domega in ( step, -step, step*im, -step*im,
                    step*(1+im), step*(1-im),
                   -step*(1+im), -step*(1-im) )

            omega_test = omega + domega
            val = _log10detabsE(omega_test, nbasis, FHT, tabaHcoef, tabωminωmax, params)

            if val < best
                omega = omega_test
                best = val
                improved = true
            end
        end

        if !improved
            step *= 0.5
        end

        if ((step < error_z) || (best < logabsdet_cutoff))
            return omega, best
        end
    end

    # No minimum found
    return -Inf, Inf
end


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
    tab_log10absdetE = zeros(Float64, nbomega)

    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        omega0 = tab_omega0[index]

        tid = Threads.threadid()
        k = pos_threadid[tid]
        
        omega, log10absdetE = local_minimize_log10absdetE(omega0, nbasis, FHT_list[k], tabaHcoef, tabωminωmax,
                                                          params)
        tab_omega[index] = omega 
        tab_log10absdetE[index] = log10absdetE

        next!(p)

    end

    # tab_modes = filter_modes(tab_omega, separation)
    tab_modes = filter_modes2(tab_omega, tab_log10absdetE, separation)

    return tab_modes

end


function find_dominant_modes_stellar(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64, 
                    FHT::FiniteHilbertTransform.AbstractFHT,
                    tabaHcoef::Array{Float64,4},
                    tabωminωmax::Matrix{Float64},
                    params::LinearResponse.LinearParameters,
                    separation::Float64=0.01)

    tab_modes = find_modes_stellar(omegaReMin, omegaReMax, nbRe, omegaImMin, omegaImMax, nbIm,
                                   FHT, tabaHcoef, tabωminωmax, params, separation)

    sort!(tab_modes, by = x->abs(imag(x)))

    if (length(tab_modes) > 0)
        return tab_modes[end]
    else
        return 0.0 + 0.0im 
    end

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

        # The matrix H is the stellar matrix for a self-consistent system of mass M 
        # Hence the prefactor f_star * f_disk in front 
        # See paper (to do)
        logabsdetE, exp_ang = logabsdet(I - f_star * f_disk * matrixH_list[k])
        tabLog10AbsDet[index] = logabsdetE / log(10.0)
        tabAngDet[index] = angle(exp_ang)

        next!(p)

    end


    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{H})|",
                legend=true)

    mkpath("data/figures/")
    savefig(plt, "data/figures/logabs_detE_stars.pdf")

    display(plt)
    readline()

   
    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg}\, \det(\mathbf{I} - \mathbf{H})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                legend=false)
            
    mkpath("data/figures/")
    savefig(plt, "data/figures/angle_detE_stars.pdf")

    display(plt)
    readline()

    return nothing

end