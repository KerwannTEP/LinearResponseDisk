########################################################################################################################
# Find location of the modes
########################################################################################################################

function _log10detabsE(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                       matrix_arrays::MatrixArrays,
                       FHT::FiniteHilbertTransform.AbstractFHT,
                       tabaHcoef::Array{Float64,4},
                       tabωminωmax::Matrix{Float64},
                       params::LinearResponse.LinearParameters)

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)
    matrixH = zeros(ComplexF64, nbasis, nbasis)

    # fill_matrix_P_L!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, false)
    fill_matrix_P_L_opti!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays)

    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    # Construct the full matrix M
    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    matrixM = [ (matrixP + matrixL)     matrixL ; 
                f_star*f_disk*matrixH   f_star*f_disk*matrixH ]

    log10absdetE = logabsdet(I - matrixM)[1] / log(10.0)

    return log10absdetE

end


function local_minimize_log10absdetE(omega0::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                                    matrix_arrays::MatrixArrays,
                                    FHT::FiniteHilbertTransform.AbstractFHT,
                                    tabaHcoef::Array{Float64,4},
                                    tabωminωmax::Matrix{Float64},
                                    params::LinearResponse.LinearParameters;
                                    step=0.01, error_z::Float64=1e-5, logabsdet_cutoff::Float64=log(1e-15),
                                    maxiter=200)

    omega = omega0
    best = _log10detabsE(omega, nbasis, model, tables_basis, matrix_arrays, 
                         FHT, tabaHcoef, tabωminωmax, params)

    for k in 1:maxiter
        improved = false

        for domega in ( step, -step, step*im, -step*im,
                    step*(1+im), step*(1-im),
                   -step*(1+im), -step*(1-im) )

            omega_test = omega + domega
            val = _log10detabsE(omega_test, nbasis, model, tables_basis, matrix_arrays, 
                                FHT, tabaHcoef, tabωminωmax, params)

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


function find_modes_total(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, 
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
        
        omega, log10absdetE = local_minimize_log10absdetE(omega0, nbasis, model, tables_basis, 
                                                        matrix_arrays, FHT_list[k], tabaHcoef, tabωminωmax,
                                                        params)
        tab_omega[index] = omega 
        tab_log10absdetE[index] = log10absdetE

        next!(p)

    end

    # tab_modes = filter_modes(tab_omega, separation)
    tab_modes = filter_modes2(tab_omega, tab_log10absdetE, separation)

    return tab_modes

end


function find_dominant_modes_total(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, 
                    FHT::FiniteHilbertTransform.AbstractFHT,
                    tabaHcoef::Array{Float64,4},
                    tabωminωmax::Matrix{Float64},
                    params::LinearResponse.LinearParameters,
                    separation::Float64=0.01)

    tab_modes = find_modes_total(omegaReMin, omegaReMax, nbRe,
                                omegaImMin, omegaImMax, nbIm,
                                model, tables_basis, matrix_arrays, 
                                FHT, tabaHcoef, tabωminωmax, params,
                                separation)

    sort!(tab_modes, by = x->abs(imag(x)))

    if (length(tab_modes) > 0)
        return tab_modes[end]
    else
        return 0.0 + 0.0im 
    end

end



########################################################################################################################
# Find location of the modes
# Optimized
########################################################################################################################

function _log10detabsE_opti(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                       matrix_arrays::MatrixArrays, pre::PLPrecomp, work::PLWorkspace, 
                       FHT::FiniteHilbertTransform.AbstractFHT,
                       tabaHcoef::Array{Float64,4},
                       tabωminωmax::Matrix{Float64},
                       params::LinearResponse.LinearParameters)

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)
    matrixH = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_L_opti_2!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, pre, work)

    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    # Construct the full matrix M
    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    matrixM = [ (matrixP + matrixL)     matrixL ; 
                f_star*f_disk*matrixH   f_star*f_disk*matrixH ]

    log10absdetE = logabsdet(I - matrixM)[1] / log(10.0)

    return log10absdetE

end


function local_minimize_log10absdetE_opti(omega0::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                                    matrix_arrays::MatrixArrays, pre::PLPrecomp, work::PLWorkspace,
                                    FHT::FiniteHilbertTransform.AbstractFHT,
                                    tabaHcoef::Array{Float64,4},
                                    tabωminωmax::Matrix{Float64},
                                    params::LinearResponse.LinearParameters;
                                    step=0.01, error_z::Float64=1e-5, logabsdet_cutoff::Float64=log(1e-15),
                                    maxiter=200)

    omega = omega0
    best = _log10detabsE_opti(omega, nbasis, model, tables_basis, matrix_arrays, pre, work, 
                         FHT, tabaHcoef, tabωminωmax, params)

    for k in 1:maxiter
        improved = false

        for domega in ( step, -step, step*im, -step*im,
                    step*(1+im), step*(1-im),
                   -step*(1+im), -step*(1-im) )

            omega_test = omega + domega
            val = _log10detabsE_opti(omega_test, nbasis, model, tables_basis, matrix_arrays, pre, work, 
                                FHT, tabaHcoef, tabωminωmax, params)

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


function find_modes_total_opti(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, 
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

    pre  = PLPrecomp(tables_basis, matrix_arrays)

    nbs = nbxi

    works = [PLWorkspace(nbasis,nbs) for _ in 1:Threads.nthreads()]

    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        omega0 = tab_omega0[index]

        tid = Threads.threadid()
        k = pos_threadid[tid]
        
        omega, log10absdetE = local_minimize_log10absdetE_opti(omega0, nbasis, model, tables_basis, 
                                                        matrix_arrays, pre, works[k], FHT_list[k], tabaHcoef, tabωminωmax,
                                                        params)
        tab_omega[index] = omega 
        tab_log10absdetE[index] = log10absdetE

        next!(p)

    end

    # tab_modes = filter_modes(tab_omega, separation)
    tab_modes = filter_modes2(tab_omega, tab_log10absdetE, separation)

    return tab_modes

end


function find_dominant_modes_total_opti(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, 
                    FHT::FiniteHilbertTransform.AbstractFHT,
                    tabaHcoef::Array{Float64,4},
                    tabωminωmax::Matrix{Float64},
                    params::LinearResponse.LinearParameters,
                    separation::Float64=0.01)

    tab_modes = find_modes_total_opti(omegaReMin, omegaReMax, nbRe,
                                omegaImMin, omegaImMax, nbIm,
                                model, tables_basis, matrix_arrays, 
                                FHT, tabaHcoef, tabωminωmax, params,
                                separation)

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

function plot_frequency_space_total!(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                                omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                                model_gas::ModelGas, tables_basis::TableBasis, 
                                matrix_arrays::MatrixArrays,
                                FHT::FiniteHilbertTransform.AbstractFHT,
                                tabaHcoef::Array{Float64,4},
                                tabωminωmax::Matrix{Float64},
                                params::LinearResponse.LinearParameters)

    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)

    tabOmega = zeros(ComplexF64, nbomega)
    for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe
        tabOmega[index] = tabReOmega[iRe] + 1.0im * tabImOmega[iIm]

    end 

    matrixP = zeros(ComplexF64, nbomega, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbomega, nbasis, nbasis)

    @time fill_matrix_P_L!(matrixP, matrixL, tabOmega, model_gas, tables_basis, matrix_arrays)


    # Set up the H matrix
    matrixH_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads :static for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        tid = Threads.threadid()
        k = pos_threadid[tid]
        omega0 = tabReOmega[iRe] + 1im * tabImOmega[iIm]

        # Fill matrix H
        fill!(matrixH_list[k],0.0 + 0.0*im)
        LinearResponse.tabM!(omega0,matrixH_list[k],tabaHcoef,tabωminωmax,FHT_list[k],params)

        # Construct the full matrix M
        # The matrix H is the stellar matrix for a self-consistent system of mass M 
        # Hence the prefactor f_star * f_disk in front 
        # See paper (to do)
        matrixM = [ (matrixP[index, :, :] + matrixL[index, :, :])    matrixL[index, :, :] ; 
                     f_star*f_disk*matrixH_list[k]                   f_star*f_disk*matrixH_list[k] ]

        # Compute the dispersion relation det(I-M)
        logabsdetE, exp_ang = logabsdet(I - matrixM)
        tabLog10AbsDet[index] = logabsdetE / log(10.0)
        tabAngDet[index] = angle(exp_ang)

        next!(p)

    end

    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{M})|",
                legend=true)

    mkpath("data/figures/")
    savefig(plt, "data/figures/logabs_detE_eps_total.pdf")

    display(plt)
    readline()


    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg}\, \det (\mathbf{I} - \mathbf{M})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                legend=false)
            
    mkpath("data/figures/")
    savefig(plt, "data/figures/angle_detE_eps_total.pdf")

    display(plt)
    readline()

    return nothing 

end