########################################################################################################################
# Find location of the modes
########################################################################################################################

function _log10detabsE(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)

    # fill_matrix_P_L!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, false)
    fill_matrix_P_L_opti!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays)

    log10absdetE = logabsdet(I - matrixP - matrixL)[1] / log(10.0)

    return log10absdetE

end

function local_minimize_log10absdetE(omega0::T, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays;
                         step=0.01, error_z::Float64=1e-5, logabsdet_cutoff::Float64=log(1e-15),
                         maxiter=200) where T

    omega = omega0
    best = _log10detabsE(omega, nbasis, model, tables_basis, matrix_arrays)

    for k in 1:maxiter
        improved = false

        for domega in ( step, -step, step*im, -step*im,
                    step*(1+im), step*(1-im),
                   -step*(1+im), -step*(1-im) )

            omega_test = omega + domega
            val = _log10detabsE(omega_test, nbasis, model, tables_basis, matrix_arrays)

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


function find_modes_gas(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, separation::Float64=0.01)

    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tab_omega0 = [tabReOmega[i] + 1im * tabImOmega[j] for i=1:nbRe,j=1:nbIm]
    tab_omega = zeros(ComplexF64, nbomega)
    tab_log10absdetE = zeros(Float64, nbomega)

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        omega0 = tab_omega0[index]
        omega, log10absdetE = local_minimize_log10absdetE(omega0, nbasis, model, tables_basis, matrix_arrays)
        tab_omega[index] = omega 
        tab_log10absdetE[index] = log10absdetE
        
        next!(p)

    end

    # tab_modes = filter_modes(tab_omega, separation)
    tab_modes = filter_modes2(tab_omega, tab_log10absdetE, separation)

    return tab_modes

end


function find_dominant_modes_gas(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, separation::Float64=0.01)

    tab_modes = find_modes_gas(omegaReMin, omegaReMax, nbRe,
                            omegaImMin, omegaImMax, nbIm,
                            model, tables_basis, matrix_arrays, separation)

    sort!(tab_modes, by = x->abs(imag(x)))

    if (length(tab_modes) > 0)
        return tab_modes[end]
    else
        return 0.0 + 0.0im 
    end

end




########################################################################################################################
# Plot the location of the modes 
# Optimized
########################################################################################################################


function _log10detabsE_opti(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays, pre::PLPrecomp, work::PLWorkspace)# where T

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_L_opti_2!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, pre, work)

    log10absdetE = logabsdet(I - matrixP - matrixL)[1] / log(10.0)

    return log10absdetE

end

function local_minimize_log10absdetE_opti(omega0::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays,
                         pre::PLPrecomp, work::PLWorkspace;
                         step=0.01, error_z::Float64=1e-5, logabsdet_cutoff::Float64=log(1e-15),
                         maxiter=200)

    omega = omega0
    best = _log10detabsE_opti(omega, nbasis, model, tables_basis, matrix_arrays, pre, work)

    for k in 1:maxiter
        improved = false

        for domega in ( step, -step, step*im, -step*im,
                    step*(1+im), step*(1-im),
                   -step*(1+im), -step*(1-im) )

            omega_test = omega + domega
            val = _log10detabsE_opti(omega_test, nbasis, model, tables_basis, matrix_arrays, pre, work)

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


function find_modes_gas_opti(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, separation::Float64=0.01)

    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tab_omega0 = [tabReOmega[i] + 1im * tabImOmega[j] for i=1:nbRe,j=1:nbIm]
    tab_omega = zeros(ComplexF64, nbomega)
    tab_log10absdetE = zeros(Float64, nbomega)

    pre  = PLPrecomp(tables_basis, matrix_arrays)

    nbs = nbxi

    works = [PLWorkspace(nbasis,nbs) for _ in 1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        tid = Threads.threadid()
        k = pos_threadid[tid]
        omega0 = tab_omega0[index]
        omega, log10absdetE = local_minimize_log10absdetE_opti(omega0, nbasis, model, tables_basis, matrix_arrays, pre, works[k])
        tab_omega[index] = omega 
        tab_log10absdetE[index] = log10absdetE
        
        next!(p)

    end

    # tab_modes = filter_modes(tab_omega, separation)
    tab_modes = filter_modes2(tab_omega, tab_log10absdetE, separation)

    return tab_modes

end


function find_dominant_modes_gas_opti(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                    omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, separation::Float64=0.01)

    tab_modes = find_modes_gas_opti(omegaReMin, omegaReMax, nbRe,
                            omegaImMin, omegaImMax, nbIm,
                            model, tables_basis, matrix_arrays, separation)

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

function plot_frequency_space_gas!(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                                omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                                model::ModelGas, tables_basis::TableBasis, 
                                matrix_arrays::MatrixArrays)


    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tabOmega = zeros(ComplexF64, nbomega)
    for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe
        tabOmega[index] = tabReOmega[iRe] + 1.0im * tabImOmega[iIm]

    end 

    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)


    matrixP = zeros(ComplexF64, nbomega, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbomega, nbasis, nbasis)

    @time fill_matrix_P_L!(matrixP, matrixL, tabOmega, model, tables_basis, matrix_arrays)

    Threads.@threads :static for index=1:nbomega

        logabsdetE, exp_ang = logabsdet(I - matrixP[index, :, :] - matrixL[index, :, :])

        tabLog10AbsDet[index] = logabsdetE / log(10.0)
        tabAngDet[index] = angle(exp_ang)

    end

    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{M})|",
                legend=true)

    mkpath("data/figures/")
    savefig(plt, "data/figures/logabs_detE_eps_gas.pdf")

    display(plt)
    readline()

    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg}\, \det(\mathbf{I} - \mathbf{M})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                legend=false)
            
    mkpath("data/figures/")
    savefig(plt, "data/figures/angle_detE_eps_gas.pdf")

    display(plt)
    readline()

    return nothing

end