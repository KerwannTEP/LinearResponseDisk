########################################################################################################################
# Find location of the modes
# Use argument principle
########################################################################################################################

function _angdetE_opti(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                       matrix_arrays::MatrixArrays, pre::PLPrecomp, work::PLWorkspace)

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_L_opti_2!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, pre, work)

    logabsdetE, angle_detE = logabsdet(I - (matrixP+matrixL))

    return angle(angle_detE)

end


function find_fastest_mode(omegaReMin::Float64, omegaReMax::Float64, 
                    omegaImMin::Float64, omegaImMax::Float64, 
                    model::ModelGas, tables_basis::TableBasis, 
                    matrix_arrays::MatrixArrays, 
                    dRe::Float64=0.01, dIm::Float64=0.01, 
                    tol::Float64=1e-4)
    
    # Find the growth rate

    nbRe = floor(Int64, (omegaReMax-omegaReMin)/dRe)
    nbIm = floor(Int64, (omegaImMax-omegaImMin)/dIm)
    
    y_low = omegaImMin
    y_high = omegaImMax
    ncontour = 2*nbRe + 2*nbIm
    tab_ang = zeros(Float64, ncontour)

    winding_number = 0.0

    pre  = PLPrecomp(tables_basis, matrix_arrays)

    works = [PLWorkspace(nbasis,nbxi) for _ in 1:Threads.nthreads()]


    while (y_high - y_low) > tol
        y_mid = (y_low + y_high)/2

        # Compute winding om upper region
        contour1 = [omegaReMin + (omegaReMax-omegaReMin)/(nbRe-1) * (i-1) + y_mid * 1im for i=1:nbRe]
        contour2 = [omegaReMax + (y_mid + (y_high-y_mid)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]
        contour3 = [omegaReMax + (omegaReMin-omegaReMax)/(nbRe-1) * (i-1) + y_high * 1im for i=1:nbRe]
        contour4 = [omegaReMin + (y_high + (y_mid-y_high)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]

        contour = vcat(contour1, contour2, contour3, contour4)
        Threads.@threads :static for i=1:ncontour

            tid = Threads.threadid()
            k = pos_threadid[tid]
            omega = contour[i]
        
            arg_det = _angdetE_opti(omega, nbasis, model, tables_basis, matrix_arrays, pre, works[k])
            tab_ang[i] = arg_det
        end

        tab_ang = unwrap(tab_ang)
        winding_number = (tab_ang[end]-tab_ang[1])/(2*pi)

        if abs(winding_number) > 0
            y_low = y_mid
        else
            y_high = y_mid
        end
    end

    # Find the pattern speed
    # Cut in three to avoid going to Re = 0

    x_low = omegaReMin
    x_high = omegaReMax

    y_mid = 0.5 * (y_low + y_high)
    y_high = y_mid + 0.01
    y_low = y_mid - 0.01

    while (x_high - x_low) > tol
        x_cut = x_low + (x_high - x_low) * 2/3

        # Compute winding on right 1/3 region
        contour1 = [x_cut + (x_high-x_cut)/(nbRe-1) * (i-1) + y_low * 1im for i=1:nbRe]
        contour2 = [x_high + (y_low + (y_high-y_low)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]
        contour3 = [x_high + (x_cut-x_high)/(nbRe-1) * (i-1) + y_high * 1im for i=1:nbRe]
        contour4 = [x_cut + (y_high + (y_low-y_high)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]

        contour = vcat(contour1, contour2, contour3, contour4)
        Threads.@threads :static for i=1:ncontour

            tid = Threads.threadid()
            k = pos_threadid[tid]
            omega = contour[i]
        
            arg_det = _angdetE_opti(omega, nbasis, model, tables_basis, matrix_arrays, pre, works[k])
            tab_ang[i] = arg_det
        end

        tab_ang = unwrap(tab_ang)
        winding_number = (tab_ang[end]-tab_ang[1])/(2*pi)

        if abs(winding_number) > 0
            x_low = x_cut
            continue 
        end

        x_high = x_cut
        x_cut = x_low + (x_high - x_low) * 1/3

        # Compute winding on central 1/3 region
        contour1 = [x_cut + (x_high-x_cut)/(nbRe-1) * (i-1) + y_low * 1im for i=1:nbRe]
        contour2 = [x_high + (y_low + (y_high-y_low)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]
        contour3 = [x_high + (x_cut-x_high)/(nbRe-1) * (i-1) + y_high * 1im for i=1:nbRe]
        contour4 = [x_cut + (y_high + (y_low-y_high)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]

        contour = vcat(contour1, contour2, contour3, contour4)
        Threads.@threads :static for i=1:ncontour

            tid = Threads.threadid()
            k = pos_threadid[tid]
            omega = contour[i]
        
            arg_det = _angdetE_opti(omega, nbasis, model, tables_basis, matrix_arrays, pre, works[k])
            tab_ang[i] = arg_det
        end

        tab_ang = unwrap(tab_ang)
        winding_number = (tab_ang[end]-tab_ang[1])/(2*pi)

        if abs(winding_number) > 0
            x_low = x_cut
        else 
            x_high = x_cut
        end

    end

    x_mid = 0.5 * (x_low + x_high)
    omega_mode = x_mid + y_mid * 1im


    # Check winding number
    epsy = min((y_mid - omegaImMin)/2, 0.01)

    Threads.@threads :static for i=1:ncontour
        phi = 2*pi/ncontour * (i-0.5)

        tid = Threads.threadid()
        k = pos_threadid[tid]
        z = omega_mode + epsy*exp(1im * phi)
    
        arg_det = _angdetE_opti(z, nbasis, model, tables_basis, matrix_arrays, pre, works[k])
        tab_ang[i] = arg_det
    end

    tab_ang = unwrap(tab_ang)
    winding_number = (tab_ang[end]-tab_ang[1])/(2*pi)
    # println("Final winding_number = ", winding_number)

    if (abs(winding_number) > 0.5)
        return omega_mode
    else
        return nothing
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

    mkpath("data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/logabs_detE_eps_gas.pdf")

    display(plt)
    readline()

    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg}\, \det(\mathbf{I} - \mathbf{M})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                legend=false)
            
    mkpath("data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/angle_detE_eps_gas.pdf")

    display(plt)
    readline()


    # Save as hf5 file
    mkpath("data/data_freq_map/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/data_freq_map/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/data_freq_map_fstar_$(f_star)_fdisk_$(f_disk).hf5"
    file = h5open(namefile, "w")
    tabOmega = zeros(Float64, nbomega, 2)
    for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        tabOmega[index, 1] = tabReOmega[iRe]
        tabOmega[index, 2] = tabImOmega[iIm]

    end
    # Modes
    write(file, "tabReOmega", collect(tabReOmega))
    write(file, "tabImOmega", collect(tabImOmega))
    write(file, "tabOmega", tabOmega)
    write(file, "tabAngDet", tabAngDet)
    close(file)

    return plt

end