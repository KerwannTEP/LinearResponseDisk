########################################################################################################################
# Find location of the modes
# Use argument principle
########################################################################################################################

function _angdetE_opti_rotation(omega::ComplexF64, nbasis::Int64, 
                       FHT_even::FiniteHilbertTransform.AbstractFHT,
                       tabaHcoef_even::Array{Float64,4},
                       tabωminωmax_even::Matrix{Float64},
                       params_even::LinearResponse.LinearParameters,
                       FHT_odd::FiniteHilbertTransform.AbstractFHT,
                       tabaHcoef_odd::Array{Float64,4},
                       tabωminωmax_odd::Matrix{Float64},
                       params_odd::LinearResponse.LinearParameters)

    matrixH_even = zeros(ComplexF64, nbasis, nbasis)
    LinearResponse.tabM!(omega,matrixH_even,tabaHcoef_even,tabωminωmax_even,FHT_even,params_even)

    matrixH_odd = zeros(ComplexF64, nbasis, nbasis)
    LinearResponse.tabM!(omega,matrixH_odd,tabaHcoef_odd,tabωminωmax_odd,FHT_odd,params_odd)

    logabsdetE, angle_detE = logabsdet(I - f_star*f_disk*(matrixH_even + alphaM*matrixH_odd))

    return angle(angle_detE)

end


function find_fastest_mode_rotation(omegaReMin::Float64, omegaReMax::Float64,
                    omegaImMin::Float64, omegaImMax::Float64,
                    FHT_even::FiniteHilbertTransform.AbstractFHT,
                    tabaHcoef_even::Array{Float64,4},
                    tabωminωmax_even::Matrix{Float64},
                    params_even::LinearResponse.LinearParameters,
                    FHT_odd::FiniteHilbertTransform.AbstractFHT,
                    tabaHcoef_odd::Array{Float64,4},
                    tabωminωmax_odd::Matrix{Float64},
                    params_odd::LinearResponse.LinearParameters,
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


    FHT_list_even = [deepcopy(FHT_even) for k=1:Threads.nthreads()]
    FHT_list_odd = [deepcopy(FHT_odd) for k=1:Threads.nthreads()]


    while (y_high - y_low) > tol
        y_mid = (y_low + y_high)/2

        # Compute winding om upper region
        contour1 = [omegaReMin + (omegaReMax-omegaReMin)/(nbRe-1) * (i-1) + y_mid * 1im for i=1:nbRe]
        contour2 = [omegaReMax + (y_mid + (y_high-y_mid)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]
        contour3 = [omegaReMax + (omegaReMin-omegaReMax)/(nbRe-1) * (i-1) + y_high * 1im for i=1:nbRe]
        contour4 = [omegaReMin + (y_high + (y_mid-y_high)/(nbIm-1) * (i-1) ) * 1im for i=1:nbIm]

        contour = vcat(contour1, contour2, contour3, contour4)
        Threads.@threads :static for i=1:ncontour

            # k = 1
            tid = Threads.threadid()
            k = pos_threadid[tid]
            omega = contour[i]
        
            arg_det = _angdetE_opti_rotation(omega, nbasis, FHT_list_even[k], tabaHcoef_even, tabωminωmax_even, params_even,
                                                            FHT_list_odd[k], tabaHcoef_odd, tabωminωmax_odd, params_odd)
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
        
            arg_det = _angdetE_opti_rotation(omega, nbasis, FHT_list_even[k], tabaHcoef_even, tabωminωmax_even, params_even,
                                                            FHT_list_odd[k], tabaHcoef_odd, tabωminωmax_odd, params_odd)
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
        
            arg_det = _angdetE_opti_rotation(omega, nbasis, FHT_list_even[k], tabaHcoef_even, tabωminωmax_even, params_even,
                                                            FHT_list_odd[k], tabaHcoef_odd, tabωminωmax_odd, params_odd)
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
    
        arg_det = _angdetE_opti_rotation(z, nbasis, FHT_list_even[k], tabaHcoef_even, tabωminωmax_even, params_even,
                                                            FHT_list_odd[k], tabaHcoef_odd, tabωminωmax_odd, params_odd)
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

function plot_frequency_space_stellar_rotation(omegaReMin::Float64, omegaReMax::Float64, nbRe::Int64,
                                       omegaImMin::Float64, omegaImMax::Float64, nbIm::Int64,
                                       FHT_even::FiniteHilbertTransform.AbstractFHT,
                                       tabaHcoef_even::Array{Float64,4},
                                       tabωminωmax_even::Matrix{Float64},
                                       params_even::LinearResponse.LinearParameters,
                                       FHT_odd::FiniteHilbertTransform.AbstractFHT,
                                       tabaHcoef_odd::Array{Float64,4},
                                       tabωminωmax_odd::Matrix{Float64},
                                       params_odd::LinearResponse.LinearParameters)

    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)


    matrixH_list_even = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list_even = [deepcopy(FHT_even) for k=1:Threads.nthreads()]
    matrixH_list_odd = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list_odd = [deepcopy(FHT_odd) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads :static for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        tid = Threads.threadid()
        k = pos_threadid[tid]

        omega = tabReOmega[iRe] + 1im * tabImOmega[iIm]

        # Fill matrix H
        fill!(matrixH_list_even[k],0.0 + 0.0*im)
        LinearResponse.tabM!(omega,matrixH_list_even[k],tabaHcoef_even,tabωminωmax_even,FHT_list_even[k],params_even)

        fill!(matrixH_list_odd[k],0.0 + 0.0*im)
        LinearResponse.tabM!(omega,matrixH_list_odd[k],tabaHcoef_odd,tabωminωmax_odd,FHT_list_odd[k],params_odd)

        # The matrix H is the stellar matrix for a self-consistent system of mass M 
        # Hence the prefactor f_star * f_disk in front 
        # See paper (to do)
        logabsdetE, exp_ang = logabsdet(I - f_star * f_disk * (matrixH_list_even[k] + alphaM * matrixH_list_odd[k]))
        tabLog10AbsDet[index] = logabsdetE / log(10.0)
        tabAngDet[index] = angle(exp_ang)

        next!(p)

    end


    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{H}_{\alpha})|",
                legend=true)

    mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/logabs_detE_stars_fstar_$(f_star)_fdisk_$(f_disk)_alphaM_$(alphaM).pdf")

    display(plt)
    readline()

   
    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg}\, \det(\mathbf{I} - \mathbf{H}_{\alpha})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                legend=false)
            
    mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/angle_detE_stars_fstar_$(f_star)_fdisk_$(f_disk)_alphaM_$(alphaM).pdf")

    display(plt)
    readline()

    return plt

end