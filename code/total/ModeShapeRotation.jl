########################################################################################################################
# Compute the shape of the modes
########################################################################################################################

function find_eigenmode_rotation(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                        matrix_arrays::MatrixArrays,
                        FHT_even::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef_even::Array{Float64,4},
                        tabωminωmax_even::Matrix{Float64},
                        params_even::LinearResponse.LinearParameters,
                        FHT_odd::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef_odd::Array{Float64,4},
                        tabωminωmax_odd::Matrix{Float64},
                        params_odd::LinearResponse.LinearParameters)

    # M[omega] a = a

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)
    
    matrixH_even = zeros(ComplexF64, nbasis, nbasis)
    matrixH_odd = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_L!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, true)
    LinearResponse.tabM!(omega,matrixH_even,tabaHcoef_even,tabωminωmax_even,FHT_even,params_even)
    LinearResponse.tabM!(omega,matrixH_odd,tabaHcoef_odd,tabωminωmax_odd,FHT_odd,params_odd)

    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    matrix_M = [ (matrixP + matrixL)                                 matrixL ; 
                 f_disk*f_star*(matrixH_even + alphaM*matrixH_odd)   f_disk*f_star*(matrixH_even + alphaM*matrixH_odd) ]

    eigenvalues = eigvals(matrix_M)
    eigenvectors = eigvecs(matrix_M)

    # Find which one is the eigenvalue 1 (in practise, take the closest)
    dist2_min = Inf 
    index = 1
    for k=1:2*nbasis # CAUTION ! MATRIX HAS SIZE (2nbasis, 2nbasis) !!!
        dist2 = abs2(eigenvalues[k] - 1.0)
        if (dist2 < dist2_min)
            index = k
            dist2_min = dist2
        end
    end

    println("Selected eigenvalue : $(eigenvalues[index])")

    return eigenvectors[:, index]

end


########################################################################################################################
# Plot the shape of the modes
########################################################################################################################

function plot_shape_modes_total_rotation!(Lmax::Float64, nbx::Int64, nby::Int64, 
                            omega::ComplexF64, model::ModelGas,
                            tables_basis::TableBasis, matrix_arrays::MatrixArrays,
                            FHT_even::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_even::Array{Float64,4},
                            tabωminωmax_even::Matrix{Float64},
                            params_even::LinearResponse.LinearParameters,
                            FHT_odd::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_odd::Array{Float64,4},
                            tabωminωmax_odd::Matrix{Float64},
                            params_odd::LinearResponse.LinearParameters)

    params_basis = tables_basis.params

    xmin = -Lmax 
    xmax = Lmax 
    ymin = -Lmax 
    ymax = Lmax

    nbxy = nbx * nby

    tabx = range(xmin, xmax, length=nbx)
    taby = range(ymin, ymax, length=nby)

    tabxy = zeros(Float64, 2, nbxy)
    tabSigma_gas = zeros(Float64, nbxy)
    tabSigma_stellar = zeros(Float64, nbxy)
    tabSigma_stellar_shifted_p = zeros(Float64, nbxy)
    tabSigma_stellar_shifted_m = zeros(Float64, nbxy)

    tab_R_plot = zeros(Float64, nbxy)
    index = 1
    for iy=1:nby 
        y = taby[iy]
        for ix=1:nbx 
            x = tabx[ix]
            R = sqrt(x^2 + y^2)
            tab_R_plot[index] = R
            index += 1
        end
    end


    tables_basis_plot = TableBasis(params_basis, m, nmax, nbxy,
                                zeros(Float64, nbxy),
                                zeros(Float64, nbxy),
                                zeros(Float64, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy))

    @time fill_tables!(tables_basis_plot, tab_R_plot)
    

    tab_Dnm_plot = tables_basis_plot.tab_Dnm
   

    println("--------------------------------")
    tabanbn = find_eigenmode_rotation(omega, nbasis, model, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
    
    println("Eigenvector for the gas mode:")
    display(taban)
    println("Eigenvector for the stellar mode:")
    display(tabbn)

    println("--------------------------------")

    # <rho_star, rho_gas> = sum_n b_n a_n^{*}
    if (m != 0)

        PS_stellar_gas = real(sum(tabbn .* conj.(taban)))
        norm_gas = sqrt(sum(abs2.(taban)))
        norm_stellar = sqrt(sum(abs2.(tabbn)))

        overlap = PS_stellar_gas/(norm_gas * norm_stellar)
        angle_shift = acos(overlap)/m
        println("Overlap value : $(overlap)")
        println("Overlap angle : $(angle_shift*180/pi) °")

        # Radial overlap
        num_rad = sum(abs.(taban) .* abs.(tabbn))
        overlap_rad = num_rad / (norm_gas * norm_stellar)
        println("Radial overlap value  : $(overlap_rad)")

        # Angular overlap
        num_ang = sum(abs.(taban) .* abs.(tabbn) .* cos.(angle.(taban .* conj.(tabbn))))
        overlap_ang = num_ang / num_rad
        angle_shift = acos(overlap_ang)/m
        println("Angular overlap value : $(overlap_ang)")
        println("Angular overlap angle : $(angle_shift*180/pi) °")

    else # m = 0

        PS_stellar_gas = sum(real.(tabbn) .* real.(taban))
        norm_gas = sqrt(sum(abs2.(real.(taban))))
        norm_stellar = sqrt(sum(abs2.(real.(tabbn))))

        overlap = PS_stellar_gas/(norm_gas * norm_stellar)
        angle_shift = 0.0 #acos(overlap)/m
        println("Overlap value : $(overlap)")
        println("Overlap angle : $(angle_shift*180/pi) °")

        # Radial overlap
        num_rad = sum(abs.(real.(taban)) .* abs.(real.(tabbn)))
        overlap_rad = num_rad / (norm_gas * norm_stellar)
        println("Radial overlap value  : $(overlap_rad)")

        # Angular overlap
        # num_ang = sum(abs.(real.(taban)) .* abs.(real.(tabbn)) .* cos.(angle.(real.(taban) .* conj.(real.(tabbn)))))
        num_ang = sum(real.(taban) .* real.(tabbn))
        overlap_ang = num_ang / num_rad
        angle_shift = 0.0 #acos(overlap_ang)/m
        println("Angular overlap value : $(overlap_ang)")
        println("Angular overlap angle : $(angle_shift*180/pi) °")

    end

    println("--------------------------------")
    

    index = 1
    for iy=1:nby 
        y = taby[iy]
        for ix=1:nbx 
            x = tabx[ix]
            tabxy[1, index] = x
            tabxy[2, index] = y
            theta = atan(y, x)
            Sigma_gas = 0.0
            Sigma_stellar = 0.0
            Sigma_stellar_shifted_p = 0.0
            Sigma_stellar_shifted_m = 0.0
            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                Sigma_gas += taban[n+1] * Dnl * exp(1im * m * theta)
                Sigma_stellar += tabbn[n+1] * Dnl * exp(1im * m * theta)
                Sigma_stellar_shifted_p += tabbn[n+1] * Dnl * exp(1im * m * (theta - angle_shift))
                Sigma_stellar_shifted_m += tabbn[n+1] * Dnl * exp(1im * m * (theta + angle_shift))

            end
            tabSigma_gas[index] = real(Sigma_gas)
            tabSigma_stellar[index] = real(Sigma_stellar)
            tabSigma_stellar_shifted_p[index] = real(Sigma_stellar_shifted_p)
            tabSigma_stellar_shifted_m[index] = real(Sigma_stellar_shifted_m)

            index += 1
        end
    end

    plt = contourf(tabx, taby, tabSigma_gas, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\delta \Sigma_{m=2}^{\mathrm{gas}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    # Find maximum 
    index0 = argmax(tabSigma_gas)
    x0 = tabxy[1, index0] 
    y0 = tabxy[2, index0]              
    dist_0 = sqrt(x0^2+y0^2)

    # Find FWHM (full-width half maximum)
    nbR_sampling = 500
    nb_try = 100

    width_min = Inf
    edges_x = zeros(Float64, 2)
    edges_y = zeros(Float64, 2)

    for i=1:nb_try
        varphi = pi/nb_try * (i-1)
        vec_dir_x = x0 * cos(varphi) - y0 * sin(varphi)
        vec_dir_y = x0 * sin(varphi) + y0 * cos(varphi)

        tab_x_plot = [x0 + vec_dir_x * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_y_plot = [y0 + vec_dir_y * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_R_plot = sqrt.(tab_x_plot.^2 + tab_y_plot.^2)

        tables_basis_plot = TableBasis(params_basis, m, nmax, nbR_sampling,
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling))

        fill_tables!(tables_basis_plot, tab_R_plot)
        tab_Dnm_plot = tables_basis_plot.tab_Dnm

        tab_Sigma_xy = zeros(Float64, nbR_sampling)

        for index=1:nbR_sampling
            x = tab_x_plot[index]
            y = tab_y_plot[index]
            theta = atan(y, x)
            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                tab_Sigma_xy[index] += real(taban[n+1] * Dnl * exp(1im * m * theta))
            end
        end

        index_max = argmax(tab_Sigma_xy)
        Sigma_max = tab_Sigma_xy[index_max]
        frac = 0.5

        # Find left bound
        iL = index_max
        while (true)
            Sigma = tab_Sigma_xy[iL]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iL == 1)
                break 
            end
            iL -= 1
        end

        # Find right bound
        iR = index_max
        while (true)
            Sigma = tab_Sigma_xy[iR]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iR == nbR_sampling)
                break 
            end
            iR += 1
        end
        dx = tab_x_plot[iR] - tab_x_plot[iL]
        dy = tab_y_plot[iR] - tab_y_plot[iL]
        width = sqrt(dx^2 + dy^2)

        if (width < width_min)
            width_min = width
            edges_x[1] = tab_x_plot[iL]
            edges_x[2] = tab_x_plot[iR]
            edges_y[1] = tab_y_plot[iL]
            edges_y[2] = tab_y_plot[iR]
        end

    end

    println("Width of gas-mode arms at half-maximum     : $(width_min)")

    plot!(plt, edges_x, edges_y,
            arrow=arrow(:closed, :head, 1.0, 1.0),
            color=:red, linewidth=2, label="")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_total_gas_re_$(alphaM).pdf")

    display(plt)
    readline()

    plt = contourf(tabx, taby, tabSigma_stellar, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\delta \Sigma_{m=2}^{\mathrm{stellar}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    # Find maximum 
    index0 = argmax(tabSigma_stellar)
    x0 = tabxy[1, index0] 
    y0 = tabxy[2, index0]              
    dist_0 = sqrt(x0^2+y0^2)

    # Find FWHM (full-width half maximum)
    nbR_sampling = 500
    nb_try = 100

    width_min = Inf
    edges_x = zeros(Float64, 2)
    edges_y = zeros(Float64, 2)

    for i=1:nb_try
        varphi = pi/nb_try * (i-1)
        vec_dir_x = x0 * cos(varphi) - y0 * sin(varphi)
        vec_dir_y = x0 * sin(varphi) + y0 * cos(varphi)

        tab_x_plot = [x0 + vec_dir_x * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_y_plot = [y0 + vec_dir_y * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_R_plot = sqrt.(tab_x_plot.^2 + tab_y_plot.^2)

        tables_basis_plot = TableBasis(params_basis, m, nmax, nbR_sampling,
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling))

        fill_tables!(tables_basis_plot, tab_R_plot)
        tab_Dnm_plot = tables_basis_plot.tab_Dnm

        tab_Sigma_xy = zeros(Float64, nbR_sampling)

        for index=1:nbR_sampling
            x = tab_x_plot[index]
            y = tab_y_plot[index]
            theta = atan(y, x)
            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                tab_Sigma_xy[index] += real(tabbn[n+1] * Dnl * exp(1im * m * theta))
            end
        end

        index_max = argmax(tab_Sigma_xy)
        Sigma_max = tab_Sigma_xy[index_max]
        frac = 0.5

        # Find left bound
        iL = index_max
        while (true)
            Sigma = tab_Sigma_xy[iL]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iL == 1)
                break 
            end
            iL -= 1
        end

        # Find right bound
        iR = index_max
        while (true)
            Sigma = tab_Sigma_xy[iR]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iR == nbR_sampling)
                break 
            end
            iR += 1
        end
        dx = tab_x_plot[iR] - tab_x_plot[iL]
        dy = tab_y_plot[iR] - tab_y_plot[iL]
        width = sqrt(dx^2 + dy^2)

        if (width < width_min)
            width_min = width
            edges_x[1] = tab_x_plot[iL]
            edges_x[2] = tab_x_plot[iR]
            edges_y[1] = tab_y_plot[iL]
            edges_y[2] = tab_y_plot[iR]
        end

    end

    println("Width of stellar-mode arms at half-maximum : $(width_min)")

    plot!(plt, edges_x, edges_y,
            arrow=arrow(:closed, :head, 1.0, 1.0),
            color=:red, linewidth=2, label="")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_total_stars_re_$(alphaM).pdf")

    display(plt)
    readline()

    plt = contourf(tabx, taby, tabSigma_stellar_shifted_p, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\mathrm{Shifted} \ \delta \Sigma_{m=2}^{\mathrm{stellar}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_total_stars_shifted_p_re_$(alphaM).pdf")

    display(plt)
    readline()

    plt = contourf(tabx, taby, tabSigma_stellar_shifted_m, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\mathrm{Antishifted} \ \delta \Sigma_{m=2}^{\mathrm{stellar}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_total_stars_shifted_m_re_$(alphaM).pdf")

    display(plt)
    readline()

    # Save mode shape
    save_mode_shape_total!(collect(tabx), collect(taby), tabxy, tabSigma_gas, tabSigma_stellar)

    return nothing

end


########################################################################################################################
# Compute the overlap
########################################################################################################################

function compute_overlap_rotation(omega::ComplexF64, model::ModelGas,
                        tables_basis::TableBasis, matrix_arrays::MatrixArrays,
                        FHT_even::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef_even::Array{Float64,4},
                        tabωminωmax_even::Matrix{Float64},
                        params_even::LinearResponse.LinearParameters,
                        FHT_odd::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef_odd::Array{Float64,4},
                        tabωminωmax_odd::Matrix{Float64},
                        params_odd::LinearResponse.LinearParameters)

    tabanbn = find_eigenmode_rotation(omega, nbasis, model, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)  

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]

    if (m != 0)

        norm_gas = sqrt(sum(abs2.(taban)))
        norm_stellar = sqrt(sum(abs2.(tabbn)))

        # Radial overlap
        num_rad = sum(abs.(taban) .* abs.(tabbn))
        overlap_rad = num_rad / (norm_gas * norm_stellar)

        # Angular overlap
        num_ang = sum(abs.(taban) .* abs.(tabbn) .* cos.(angle.(taban .* conj.(tabbn))))
        overlap_ang = num_ang / num_rad

        return overlap_rad, overlap_ang

    else # m = 0

        norm_gas = sqrt(sum(abs2.(real.(taban))))
        norm_stellar = sqrt(sum(abs2.(real.(tabbn))))

        # Radial overlap
        num_rad = sum(abs.(real.(taban)) .* abs.(real.(tabbn)))
        overlap_rad = num_rad / (norm_gas * norm_stellar)

        # Angular overlap
        num_ang = sum(real.(taban) .* real.(tabbn))
        overlap_ang = num_ang / num_rad

        return overlap_rad, overlap_ang

    end

end

function compute_arm_width_modes_total_rotation!(Lmax::Float64, nbx::Int64, nby::Int64, 
                            omega::ComplexF64, model::ModelGas,
                            tables_basis::TableBasis, matrix_arrays::MatrixArrays,
                            FHT_even::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_even::Array{Float64,4},
                            tabωminωmax_even::Matrix{Float64},
                            params_even::LinearResponse.LinearParameters,
                            FHT_odd::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_odd::Array{Float64,4},
                            tabωminωmax_odd::Matrix{Float64},
                            params_odd::LinearResponse.LinearParameters)

    params_basis = tables_basis.params

    xmin = -Lmax 
    xmax = Lmax 
    ymin = -Lmax 
    ymax = Lmax

    nbxy = nbx * nby

    tabx = range(xmin, xmax, length=nbx)
    taby = range(ymin, ymax, length=nby)

    tabxy = zeros(Float64, 2, nbxy)
    tabSigma_gas = zeros(Float64, nbxy)
    tabSigma_stellar = zeros(Float64, nbxy)

    tab_R_plot = zeros(Float64, nbxy)
    index = 1
    for iy=1:nby 
        y = taby[iy]
        for ix=1:nbx 
            x = tabx[ix]
            R = sqrt(x^2 + y^2)
            tab_R_plot[index] = R
            index += 1
        end
    end


    tables_basis_plot = TableBasis(params_basis, m, nmax, nbxy,
                                zeros(Float64, nbxy),
                                zeros(Float64, nbxy),
                                zeros(Float64, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy),
                                zeros(Float64, nmax+1, nbxy))

    fill_tables!(tables_basis_plot, tab_R_plot)
    

    tab_Dnm_plot = tables_basis_plot.tab_Dnm
   

    println("--------------------------------")
    tabanbn = find_eigenmode_rotation(omega, nbasis, model, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd)

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
 

    index = 1
    for iy=1:nby 
        y = taby[iy]
        for ix=1:nbx 
            x = tabx[ix]
            tabxy[1, index] = x
            tabxy[2, index] = y
            theta = atan(y, x)
            Sigma_gas = 0.0
            Sigma_stellar = 0.0

            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                Sigma_gas += taban[n+1] * Dnl * exp(1im * m * theta)
                Sigma_stellar += tabbn[n+1] * Dnl * exp(1im * m * theta)

            end
            tabSigma_gas[index] = real(Sigma_gas)
            tabSigma_stellar[index] = real(Sigma_stellar)

            index += 1
        end
    end

    # Find maximum 
    index0 = argmax(tabSigma_gas)
    x0 = tabxy[1, index0] 
    y0 = tabxy[2, index0]              
    dist_0 = sqrt(x0^2+y0^2)

    # Find FWHM (full-width half maximum)
    nbR_sampling = 500
    nb_try = 100

    width_min = Inf
    edges_x = zeros(Float64, 2)
    edges_y = zeros(Float64, 2)

    for i=1:nb_try
        varphi = pi/nb_try * (i-1)
        vec_dir_x = x0 * cos(varphi) - y0 * sin(varphi)
        vec_dir_y = x0 * sin(varphi) + y0 * cos(varphi)

        tab_x_plot = [x0 + vec_dir_x * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_y_plot = [y0 + vec_dir_y * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_R_plot = sqrt.(tab_x_plot.^2 + tab_y_plot.^2)

        tables_basis_plot = TableBasis(params_basis, m, nmax, nbR_sampling,
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling))

        fill_tables!(tables_basis_plot, tab_R_plot)
        tab_Dnm_plot = tables_basis_plot.tab_Dnm

        tab_Sigma_xy = zeros(Float64, nbR_sampling)

        for index=1:nbR_sampling
            x = tab_x_plot[index]
            y = tab_y_plot[index]
            theta = atan(y, x)
            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                tab_Sigma_xy[index] += real(taban[n+1] * Dnl * exp(1im * m * theta))
            end
        end

        index_max = argmax(tab_Sigma_xy)
        Sigma_max = tab_Sigma_xy[index_max]
        frac = 0.5

        # Find left bound
        iL = index_max
        while (true)
            Sigma = tab_Sigma_xy[iL]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iL == 1)
                break 
            end
            iL -= 1
        end

        # Find right bound
        iR = index_max
        while (true)
            Sigma = tab_Sigma_xy[iR]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iR == nbR_sampling)
                break 
            end
            iR += 1
        end
        dx = tab_x_plot[iR] - tab_x_plot[iL]
        dy = tab_y_plot[iR] - tab_y_plot[iL]
        width = sqrt(dx^2 + dy^2)

        if (width < width_min)
            width_min = width
            edges_x[1] = tab_x_plot[iL]
            edges_x[2] = tab_x_plot[iR]
            edges_y[1] = tab_y_plot[iL]
            edges_y[2] = tab_y_plot[iR]
        end

    end

    gas_arm_width = width_min


    # Find maximum 
    index0 = argmax(tabSigma_stellar)
    x0 = tabxy[1, index0] 
    y0 = tabxy[2, index0]              
    dist_0 = sqrt(x0^2+y0^2)

    # Find FWHM (full-width half maximum)
    nbR_sampling = 500
    nb_try = 100

    width_min = Inf
    edges_x = zeros(Float64, 2)
    edges_y = zeros(Float64, 2)

    for i=1:nb_try
        varphi = pi/nb_try * (i-1)
        vec_dir_x = x0 * cos(varphi) - y0 * sin(varphi)
        vec_dir_y = x0 * sin(varphi) + y0 * cos(varphi)

        tab_x_plot = [x0 + vec_dir_x * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_y_plot = [y0 + vec_dir_y * (-1.0 + 2.0/nbR_sampling * i) for i=1:nbR_sampling]
        tab_R_plot = sqrt.(tab_x_plot.^2 + tab_y_plot.^2)

        tables_basis_plot = TableBasis(params_basis, m, nmax, nbR_sampling,
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling),
                                zeros(Float64, nmax+1, nbR_sampling))

        fill_tables!(tables_basis_plot, tab_R_plot)
        tab_Dnm_plot = tables_basis_plot.tab_Dnm

        tab_Sigma_xy = zeros(Float64, nbR_sampling)

        for index=1:nbR_sampling
            x = tab_x_plot[index]
            y = tab_y_plot[index]
            theta = atan(y, x)
            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                tab_Sigma_xy[index] += real(tabbn[n+1] * Dnl * exp(1im * m * theta))
            end
        end

        index_max = argmax(tab_Sigma_xy)
        Sigma_max = tab_Sigma_xy[index_max]
        frac = 0.5

        # Find left bound
        iL = index_max
        while (true)
            Sigma = tab_Sigma_xy[iL]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iL == 1)
                break 
            end
            iL -= 1
        end

        # Find right bound
        iR = index_max
        while (true)
            Sigma = tab_Sigma_xy[iR]
            if (Sigma <= frac * Sigma_max)
                break
            end
            if (iR == nbR_sampling)
                break 
            end
            iR += 1
        end
        dx = tab_x_plot[iR] - tab_x_plot[iL]
        dy = tab_y_plot[iR] - tab_y_plot[iL]
        width = sqrt(dx^2 + dy^2)

        if (width < width_min)
            width_min = width
            edges_x[1] = tab_x_plot[iL]
            edges_x[2] = tab_x_plot[iR]
            edges_y[1] = tab_y_plot[iL]
            edges_y[2] = tab_y_plot[iR]
        end

    end

    stellar_arm_width = width_min

    println("Width of gas-mode arms at maximum     : $(gas_arm_width)")
    println("Width of stellar-mode arms at maximum : $(stellar_arm_width)")

    return gas_arm_width, stellar_arm_width

end