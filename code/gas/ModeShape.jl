########################################################################################################################
# Compute the shape of the modes
########################################################################################################################

function find_eigenmode(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    # M[omega] a = a

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_L!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, true)

    matrix_M = matrixP + matrixL

    eigenvalues = eigvals(matrix_M)
    eigenvectors = eigvecs(matrix_M)

    # Find which one is the eigenvalue 1 (in practise, take the closest)
    dist2_min = Inf 
    index = 1
    for k=1:nbasis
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

function plot_shape_modes_gas!(Lmax::Float64, nbx::Int64, nby::Int64, 
                            omega::ComplexF64, model::ModelGas,
                            tables_basis::TableBasis, matrix_arrays::MatrixArrays)


    params_basis = tables_basis.params

    xmin = -Lmax 
    xmax = Lmax 
    ymin = -Lmax 
    ymax = Lmax

    nbxy = nbx * nby

    tabx = range(xmin, xmax, length=nbx)
    taby = range(ymin, ymax, length=nby)

    tabxy = zeros(Float64, 2, nbxy)
    tabSigma = zeros(Float64, nbxy)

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
    taban = find_eigenmode(omega, nbasis, model, tables_basis, matrix_arrays) 
    
    println("Eigenvector for the mode:")
    display(taban)
    

    index = 1
    for iy=1:nby 
        y = taby[iy]
        for ix=1:nbx 
            x = tabx[ix]
            tabxy[1, index] = x
            tabxy[2, index] = y
            theta = atan(y, x)
            Sigma = 0.0
            for n=0:nmax
                Dnl = tab_Dnm_plot[n+1, index]
                Sigma += taban[n+1] * Dnl * exp(1im * m * theta)
            end
            tabSigma[index] = real(Sigma)
            index += 1
        end
    end

    # TODO 
    # ILR : m*Omega(R) - kappa = m*Re(omega)
    # OLR : m*Omega(R) + kappa = m*Re(omega)

    plt = contourf(tabx, taby, tabSigma, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    title=L"\delta \Sigma_{m=2}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    mkpath("data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_gas.pdf")

    display(plt)
    readline()

    # Save mode shape
    save_mode_shape_gas!(collect(tabx), collect(taby), tabxy, tabSigma)


    # Find maximum 
    index0 = argmax(tabSigma)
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

    println("Width of stellar-mode arms at half-maximum : $(width_min)")

    plot!(plt, edges_x, edges_y,
            arrow=arrow(:closed, :head, 1.0, 1.0),
            color=:red, linewidth=2, label="")

    mkpath("data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_gas.pdf")

    display(plt)
    readline()

    return nothing

end