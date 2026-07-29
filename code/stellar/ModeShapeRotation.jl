########################################################################################################################
# Plot the shape of the modes
########################################################################################################################

function plot_shape_modes_stellar_rotation!(Lmax::Float64, nbx::Int64, nby::Int64, 
                                   omega::ComplexF64,
                                   FHT_even::FiniteHilbertTransform.AbstractFHT,
                                   tabaHcoef_even::Array{Float64,4},
                                   tabωminωmax_even::Matrix{Float64},
                                   params_even::LinearResponse.LinearParameters,
                                   FHT_odd::FiniteHilbertTransform.AbstractFHT,
                                   tabaHcoef_odd::Array{Float64,4},
                                   tabωminωmax_odd::Matrix{Float64},
                                   params_odd::LinearResponse.LinearParameters)

    xmin = -Lmax 
    xmax = Lmax 
    ymin = -Lmax 
    ymax = Lmax

    nbxy = nbx * nby

    tabx = range(xmin, xmax, length=nbx)
    taby = range(ymin, ymax, length=nby)

    tabxy = zeros(Float64, 2, nbxy)
    tabSigma = zeros(Float64, nbx*nby)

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

    params_basis = ParametersBasis(G, ac)
    tables_basis_plot = TableBasis(params_basis, m, nmax, nbxy,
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

    matrixH_even = zeros(ComplexF64, nbasis, nbasis)
    matrixH_odd = zeros(ComplexF64, nbasis, nbasis)


    println("--------------------------------")

    fill!(matrixH_even,0.0 + 0.0*im)
    LinearResponse.tabM!(omega,matrixH_even,tabaHcoef_even,tabωminωmax_even,FHT_even,params_even)

    fill!(matrixH_odd,0.0 + 0.0*im)
    LinearResponse.tabM!(omega,matrixH_odd,tabaHcoef_odd,tabωminωmax_odd,FHT_odd,params_odd)

    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    eigenvalues = eigvals(f_disk * f_star * (matrixH_even + alphaM*matrixH_odd))
    eigenvectors = eigvecs(f_disk * f_star * (matrixH_even + alphaM*matrixH_odd))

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
    taban = eigenvectors[:, index]
    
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
    # ILR : m*Omega(R) - kappa = m*Re(omega_mode)
    # OLR : m*Omega(R) + kappa = m*Re(omega_mode)

    plt = contourf(tabx, taby, tabSigma, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    title=L"\delta \Sigma_{m=2}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_mode_stars_alphaM_$(alphaM).pdf")

    display(plt)
    readline()

    # Save mode shape
    save_mode_shape_stellar!(collect(tabx), collect(taby), tabxy, tabSigma)

    return nothing

end