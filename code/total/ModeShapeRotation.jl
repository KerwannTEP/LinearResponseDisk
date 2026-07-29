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

    # R_C = compute_corotation_radius(real(omega), model)
    # xmin = -ceil(R_C)
    # xmax = ceil(R_C)
    # ymin = -ceil(R_C)
    # ymax = ceil(R_C)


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

    # Angle between the location of the maxima of the modes 
    index_gas = argmax(tabSigma_gas)
    x_gas = tabxy[1, index_gas] 
    y_gas = tabxy[2, index_gas] 
    ang_gas_max = atan(y_gas, x_gas)

    index_stellar = argmax(tabSigma_stellar)
    x_stellar = tabxy[1, index_stellar] 
    y_stellar = tabxy[2, index_stellar] 
    ang_stellar_max = atan(y_stellar, x_stellar)

    # TODO 
    # ILR : m*Omega(R) - kappa = m*omega_p
    # OLR : m*Omega(R) + kappa = m*omega_p 
    # Where Re(omega) = m*omega_p

    # θ = range(0, 2π, length=300)

    plt = contourf(tabx, taby, tabSigma_gas, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\delta \Sigma_{m=2}^{\mathrm{gas}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    scatter!(plt, [x_gas], [y_gas], 
                    markercolor = :white,          # fill color
                    markerstrokecolor = :black,    # border color
                    markersize = 3,
                    markerstrokewidth = 2,
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    frame=:box,
                    label="Extremum",
                    legend=true)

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

    scatter!(plt, [x_stellar], [y_stellar], 
                    markercolor = :white,          # fill color
                    markerstrokecolor = :black,    # border color
                    markersize = 3,
                    markerstrokewidth = 2,
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    frame=:box,
                    label="Extremum",
                    legend=true)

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

    return ang_gas_max, ang_stellar_max

end


function plot_shape_radial_modes_total_rotation!(Rmin::Float64, Rmax::Float64, nbR::Int64, 
                            ang_gas_max::Float64, ang_stellar_max::Float64,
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


    tab_R_plot = collect(range(Rmin, Rmax, length=nbR))

    tabSigma_gas = zeros(Float64, nbR)
    tabSigma_stellar = zeros(Float64, nbR)

    tables_basis_plot = TableBasis(params_basis, m, nmax, nbR,
                                zeros(Float64, nbR),
                                zeros(Float64, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR))

    @time fill_tables!(tables_basis_plot, tab_R_plot)
    

    tab_Dnm_plot = tables_basis_plot.tab_Dnm
   

    println("--------------------------------")
    tabanbn = find_eigenmode_rotation(omega, nbasis, model, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
    

    for iR=1:nbR 

        Sigma_gas = 0.0
        Sigma_stellar = 0.0

        for n=0:nmax
            Dnl = tab_Dnm_plot[n+1, iR]
            Sigma_gas += taban[n+1] * Dnl * exp(1im * m * ang_gas_max)
            Sigma_stellar += tabbn[n+1] * Dnl * exp(1im * m * ang_stellar_max)

        end
        tabSigma_gas[iR] = real(Sigma_gas)
        tabSigma_stellar[iR] = real(Sigma_stellar)

    end



    index_gas_max = argmax(tabSigma_gas)
    Sigma_gas_max = tabSigma_gas[index_gas_max]
    frac = 0.0

    # Find left bound for gas disk
    iR = index_gas_max
    while (true)
        Sigma_gas = tabSigma_gas[iR]
        if (Sigma_gas <= frac * Sigma_gas_max)
            break
        end
        iR -= 1
    end
    R_gas_left = tab_R_plot[iR]

    # Find right bound for gas disk
    iR = index_gas_max
    while (true)
        Sigma_gas = tabSigma_gas[iR]
        if (Sigma_gas <= frac * Sigma_gas_max)
            break
        end
        iR += 1
    end
    R_gas_right = tab_R_plot[iR]
    gas_arm_width = R_gas_right - R_gas_left



    index_stellar_max = argmax(tabSigma_stellar)
    Sigma_stellar_max = tabSigma_stellar[index_stellar_max]

    # Find left bound for stellar disk
    iR = index_stellar_max
    while (true)
        Sigma_stellar = tabSigma_stellar[iR]
        if (Sigma_stellar <= frac * Sigma_stellar_max)
            break
        end
        iR -= 1
    end
    R_stellar_left = tab_R_plot[iR]

    # Find right bound for stellar disk
    iR = index_stellar_max
    while (true)
        Sigma_stellar = tabSigma_stellar[iR]
        if (Sigma_stellar <= frac * Sigma_stellar_max)
            break
        end
        iR += 1
    end
    R_stellar_right = tab_R_plot[iR]
    stellar_arm_width = R_stellar_right - R_stellar_left

    
    println("Width of gas-mode arms at maximum     : $(gas_arm_width)")
    println("Width of stellar-mode arms at maximum : $(stellar_arm_width)")



    plt = plot(tab_R_plot, tabSigma_gas,
                xlims=(Rmin, Rmax),
                label=false,
                xlabel=L"R", ylabel=L"\delta \Sigma_{\max}", 
                frame=:box,
                # margin=0Plots.mm,
                color=:viridis,
                title="Radial profile for the gas disk")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_radial_mode_total_gas_$(alphaM).pdf")

    display(plt)
    readline()

    plt = plot(tab_R_plot, tabSigma_stellar,
                xlims=(Rmin, Rmax),
                label=false,
                xlabel=L"R", ylabel=L"\delta \Sigma_{\max}", 
                frame=:box,
                # margin=0Plots.mm,
                color=:viridis,
                title="Radial profile for the stellar disk")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/shape_radial_mode_total_stellar_$(alphaM).pdf")

    display(plt)
    readline()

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
                            Rmin::Float64, Rmax::Float64, nbR::Int64, 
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

    # Angle between the location of the maxima of the modes 
    index_gas = argmax(tabSigma_gas)
    x_gas = tabxy[1, index_gas] 
    y_gas = tabxy[2, index_gas] 
    ang_gas_max = atan(y_gas, x_gas)

    index_stellar = argmax(tabSigma_stellar)
    x_stellar = tabxy[1, index_stellar] 
    y_stellar = tabxy[2, index_stellar] 
    ang_stellar_max = atan(y_stellar, x_stellar)


    # # Save mode shape
    # save_mode_shape_total!(collect(tabx), collect(taby), tabxy, tabSigma_gas, tabSigma_stellar)


    tab_R_plot = collect(range(Rmin, Rmax, length=nbR))

    tabSigma_gas = zeros(Float64, nbR)
    tabSigma_stellar = zeros(Float64, nbR)

    tables_basis_plot = TableBasis(params_basis, m, nmax, nbR,
                                zeros(Float64, nbR),
                                zeros(Float64, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR))

    fill_tables!(tables_basis_plot, tab_R_plot)
    

    tab_Dnm_plot = tables_basis_plot.tab_Dnm
   

    for iR=1:nbR 

        Sigma_gas = 0.0
        Sigma_stellar = 0.0

        for n=0:nmax
            Dnl = tab_Dnm_plot[n+1, iR]
            Sigma_gas += taban[n+1] * Dnl * exp(1im * m * ang_gas_max)
            Sigma_stellar += tabbn[n+1] * Dnl * exp(1im * m * ang_stellar_max)

        end
        tabSigma_gas[iR] = real(Sigma_gas)
        tabSigma_stellar[iR] = real(Sigma_stellar)

    end



    index_gas_max = argmax(tabSigma_gas)
    Sigma_gas_max = tabSigma_gas[index_gas_max]
    frac = 0.0

    # Find left bound for gas disk
    iR = index_gas_max
    while (true)
        Sigma_gas = tabSigma_gas[iR]
        if (Sigma_gas <= frac * Sigma_gas_max)
            break
        end
        iR -= 1
    end
    R_gas_left = tab_R_plot[iR]

    # Find right bound for gas disk
    iR = index_gas_max
    while (true)
        Sigma_gas = tabSigma_gas[iR]
        if (Sigma_gas <= frac * Sigma_gas_max)
            break
        end
        iR += 1
    end
    R_gas_right = tab_R_plot[iR]
    gas_arm_width = R_gas_right - R_gas_left

    index_stellar_max = argmax(tabSigma_stellar)
    Sigma_stellar_max = tabSigma_stellar[index_stellar_max]

    # Find left bound for stellar disk
    iR = index_stellar_max
    while (true)
        Sigma_stellar = tabSigma_stellar[iR]
        if (Sigma_stellar <= frac * Sigma_stellar_max)
            break
        end
        iR -= 1
    end
    R_stellar_left = tab_R_plot[iR]

    # Find right bound for stellar disk
    iR = index_stellar_max
    while (true)
        Sigma_stellar = tabSigma_stellar[iR]
        if (Sigma_stellar <= frac * Sigma_stellar_max)
            break
        end
        iR += 1
    end
    R_stellar_right = tab_R_plot[iR]
    stellar_arm_width = R_stellar_right - R_stellar_left

    
    println("Width of gas-mode arms at maximum     : $(gas_arm_width)")
    println("Width of stellar-mode arms at maximum : $(stellar_arm_width)")

    return gas_arm_width, stellar_arm_width

end