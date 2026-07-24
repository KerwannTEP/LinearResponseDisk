########################################################################################################################
# Compute the shape of the modes
########################################################################################################################

function find_eigenmode(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, 
                        matrix_arrays::MatrixArrays,
                        FHT::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef::Array{Float64,4},
                        tabωminωmax::Matrix{Float64},
                        params::LinearResponse.LinearParameters)

    # M[omega] a = a

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)
    matrixH = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_L!(matrixP, matrixL, omega, model, tables_basis, matrix_arrays, true)
    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    matrix_M = [ (matrixP + matrixL)     matrixL ; 
                 f_disk*f_star*matrixH   f_disk*f_star*matrixH ]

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

function plot_shape_modes_total!(Lmax::Float64, nbx::Int64, nby::Int64, 
                            omega::ComplexF64, model::ModelGas,
                            tables_basis::TableBasis, matrix_arrays::MatrixArrays,
                            FHT::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef::Array{Float64,4},
                            tabωminωmax::Matrix{Float64},
                            params::LinearResponse.LinearParameters)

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

    @time fill_tables!(tables_basis_plot, tab_R_plot)
    

    tab_Dnm_plot = tables_basis_plot.tab_Dnm
   

    println("--------------------------------")
    tabanbn = find_eigenmode(omega, nbasis, model, tables_basis, matrix_arrays, FHT,
                            tabaHcoef, tabωminωmax, params) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
    
    println("Eigenvector for the gas mode:")
    display(taban)
    println("Eigenvector for the stellar mode:")
    display(tabbn)
    

    index = 1
    for iy=1:nby 
        y = taby[iy]
        for ix=1:nbx 
            x = tabx[ix]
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

    # <rho_star, rho_gas> = sum_n b_n a_n^{*}
    PS_stellar_gas = sum(tabbn .* conj.(taban))
    norm_gas = sqrt(sum(abs2.(taban)))
    norm_stellar = sqrt(sum(abs2.(tabbn)))

    ratio = PS_stellar_gas/(norm_gas * norm_stellar)
    println("<rho_star, rho_gas> [normalized] = $(ratio)")

    # Ratio =  <rho_star, rho_gas>/(|rho_star| |rho_gas|) 
    # Ratio_R = <Re[rho_star], Re[rho_gas]>/(|Re[rho_star]| |Re[rho_gas]|)

    # Ratio_R = Re[Ratio]
    println("Angle stellar/gas = $(acos(real(ratio))*180/pi) °")

    # println("Gas/Stars of mode : ", sqrt(sumaSq/sumbSq))

    # TODO 
    # ILR : m*Omega(R) - kappa = m*Re(omega)
    # OLR : m*Omega(R) + kappa = m*Re(omega)

    θ = range(0, 2π, length=300)

    plt = contourf(tabx, taby, tabSigma_gas, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\mathrm{Re} \ \delta \Sigma_{m=2}^{\mathrm{gas}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    # plot!(plt,
    #         R_C .* cos.(θ),
    #         R_C .* sin.(θ);
    #         color = :red,
    #         lw = 1,
    #         style=:dash,
    #         label = "Corotation")

    mkpath("data/figures/")
    savefig(plt, "data/figures/shape_mode_total_gas_re.pdf")

    display(plt)
    readline()

    plt = contourf(tabx, taby, tabSigma_stellar, 
                    xlims=(xmin, xmax),
                    ylims=(ymin, ymax),
                    xlabel=L"x", ylabel=L"y", 
                    aspect_ratio=1,
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\mathrm{Re} \ \delta \Sigma_{m=2}^{\mathrm{stellar}}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    # plot!(plt,
    #         R_C .* cos.(θ),
    #         R_C .* sin.(θ);
    #         color = :red,
    #         lw = 1,
    #         style=:dash,
    #         label = "Corotation")

    mkpath("data/figures/")
    savefig(plt, "data/figures/shape_mode_total_stars_re.pdf")

    display(plt)
    readline()


    # # Both on the same figure

    # plt = contour(tabx, taby, tabSigma_gas[:, 1], 
    #                 xlims=(xmin, xmax),
    #                 ylims=(ymin, ymax),
    #                 xlabel=L"x", ylabel=L"y", 
    #                 aspect_ratio=1,
    #                 margin=0Plots.mm,
    #                 levels=5,
    #                 color=:red,
    #                 label="Gas",
    #                 title=L"\mathrm{Re} \ \delta \Sigma_{m=2}" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i")

    # contour!(plt, tabx, taby, tabSigma_stellar[:, 1], 
    #                 xlims=(xmin, xmax),
    #                 ylims=(ymin, ymax),
    #                 xlabel=L"x", ylabel=L"y", 
    #                 aspect_ratio=1,
    #                 margin=0Plots.mm,
    #                 levels=5,
    #                 color=:blue,
    #                 label="Stellar")

    # mkpath("data/figures/")
    # savefig(plt, "data/figures/shape_mode_total_gas_stars_re_superimposed.pdf")

    # display(plt)
    # readline()

    return nothing

end


########################################################################################################################
# Compute the overlap
########################################################################################################################

function compute_overlap(omega::ComplexF64, model::ModelGas,
                        tables_basis::TableBasis, matrix_arrays::MatrixArrays,
                        FHT::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef::Array{Float64,4},
                        tabωminωmax::Matrix{Float64},
                        params::LinearResponse.LinearParameters)

    tabanbn = find_eigenmode(omega, nbasis, model, tables_basis, matrix_arrays, FHT,
                            tabaHcoef, tabωminωmax, params) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]

    # <rho_star, rho_gas> = sum_n b_n a_n^{*}
    PS_stellar_gas = real(sum(taban .* conj.(tabbn)))
    norm_gas = sqrt(sum(abs2.(taban)))
    norm_stellar = sqrt(sum(abs2.(tabbn)))

    overlap = PS_stellar_gas/(norm_gas * norm_stellar)

    return overlap

end