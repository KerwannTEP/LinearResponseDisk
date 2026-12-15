########################################################################################################################
# Plot the DF perturbation in (R, v_R) space
########################################################################################################################

function _delta_Fk_total_rotation(k1::Int64, k2::Int64, Omega1::Float64, Omega2::Float64, a::Float64, e::Float64, E::Float64, Lz::Float64, 
                    omega::ComplexF64, model_star::OrbitalElements.Potential,
                    basis::AstroBasis.AbstractAstroBasis, tabcn::Vector{ComplexF64},
                    distributionfunction_even::DistributionFunctions.DistributionFunction,
                    params::LinearResponse.LinearParameters,
                    distributionfunction_odd::DistributionFunctions.DistributionFunction)

    EL = (E, Lz)
    DFDEval_even, DFDLval_even = f_disk * f_star .* DistributionFunctions.gradient(EL,distributionfunction_even)
    DFDEval_odd, DFDLval_odd = f_disk * f_star .* DistributionFunctions.gradient(EL,distributionfunction_odd)

    DFDEval = DFDEval_even + alphaM * DFDEval_odd
    DFDLval = DFDLval_even + alphaM * DFDLval_odd

    if (Lz >= 0.0)
        W = LinearResponse.angle_fouriertransform(basis, a, e, k1, k2, model_star, params, L=Lz, Ω1=Omega1, Ω2=Omega2)
    else # L < 0.0 : LinearResponse only deals with L >= 0.
        W = LinearResponse.angle_fouriertransform(basis, a, e, k1, -k2, model_star, params, L=abs(Lz), Ω1=Omega1, Ω2=abs(Omega2))
    end

    kdotΩ = k1*Omega1 + k2*Omega2
    kdotF0 = DFDEval * kdotΩ + DFDLval * k2
    den = omega - kdotΩ

    dF = 0.0
    for p=0:nmax
        cp = tabcn[p+1]
        dF += -cp * kdotF0/den * W[p+1]
    end

    return dF

end


function _delta_F_m_total_rotation(theta1::Float64, theta2::Float64, Omega1::Float64, Omega2::Float64, a::Float64, e::Float64, E::Float64, Lz::Float64, 
                    omega::ComplexF64, model_star::OrbitalElements.Potential,
                    basis_even::AstroBasis.AbstractAstroBasis, tabcn::Vector{ComplexF64},
                    distributionfunction_even::DistributionFunctions.DistributionFunction,
                    params_even::LinearResponse.LinearParameters,
                    distributionfunction_odd::DistributionFunctions.DistributionFunction)

    dF = 0.0
    k2 = m

    EL = (E, Lz)

    DFDEval_even, DFDLval_even = f_disk * f_star .* DistributionFunctions.gradient(EL,distributionfunction_even)
    DFDEval_odd, DFDLval_odd = f_disk * f_star .* DistributionFunctions.gradient(EL,distributionfunction_odd)

    DFDEval = DFDEval_even + alphaM * DFDEval_odd
    DFDLval = DFDLval_even + alphaM * DFDLval_odd


    for k1=-n1max:n1max

        if (Lz >= 0.0)
            W = LinearResponse.angle_fouriertransform(basis_even, a, e, k1, k2, model_star, params_even, L=Lz, Ω1=Omega1, Ω2=Omega2)
        else # L < 0.0 : LinearResponse only deals with L >= 0.
            W = LinearResponse.angle_fouriertransform(basis_even, a, e, k1, -k2, model_star, params_even, L=abs(Lz), Ω1=Omega1, Ω2=abs(Omega2))
        end

        kdotΩ = k1*Omega1 + k2*Omega2
        kdotF0 = DFDEval * kdotΩ + DFDLval * k2
        den = omega - kdotΩ

        for p=0:nmax
            cp = tabcn[p+1]
            dF += -cp * kdotF0/den * W[p+1] * exp(1im * (k1*theta1 + k2*theta2))
        end

    end


    return dF

end


function plot_deltaFk_total_Ra_Va_rotation!(k1::Int64, Rmax::Float64, nbR::Int64, nbV::Int64,
                            omega::ComplexF64, model_gas::ModelGas, model_star::OrbitalElements.Potential,
                            tables_basis::TableBasis, basis_even::AstroBasis.AbstractAstroBasis, matrix_arrays::MatrixArrays,
                            distributionfunction_even::DistributionFunctions.DistributionFunction,
                            FHT_even::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_even::Array{Float64,4},
                            tabωminωmax_even::Matrix{Float64},
                            params_even::LinearResponse.LinearParameters,
                            distributionfunction_odd::DistributionFunctions.DistributionFunction,
                            FHT_odd::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_odd::Array{Float64,4},
                            tabωminωmax_odd::Matrix{Float64},
                            params_odd::LinearResponse.LinearParameters)

    potential = distributionfunction_even.potential
    k2 = m

    Rmin = 0.01
    Rmax = Rmax 
    Vmin = 0.0
    Vmax = 1.0

    nbRV = nbR * nbV

    tabR = range(Rmin, Rmax, length=nbR)
    tabV = range(Vmin, Vmax, length=nbV)

    # --- Evaluate on the (R_a, V_a) grid; matrices are [iV, iR] ---
    tab_dF  = fill(0.0, nbV, nbR)
    tab_dF_RvR  = fill(0.0, nbV * nbR)
    tab_Vc = fill(0.0, nbR)

    println("--------------------------------")
    tabanbn = find_eigenmode_rotation(omega, nbasis, model_gas, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
    
    println("Eigenvector for the gas mode:")
    display(taban)
    println("Eigenvector for the stellar mode:")
    display(tabbn)

    tabcn = taban + tabbn

    println("--------------------------------")

    tabRV = zeros(Float64, 2, nbRV)

    index = 1
    for iV=1:nbV 
        V = tabV[iV]
        for iR=1:nbR 
            R = tabR[iR]

            tabRV[1, index] = R
            tabRV[2, index] = V
            index += 1
        end
    end

    Orbitalparams = params_even.Orbitalparams
    tab_Vc = [sqrt(R*dψ(R, potential)) for R in tabR]
    basis_list = [deepcopy(basis_even) for _ = 1:Threads.nthreads()]

    prg = Progress(nbR * nbV)
    Threads.@threads :static for idx=1:nbRV
        iR = (idx - 1) % nbR + 1
        iV = (idx - 1) ÷ nbR + 1
        R, V, Vc = tabR[iR], tabV[iV], tab_Vc[iR]

        if (abs(V) >= Vc)
            next!(prg)
            continue
        end

        tid = Threads.threadid()
        k = pos_threadid[tid]           # same convention as in your other functions


        E = ψ(R, potential) + 0.5*V^2
        Lz = R*V

        # Compute frequencies
        Orbitalparams = params_even.Orbitalparams
        a, e = OrbitalElements.ae_from_EL(E, abs(Lz), model_star, Orbitalparams)
        Omega1, Omega2 = OrbitalElements.frequencies_from_ae(a, e, model_star, Orbitalparams)

        if (Lz < 0.0)
            Omega2 = -Omega2
        end

       
        tab_dF[iV, iR]  = abs(_delta_Fk_total_rotation(k1, k2, Omega1, Omega2, a, e, E, Lz,
                              omega, model_star, basis_list[k], tabcn,
                              distributionfunction_even, params_even, distributionfunction_odd))

        tab_dF_RvR[idx] = abs(_delta_Fk_total_rotation(k1, k2, Omega1, Omega2, a, e, E, Lz,
                              omega, model_star, basis_list[k], tabcn,
                              distributionfunction_even, params_even, distributionfunction_odd))

        next!(prg)
    end

    # tab_dF ./= maximum(filter(!isnan, tab_dF)) 
    # tab_dF_RvR ./= maximum(filter(!isnan, tab_dF_RvR)) 

    # --- Plot ---

    Vcmax = maximum(tab_Vc)

    plt = contourf(tabR, tabV, tab_dF_RvR,
            xlims=(Rmin, Rmax),
            ylims=(0.0, Vcmax),
            xlabel=L"R_{\mathrm{a}}", ylabel=L"V_{\mathrm{a}}",
            color=:viridis,
            frame=:box,
            title=L"\delta F_{k_1,k_2}" * " for " * L"\omega=" *
                    string(trunc(real(omega), digits=3)) * "+" *
                    string(trunc(imag(omega), digits=3)) * "i" *
                    " at " * L"k_1=" * string(k1))

    plot!(plt, tabR, tab_Vc, color=:red, label=false, style=:dash)

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_Fk_R_V_k1_$(k1).pdf")


    # Save as hf5 file
    mkpath("data/data_delta_F/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/data_delta_F/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_Fk_R_V_k1_$(k1).hf5"
    file = h5open(namefile, "w")

    # Modes
    write(file, "tabR", collect(tabR))
    write(file, "tabV", collect(tabV))
    write(file, "tabRV", tabRV)
    write(file, "tab_delta_F", tab_dF)
    close(file)

    display(plt)
    readline()

    display(plt)
    return nothing


end


function plot_deltaF_total_R_vR_rotation!(phi::Float64, Rmax::Float64, nbR::Int64, nbvR::Int64, nbvphi::Int64,
                            omega::ComplexF64, model_gas::ModelGas, model_star::OrbitalElements.Potential,
                            tables_basis::TableBasis, basis_even::AstroBasis.AbstractAstroBasis, matrix_arrays::MatrixArrays,
                            distributionfunction_even::DistributionFunctions.DistributionFunction,
                            FHT_even::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_even::Array{Float64,4},
                            tabωminωmax_even::Matrix{Float64},
                            params_even::LinearResponse.LinearParameters,
                            distributionfunction_odd::DistributionFunctions.DistributionFunction,
                            FHT_odd::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef_odd::Array{Float64,4},
                            tabωminωmax_odd::Matrix{Float64},
                            params_odd::LinearResponse.LinearParameters)

    potential = distributionfunction_even.potential

    Rmin = 0.01
    Rmax = Rmax 
    vRmin = -0.5 #sqrt(-2*ψ(0.0, potential))
    vRmax = 0.5 #sqrt(-2*ψ(0.0, potential))

    nbRvR = nbR * nbvR

    tabR = range(Rmin, Rmax, length=nbR)
    tabvR = range(vRmin, vRmax, length=nbvR)

    # --- Evaluate on the (R, V_R) grid; matrices are [iV, iR] ---
    tab_dF  = fill(0.0, nbvR, nbR)
    tab_dF_RvR  = fill(0.0, nbvR*nbR)
    tab_vphi_avg  = fill(0.0, nbvR, nbR)

    println("--------------------------------")
    tabanbn = find_eigenmode_rotation(omega, nbasis, model_gas, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
    
    println("Eigenvector for the gas mode:")
    display(taban)
    println("Eigenvector for the stellar mode:")
    display(tabbn)

    tabcn = taban + tabbn

    println("--------------------------------")


    # y = vR
    # x = R

    tabRvR = zeros(Float64, 2, nbRvR)

    index = 1
    for iV=1:nbvR
        vR = tabvR[iV]
        for iR=1:nbR 
            R = tabR[iR]

            tabRvR[1, index] = R
            tabRvR[2, index] = vR
            index += 1
        end
    end

    tab_vRmax = [sqrt(-2*ψ(R, potential)) for R in tabR]

    Orbitalparams = params_even.Orbitalparams
    basis_list = [deepcopy(basis_even) for _ = 1:Threads.nthreads()]

    prg = Progress(nbR * nbvR)
    Threads.@threads :static for idx=1:nbRvR
        iR = (idx - 1) % nbR + 1
        iV = (idx - 1) ÷ nbR + 1
        R, vR = tabR[iR], tabvR[iV]

        tid = Threads.threadid()
        k = pos_threadid[tid]           # same convention as in your other functions

        vRmax_R = sqrt(-2*ψ(R, potential))

        if (abs(vR) >= vRmax_R) # Not physical
            tab_dF[iV, iR] = 0.0
            tab_dF_RvR[idx] = 0.0
            tab_vphi_avg[iV, iR] = 0.0
            next!(prg)
            continue
        end
        


        vphimax = sqrt(-2*ψ(R, potential) - vR^2)
        sum = 0.0

        dvphi = 2*vphimax/nbvphi
        vphi_avg = 0.0
        norm_vphi = 0.0
        
        for ivphi=1:nbvphi
            vphi = -vphimax + dvphi * (ivphi-0.5)

            # Compute E, Lz 
            E = ψ(R, potential) + 0.5 * (vR^2 + vphi^2)
            Lz = R * vphi

            Lc = _compute_Lc(E)

            if ((E >= 0.0) || (abs(Lz) >= Lc))
                continue
            end

            # Compute frequencies
            Orbitalparams = params_even.Orbitalparams
            a, e = OrbitalElements.ae_from_EL(E, abs(Lz), model_star, Orbitalparams)
            Omega1, Omega2 = OrbitalElements.frequencies_from_ae(a, e, model_star, Orbitalparams)

            if (Lz < 0.0)
                Omega2 = -Omega2
            end

            # Compute theta_1, theta_2-phi
            theta1, theta2_m_phi = _theta1_theta2_m_phi_total(R, vR, a, e, Lz, Omega1, Omega2, model_star, params_even)

            # Compute deltaF
            theta2 = theta2_m_phi + phi
            deltaF = _delta_F_m_total_rotation(theta1, theta2, Omega1, Omega2, a, e, E, Lz,
                            omega, model_star, basis_list[k], tabcn,
                            distributionfunction_even, params_even, distributionfunction_odd)
            sum += R * dvphi * deltaF

            # Compute <vphi>
            EL = (E, Lz)
            F0_even = DistributionFunctions.DistributionFunction(EL, distributionfunction_even)
            F0_odd = DistributionFunctions.DistributionFunction(EL, distributionfunction_odd)
            F0 = F0_even + alphaM * F0_odd

            if (Lz >= 0.0)
                vphi_avg += dvphi * vphi * F0
                norm_vphi += dvphi * F0
            end

        end

        vphi_avg /= norm_vphi

        tab_dF[iV, iR] = real(sum)
        tab_dF_RvR[idx] = real(sum)
        tab_vphi_avg[iV, iR] = vphi_avg

        next!(prg)
    end

    # tab_dF ./= maximum(filter(!isnan, abs.(tab_dF))) 
    # tab_dF_RvR ./= maximum(filter(!isnan, abs.(tab_dF_RvR))) 

    # --- Plot ---

    plt = contourf(tabR, tabvR, real.(tab_dF_RvR), 
                    xlims=(Rmin, Rmax),
                    ylims=(vRmin, vRmax),
                    xlabel=L"R", ylabel=L"v_R", 
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\mathrm{Re}\ \delta F" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i" * " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg" )

    plot!(plt, tabR, tab_vRmax, color=:red, label=false, style=:dash)
    plot!(plt, tabR, -tab_vRmax, color=:red, label=false, style=:dash)


    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_F_R_vR.pdf")

    plt2 = contourf(tabR, tabvR, tab_vphi_avg, 
                    xlims=(Rmin, Rmax),
                    ylims=(vRmin, vRmax),
                    xlabel=L"R", ylabel=L"v_R", 
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\langle v_{\phi}\rangle" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i" * " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg" )

    plot!(plt2, tabR, tab_vRmax, color=:red, label=false, style=:dash)
    plot!(plt2, tabR, -tab_vRmax, color=:red, label=false, style=:dash)


    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt2, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/vphi_avg_R_vR.pdf")


    # Save as hf5 file
    mkpath("data/data_delta_F/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/data_delta_F/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_F_R_vR_phi_$(phi).hf5"
    file = h5open(namefile, "w")

    # Modes
    write(file, "tabR", collect(tabR))
    write(file, "tabvR", collect(tabvR))
    write(file, "tabRvR", tabRvR)
    write(file, "tab_delta_F", tab_dF)
    write(file, "tab_delta_F_RvR", tab_dF_RvR)
    write(file, "tab_vphi_avg", tab_vphi_avg)
    close(file)

    display(plt)
    readline()

    display(plt2)
    readline()


    return nothing


end


function test_dSigma_R_total_rotation!(phi::Float64, Rmax::Float64, nbR::Int64, nbvR::Int64, nbvphi::Int64,
                        omega::ComplexF64, model_gas::ModelGas, model_star::OrbitalElements.Potential,
                        tables_basis::TableBasis, basis_even::AstroBasis.AbstractAstroBasis, matrix_arrays::MatrixArrays,
                        distributionfunction_even::DistributionFunctions.DistributionFunction,
                        FHT_even::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef_even::Array{Float64,4},
                        tabωminωmax_even::Matrix{Float64},
                        params_even::LinearResponse.LinearParameters,
                        distributionfunction_odd::DistributionFunctions.DistributionFunction,
                        FHT_odd::FiniteHilbertTransform.AbstractFHT,
                        tabaHcoef_odd::Array{Float64,4},
                        tabωminωmax_odd::Matrix{Float64},
                        params_odd::LinearResponse.LinearParameters)

    potential = distributionfunction_even.potential

    Rmin = 0.01

    tabR = range(Rmin, Rmax, length=nbR)
    tabSigma_basis = zeros(Float64, nbR)
    tabSigma_itg = zeros(Float64, nbR)

    tabjR = zeros(Float64, nbR)


    println("--------------------------------")
    tabanbn = find_eigenmode_rotation(omega, nbasis, model_gas, tables_basis, matrix_arrays, 
                            FHT_even, tabaHcoef_even, tabωminωmax_even, params_even,
                            FHT_odd, tabaHcoef_odd, tabωminωmax_odd, params_odd) 

    taban = tabanbn[1:nbasis]
    tabbn = tabanbn[nbasis+1:2*nbasis]
    
    println("Eigenvector for the gas mode:")
    display(taban)
    println("Eigenvector for the stellar mode:")
    display(tabbn)

    tabcn = taban + tabbn

    println("--------------------------------")

    params_basis = tables_basis.params
    tables_basis_plot = TableBasis(params_basis, m, nmax, nbR,
                                zeros(Float64, nbR),
                                zeros(Float64, nbR),
                                zeros(Float64, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR),
                                zeros(Float64, nmax+1, nbR))

    @time fill_tables!(tables_basis_plot, collect(tabR))

    tab_Dnm_plot = tables_basis_plot.tab_Dnm
    Orbitalparams = params_even.Orbitalparams

    basis_list = [deepcopy(basis_even) for _ = 1:Threads.nthreads()]

    prg = Progress(nbR)
    for iR=1:nbR 
        R = tabR[iR]

        # Basis expansion
        dSigma = 0.0
        for n=0:nmax
            Dnl = tab_Dnm_plot[n+1, iR]
            dSigma += tabbn[n+1] * Dnl * exp(1im * m * phi)
        end
        tabSigma_basis[iR] = real(dSigma)


        # Integration of delta F 
        psiR = ψ(R, potential)
        vesc = sqrt(-2*psiR)
        dv, dχ = vesc/nbvR, 2π/nbvphi

        dSigma_tid = [0.0 + 0.0im for tid=1:Threads.nthreads()]
        djR_tid = [0.0 + 0.0im for tid=1:Threads.nthreads()]

        Threads.@threads :static for index=1:nbvR * nbvphi
            # index-1 = (iv-1)*nbphi + (ic-1)
            # index = (iv-1)*nbphi + ic

            tid = Threads.threadid()
            k = pos_threadid[tid]           # same convention as in your other functions
        
            iv = div(index-1, nbvphi) + 1
            ic = index - (iv-1)*nbvphi

        
            v = dv*(iv - 0.5)
            E = psiR + 0.5*v^2

            χ = dχ*(ic - 0.5)
            vR, vphi = v*cos(χ), v*sin(χ)
            Lz = R*vphi

            Lc = _compute_Lc(E)

            if ((E >= 0.0) || (abs(Lz) >= Lc))
                continue
            end

            a, e = OrbitalElements.ae_from_EL(E, abs(Lz), model_star, Orbitalparams)
            Omega1, Omega2 = OrbitalElements.frequencies_from_ae(a, e, model_star, Orbitalparams)

            if (Lz < 0.0)
                Omega2 = -Omega2
            end

            theta1, theta2_m_phi = _theta1_theta2_m_phi_total(R, vR, a, e, Lz, Omega1, Omega2, model_star, params_even)
            theta2 = theta2_m_phi + phi

            deltaF = _delta_F_m_total_rotation(theta1, theta2, Omega1, Omega2, a, e, E, Lz,
                        omega, model_star, basis_list[k], tabcn,
                        distributionfunction_even, params_even, distributionfunction_odd)

            dSigma_tid[k] += v*dv*dχ * deltaF
            djR_tid[k] += v*dv*dχ * vR * deltaF
        end

        tabSigma_itg[iR] = real(sum(dSigma_tid))   
        tabjR[iR] = real(sum(djR_tid))   
        next!(prg) 

    end


    plt = plot(tabR, [(tabSigma_basis) (tabSigma_itg)], 
                xlabel=L"R", ylabel=L"\delta \Sigma", 
                xlims=(0.0, Rmax),
                frame=:box,
                label=["Basis expansion" "DF integration"],
                title=L"\delta \Sigma" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i" * " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg" )

    plt2 = plot(tabR, [tabjR], 
                # yaxis=:log10,
                xlabel=L"R", ylabel=L"j_R", 
                xlims=(0.0, Rmax),
                frame=:box,
                label=false,
                title=L"j_R" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i" * " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg" )


    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/deltaSigma_phi_$(phi).pdf")

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt2, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/j_R_phi_$(phi).pdf")


    plt3a = plot(tabR, [tabSigma_basis],
            ylabel=L"\delta \Sigma",
            xlims=(0.0, Rmax),
            xformatter=_->"",            # hide x tick labels on the upper panel
            frame=:box,
            label=false,
            title=L"\delta \Sigma, \, j_R" * " for " * L"\omega=" *
                  string(trunc(real(omega), digits=3)) * "+" *
                  string(trunc(imag(omega), digits=3)) * "i" *
                  " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg")

    plt3b = plot(tabR, tabjR,
                xlabel=L"R", ylabel=L"j_R",
                xlims=(0.0, Rmax),
                frame=:box,
                label=false)

    plt3 = plot(plt3a, plt3b,
            layout=grid(2, 1, heights=[0.6, 0.4]),
            size=(600, 600),
            link=:x,                      # share the x axis
            margin=2Plots.mm)

    mkpath("data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt3, "data/figures/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/deltaSigma_j_R_phi_$(phi).pdf")


    # Save as hf5 file
    mkpath("data/data_delta_F/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/data_delta_F/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/deltaSigma_j_R_phi_$(phi).hf5"
    file = h5open(namefile, "w")

    # Modes
    write(file, "tabR", collect(tabR))
    write(file, "tabSigma_basis", collect(tabSigma_basis))
    write(file, "tabSigma_itg", tabSigma_itg)
    write(file, "tabjR", tabjR)
    close(file)

    display(plt)
    readline()

    display(plt2)
    readline()

    display(plt3)
    readline()

    return nothing

end
