########################################################################################################################
# Plot the DF perturbation in (R, v_R) space
########################################################################################################################

function _theta1_theta2_m_phi_stellar(R::Float64, vR::Float64, a::Float64, e::Float64, Lz::Float64, Omega1::Float64, Omega2::Float64, 
                            model_star::OrbitalElements.Potential, params_even::LinearResponse.LinearParameters)

    theta1 = 0.0
    theta2 = 0.0

    # Integrate from w=1
    Orbitalparams = params_even.Orbitalparams
    wR = 2.0 * sin(asin(clamp((R/a - 1)/e, -1.0, 1.0)) / 3)
    dw = (1.0-wR)/Kw

    for i=1:Kw 
        w = 1.0 - dw * (i-0.5)
        dθ1dw, dθ2dw = OrbitalElements.angles_gradient(w, a, e, model_star, Orbitalparams, L=abs(Lz), Ω1=Omega1, Ω2=abs(Omega2))
        if (Lz < 0.0)
            dθ2dw = -dθ2dw
        end
        theta1 += dθ1dw * dw
        theta2 += dθ2dw * dw
    end

    if (vR >= 0.0)
        theta1 = pi - theta1
        theta2 = -theta2
        return theta1, theta2

    else (vR < 0.0)
        theta1 = pi + theta1
        theta2 = theta2
        return theta1, theta2
    end

end


function _delta_Fk_stellar(k1::Int64, k2::Int64, Omega1::Float64, Omega2::Float64, a::Float64, e::Float64, E::Float64, Lz::Float64, 
                    omega::ComplexF64, model_star::OrbitalElements.Potential,
                    basis::AstroBasis.AbstractAstroBasis, tabbn::Vector{ComplexF64},
                    distributionfunction::DistributionFunctions.DistributionFunction,
                    params::LinearResponse.LinearParameters)

    EL = (E, Lz)
    DFDEval, DFDLval = DistributionFunctions.gradient(EL,distributionfunction)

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
        bp = tabbn[p+1]
        dF += -bp * kdotF0/den * W[p+1]
    end

    return dF

end

function _delta_F_m_stellar(theta1::Float64, theta2::Float64, Omega1::Float64, Omega2::Float64, a::Float64, e::Float64, E::Float64, Lz::Float64, 
                    omega::ComplexF64, model_star::OrbitalElements.Potential,
                    basis_even::AstroBasis.AbstractAstroBasis, tabbn::Vector{ComplexF64},
                    distributionfunction_even::DistributionFunctions.DistributionFunction,
                    params_even::LinearResponse.LinearParameters)

    dF = 0.0
    k2 = m

    EL = (E, Lz)

    DFDEval, DFDLval = DistributionFunctions.gradient(EL,distributionfunction_even)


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
            bp = tabbn[p+1]
            dF += -bp * kdotF0/den * W[p+1] * exp(1im * (k1*theta1 + k2*theta2))
        end

    end


    return dF

end


function plot_deltaFk_stellar_Ra_Va!(k1::Int64, Rmax::Float64, nbR::Int64, nbV::Int64,
                            omega::ComplexF64, model_star::OrbitalElements.Potential,
                            basis::AstroBasis.AbstractAstroBasis, 
                            distributionfunction::DistributionFunctions.DistributionFunction,
                            FHT::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef::Array{Float64,4},
                            tabωminωmax::Matrix{Float64},
                            params::LinearResponse.LinearParameters)

    potential = distributionfunction.potential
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

    matrixH = zeros(ComplexF64, nbasis, nbasis)
    fill!(matrixH,0.0 + 0.0*im)
    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    eigenvalues = eigvals(f_disk * 2.0*f_star * matrixH)
    eigenvectors = eigvecs(f_disk * 2.0*f_star * matrixH)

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
    tabbn = eigenvectors[:, index]
    
    println("Eigenvector for the mode:")
    display(tabbn)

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

    Orbitalparams = params.Orbitalparams
    tab_Vc = [sqrt(R*dψ(R, potential)) for R in tabR]
    basis_list = [deepcopy(basis) for _ = 1:Threads.nthreads()]

    prg = Progress(nbR * nbV)
    Threads.@threads :static for idx=1:nbRV
        iR = (idx - 1) % nbV + 1
        iV = (idx - 1) ÷ nbV + 1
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
        Orbitalparams = params.Orbitalparams
        a, e = OrbitalElements.ae_from_EL(E, abs(Lz), model_star, Orbitalparams)
        Omega1, Omega2 = OrbitalElements.frequencies_from_ae(a, e, model_star, Orbitalparams)

        if (Lz < 0.0)
            Omega2 = -Omega2
        end

       
        tab_dF[iV, iR]  = abs(_delta_Fk_stellar(k1, k2, Omega1, Omega2, a, e, E, Lz,
                              omega, model_star, basis_list[k], tabbn,
                              distributionfunction, params))

        tab_dF_RvR[idx] = abs(_delta_Fk_stellar(k1, k2, Omega1, Omega2, a, e, E, Lz,
                              omega, model_star, basis_list[k], tabbn,
                              distributionfunction, params))

        next!(prg)
    end

    tab_dF ./= maximum(filter(!isnan, tab_dF)) 
    tab_dF_RvR ./= maximum(filter(!isnan, tab_dF_RvR)) 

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

    mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_Fk_R_V_k1_$(k1).pdf")


    # Save as hf5 file
    mkpath("data/data_delta_F/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/data_delta_F/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_Fk_R_V_k1_$(k1).hf5"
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


function plot_deltaF_stellar_R_vR!(phi::Float64, Rmax::Float64, nbR::Int64, nbvR::Int64, nbvphi::Int64,
                            omega::ComplexF64, model_star::OrbitalElements.Potential,
                            basis::AstroBasis.AbstractAstroBasis, 
                            distributionfunction::DistributionFunctions.DistributionFunction,
                            FHT::FiniteHilbertTransform.AbstractFHT,
                            tabaHcoef::Array{Float64,4},
                            tabωminωmax::Matrix{Float64},
                            params::LinearResponse.LinearParameters)

    potential = distributionfunction.potential

    Rmin = 0.01
    Rmax = Rmax 
    vRmin = -sqrt(-2*ψ(0.0, potential))
    vRmax = sqrt(-2*ψ(0.0, potential))

    nbRvR = nbR * nbvR

    tabR = range(Rmin, Rmax, length=nbR)
    tabvR = range(vRmin, vRmax, length=nbvR)

    # --- Evaluate on the (R, V_R) grid; matrices are [iV, iR] ---
    tab_dF  = fill(0.0, nbvR, nbR)
    tab_dF_RvR  = fill(0.0, nbvR*nbR)
    tab_vphi_avg  = fill(0.0, nbvR, nbR)

    println("--------------------------------")

    matrixH = zeros(ComplexF64, nbasis, nbasis)
    fill!(matrixH,0.0 + 0.0*im)
    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    # The matrix H is the stellar matrix for a self-consistent system of mass M 
    # Hence the prefactor f_star * f_disk in front 
    # See paper (to do)
    eigenvalues = eigvals(f_disk * 2.0*f_star * matrixH)
    eigenvectors = eigvecs(f_disk * 2.0*f_star * matrixH)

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
    tabbn = eigenvectors[:, index]
    
    println("Eigenvector for the mode:")
    display(tabbn)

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

    Orbitalparams = params.Orbitalparams
    basis_list = [deepcopy(basis) for _ = 1:Threads.nthreads()]

    prg = Progress(nbR * nbvR)
    Threads.@threads :static for idx=1:nbRvR
        iR = (idx - 1) % nbvR + 1
        iV = (idx - 1) ÷ nbvR + 1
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
            Orbitalparams = params.Orbitalparams
            a, e = OrbitalElements.ae_from_EL(E, abs(Lz), model_star, Orbitalparams)
            Omega1, Omega2 = OrbitalElements.frequencies_from_ae(a, e, model_star, Orbitalparams)

            if (Lz < 0.0)
                Omega2 = -Omega2
            end

            # Compute theta_1, theta_2-phi
            theta1, theta2_m_phi = _theta1_theta2_m_phi_stellar(R, vR, a, e, Lz, Omega1, Omega2, model_star, params)

            # Compute deltaF
            theta2 = theta2_m_phi + phi
            deltaF = _delta_F_m_stellar(theta1, theta2, Omega1, Omega2, a, e, E, Lz,
                            omega, model_star, basis_list[k], tabbn,
                            distributionfunction, params)
            sum += R * dvphi * deltaF

            # Compute <vphi>
            EL = (E, Lz)
            F0 = DistributionFunctions.DistributionFunction(EL, distributionfunction)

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

    tab_dF ./= maximum(filter(!isnan, abs.(tab_dF))) 
    tab_dF_RvR ./= maximum(filter(!isnan, abs.(tab_dF_RvR))) 

    # --- Plot ---

    plt = contourf(tabR, tabvR, real.(tab_dF_RvR), 
                    xlims=(Rmin, Rmax),
                    ylims=(vRmin, vRmax),
                    xlabel=L"R", ylabel=L"v_R", 
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\mathrm{Re}\,\delta F" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i" * " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg" )

    plot!(plt, tabR, tab_vRmax, color=:red, label=false, style=:dash)
    plot!(plt, tabR, -tab_vRmax, color=:red, label=false, style=:dash)


    mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_F_R_vR.pdf")

    plt2 = contourf(tabR, tabvR, tab_vphi_avg, 
                    xlims=(Rmin, Rmax),
                    ylims=(vRmin, vRmax),
                    xlabel=L"R", ylabel=L"v_R", 
                    margin=0Plots.mm,
                    color=:viridis,
                    title=L"\langle v_{\phi}\rangle" * " for " * L"\omega=" * string(trunc(real(omega), digits=3)) * "+" * string(trunc(imag(omega), digits=3)) * "i" * " at " * L"\phi=" * string(trunc(phi*180/pi, digits=3)) * " deg" )

    plot!(plt2, tabR, tab_vRmax, color=:red, label=false, style=:dash)
    plot!(plt2, tabR, -tab_vRmax, color=:red, label=false, style=:dash)


    mkpath("data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    savefig(plt2, "data/figures/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/vphi_avg_R_vR.pdf")


    # Save as hf5 file
    mkpath("data/data_delta_F/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/data_delta_F/stars/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/delta_F_R_vR_phi_$(phi).hf5"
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