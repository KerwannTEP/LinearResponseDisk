include("Model.jl")


function main_stellar()

    model, FHT, basis, params, distributionfunction = stellar_model_setup()

    # call the function to construct W matrices
    LinearResponse.RunWmat(model,FHT,basis,params)

    # call the function to compute G(u) functions
    LinearResponse.RunGfunc(distributionfunction,FHT,params)

    # call the function to compute Xi decomposition coefficients
    LinearResponse.compute_response_coefficients(FHT,params)


    matrixH, tabaHcoef, tabωminωmax = LinearResponse.PrepareM(params)


    nbRe = 200 #50
    nbIm = 200 #50
    nbomega = nbRe * nbIm

    omegaReMin = 0.0
    omegaReMax = 1.0
    omegaImMin = 0.0001
    omegaImMax = 0.1

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)


    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)


    println("--------------------------------")
    println("Sampling the frequency space ...")
    println("--------------------------------")

    matrixH_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]

    p = Progress(nbomega)

    Threads.@threads :static for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        tid = Threads.threadid()
        k = pos_threadid[tid]

        omega = tabReOmega[iRe] + 1im * tabImOmega[iIm]

        # Fill matrix H
        fill!(matrixH_list[k],0.0 + 0.0*im)
        LinearResponse.tabM!(omega,matrixH_list[k],tabaHcoef,tabωminωmax,FHT_list[k],params)

        logabsdetE, exp_ang = logabsdet(I - matrixH_list[k])
        tabLog10AbsDet[index] = logabsdetE / log(10.0)
        tabAngDet[index] = angle(exp_ang)

        next!(p)

    end


    println("--------------------------------")
    println("Plotting frequency space ...")
    println("--------------------------------")

    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{H})|",
                # size=(500,600), 
                legend=true)

    mkpath("data/figures/")
    savefig(plt, "data/figures/logabs_detE_eps_kuzmin_eps_$(eps).pdf")

    display(plt)
    readline()

   
    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg} (\mathbf{I} - \mathbf{H})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                # size=(500,600), 
                legend=false)
            
    mkpath("data/figures/")
    savefig(plt, "data/figures/angle_detE_eps_kuzmin_eps_$(eps).pdf")

    display(plt)
    readline()


    # CAUTION !!!!
    # FOR SOME REASON, REUSING omega MESSES UP WITH THE PLOTTING ABOVE !!!
    # TEST: REFACTOR THE FUNCTIONS ?


    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")

    omegaReMin = 0.0
    omegaReMax = 1.0
    omegaImMin = 0.0001
    omegaImMax = 0.1

    nbRe = 20#10
    nbIm = 20#10
    nbomega = nbRe * nbIm

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tab_omega0 = [tabReOmega[i] + 1im * tabImOmega[j] for i=1:nbRe,j=1:nbIm]
    tab_omega = zeros(ComplexF64, nbomega)
    tab_log10absdetE = zeros(ComplexF64, nbomega)

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        startingomg = tab_omega0[index]

        tid = Threads.threadid()
        k = pos_threadid[tid]

        identity_matrix = LinearResponse.make_identity_matrix(nbasis)

        fill!(matrixH_list[k],0.0 + 0.0*im)
        bestomg,detval = LinearResponse.FindDeterminantZero(startingomg,identity_matrix,matrixH_list[k],FHT_list[k],tabaHcoef,tabωminωmax,params)

        if !isnan(bestomg)
            tab_omega[index] = bestomg 
            tab_log10absdetE[index] = detval
        else
            tab_omega[index] = -Inf
            tab_log10absdetE[index] = Inf
        end

                
        next!(p)

    end


    println("--------------------------------")
    println("Filtering the unstable modes ...")
    println("--------------------------------")

    separation = 0.01
    tab_modes = filter_modes(tab_omega, separation)

    println("List of the unstable modes : ")
    display(tab_modes)

    println("--------------------------------")
    println("Plotting the unstable modes ...")
    println("--------------------------------")

    plt = scatter(real.(tab_omega), imag.(tab_omega),
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{M})|",
                xlims=(omegaReMin, omegaReMax),
                ylims=(omegaImMin, omegaImMax),
                c=:blue,
                frame=:box,
                # size=(500,600), 
                legend=false)

    scatter!(plt, real.(tab_modes), imag.(tab_modes),
                c=:red,
                legend=false)

    mkpath("data/figures/")
    savefig(plt, "data/figures/modes_kuzmin_eps_$(eps).pdf")

    display(plt)
    readline()

    println("--------------------------------")
    println("Shape of the modes ...")    


    Lmax = 2.0

    # TODO 

    # ILR : m*Omega(R) - kappa = m*Re(omega_mode)
    # OLR : m*Omega(R) + kappa = m*Re(omega_mode)

    xmin = -Lmax 
    xmax = Lmax 
    ymin = -Lmax 
    ymax = Lmax

    nbx = 100
    nby = 100

    nbxy = nbx * nby


    tabx = range(xmin, xmax, length=nbx)
    taby = range(ymin, ymax, length=nby)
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

    params_basis = ParametersBasis(G, bc)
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


    for (k, omega_mode) in enumerate(tab_modes)

        println("--------------------------------")

        fill!(matrixH,0.0 + 0.0*im)
        LinearResponse.tabM!(omega_mode,matrixH,tabaHcoef,tabωminωmax,FHT,params)


        eigenvalues = eigvals(matrixH)
        eigenvectors = eigvecs(matrixH)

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




        
        println("Eigenvector for the mode $(k):")
        display(taban)
        

        index = 1
        for iy=1:nby 
            y = taby[iy]
            for ix=1:nbx 
                x = tabx[ix]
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

        # Print omega in title
        plt = contourf(tabx, taby, tabSigma, 
                        xlims=(xmin, xmax),
                        ylims=(ymin, ymax),
                        xlabel=L"x", ylabel=L"y", 
                        aspect_ratio=1,
                        margin=0Plots.mm,
                        title=L"\delta \Sigma_{m=2}" * " for " * L"\omega=" * string(trunc(real(omega_mode), digits=3)) * "+" * string(trunc(imag(omega_mode), digits=3)) * "i")

        mkpath("data/figures/")
        savefig(plt, "data/figures/shape_mode_$(k)_kuzmin_eps_$(eps).pdf")

        display(plt)
        readline()

    end


    # TODO : save data


    return nothing 

end
