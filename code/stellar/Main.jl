include("Model.jl")


function get_pos_threadid()

    list_threadid = zeros(Int64, Threads.nthreads())
    Threads.@threads :static for i=1:Threads.nthreads()
        list_threadid[i] = Threads.threadid()
    end

    pos_threadid = Dict(tid => i for (i, tid) in enumerate(list_threadid))
    return pos_threadid

end


function main_stellar()

    model, FHT, basis, params, distributionfunction = stellar_model_setup()

    # call the function to construct W matrices
    LinearResponse.RunWmat(model,FHT,basis,params)

    # call the function to compute G(u) functions
    LinearResponse.RunGfunc(distributionfunction,FHT,params)

    # call the function to compute Xi decomposition coefficients
    LinearResponse.compute_response_coefficients(FHT,params)

    # find a pole by using gradient descent
    startingomg = 0.05 + 0.01im
    bestomg,detval = LinearResponse.FindPole(startingomg,FHT,params)
    println("The zero-crossing frequency is $bestomg.")


    matrixH, tabaHcoef, tabωminωmax = LinearResponse.PrepareM(params)


    nbRe = 50
    nbIm = 50
    nbomega = nbRe * nbIm

    omegaReMin = 0.260
    omegaReMax = 0.262
    omegaImMin = 0.0001
    omegaImMax = 0.001

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)


    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)


    println("--------------------------------")
    println("Sampling the frequency space ...")
    println("--------------------------------")

    matrixH_list = [zeros(ComplexF64, nbasis, nbasis) for i=1:Threads.nthreads()]
    FHT_list = [deepcopy(FHT) for k=1:Threads.nthreads()]
    pos_threadid = get_pos_threadid()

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

end
