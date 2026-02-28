include("../models/KuzminPlummer.jl")
include("../basis/CluttonBrock1972.jl")
include("../tables_basis/TabulateCB72.jl")
include("../Matrix.jl")

using Plots
using LinearAlgebra
using LaTeXStrings
using ProgressMeter

function main()

    println("--------------------------------")
    println("Creating gas model ...")
    println("--------------------------------")

    G = 1.0
    
    ad = 1.0
    ab = 0.1
    ah = 2.0

    Md = 1.0
    Mb = 0.0
    Mh = 0.0

    eps = 0.10
    exp_polytrope = 4/3

    pref_polytrope = (G * Md) / (3 * exp_polytrope * ad) * eps / (Md/(2*pi* ad^2))^(exp_polytrope-1)
    println("gamma = ", pref_polytrope)

    params_model = ParametersGas(G, pref_polytrope, exp_polytrope,
                                 ad, ab, ah, Md, Mb, Mh)
    model = ModelGas(_Sigma0_KP, _psi0_KP, 
                     _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                     _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                     _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                     params_model)


    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    println("--------------------------------")
    println("Constructing the basis ...")
    println("--------------------------------")

    m = 2 # Assume m >= 0
    nmax = 15
    nbxi = 100 

    params_basis = ParametersBasis(G, ad)
    tables_basis = TableBasis(params_basis, m, nmax, nbxi,
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi))

    @time fill_tables!(tables_basis)
    nbasis = nmax + 1

    nbRe = 200
    nbIm = 200
    nbomega = nbRe * nbIm

    omegaReMin = 0.0
    omegaReMax = 2.5

    omegaImMin = 0.05
    omegaImMax = 2.0


    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)
    tabAbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)
    tabDet = zeros(ComplexF64, nbomega)

    println("--------------------------------")
    println("Sampling the frequency space ...")
    println("--------------------------------")

    p = Progress(nbomega)

    Threads.@threads :static for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        omega = tabReOmega[iRe] + 1im * tabImOmega[iIm]

        matrixP = zeros(ComplexF64, nbasis, nbasis)
        matrixL = zeros(ComplexF64, nbasis, nbasis)

        fill_matrix_P_tables!(matrixP, omega, model, tables_basis)
        fill_matrix_L_tables!(matrixL, omega, model, tables_basis)

        detE = det(I - matrixP - matrixL)

        tabDet[index] = detE
        tabAbsDet[index] = abs(detE)
        tabAngDet[index] = angle(detE)

        next!(p)

    end

    println("--------------------------------")
    println("Plotting frequency space ...")
    println("--------------------------------")

    plt = contourf(tabReOmega, tabImOmega, log10.(tabAbsDet), 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{M})|",
                size=(500,600), legend=false)
    display(plt)
    readline()

    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg} (\mathbf{I} - \mathbf{M})",
                c=:hsv, linewidth=0, linecolor=:transparent,
                size=(500,600), legend=false)
    display(plt)
    readline()

    return nothing

end

main()