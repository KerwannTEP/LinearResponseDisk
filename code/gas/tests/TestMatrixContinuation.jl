using Plots
using LinearAlgebra
using LaTeXStrings
using ProgressMeter

include("../Basis.jl")
include("../basis/CluttonBrock1972.jl")
include("../tables_basis/TabulateCB72.jl")
include("../Model.jl")
include("../models/KuzminPlummer.jl")

include("../Matrix.jl")


function main()

    # m = 2
    # Considere L_pq = -2*pi*int_0^infty dR R L[Upm] Uqm
    # With the simplified : L[Upm] = - Sigma0/Delta d2UpmdR2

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
    nmax = 5 #15
    nbxi = 500 

    params_basis = ParametersBasis(G, ad)
    tables_basis = TableBasis(params_basis, m, nmax, nbxi,
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi))

    @time fill_tables!(tables_basis)
    # nbasis = nmax + 1

    nbRe = 200
    nbIm = 200
    nbomega = nbRe * nbIm


    omegaReMin = -0.5
    omegaReMax = 4.5
    omegaImMin = -0.5
    omegaImMax = 0.5


    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)
    tabLog10AbsDet = zeros(Float64, nbomega)
    tabAngDet = zeros(Float64, nbomega)

    println("--------------------------------")
    println("Sampling the frequency space ...")
    println("--------------------------------")

    p = 0
    q = 0


    prg = Progress(nbomega)

    Threads.@threads :static for index=1:nbomega
        # index = iRe + (iIm-1)*nbRe
        iIm = div(index-1, nbRe) + 1
        iRe = index - (iIm-1)*nbRe

        omega = tabReOmega[iRe] + 1im * tabImOmega[iIm]

        # Considere L_pq = -2*pi*int_0^infty dR R L[Upm] Uqm
        # With the simplified : L[Upm] = - Sigma0/Delta d2UpmdR2


        b = params_basis.b
        nbs = tables_basis.nbxi

        tab_xi = tables_basis.tab_xi
        tab_R = tables_basis.tab_R

        tab_Unm = tables_basis.tab_Unm
        # tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
        tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2

        # pref_p = params_model.pref_polytrope
        # exp_p = params_model.exp_polytrope

        sum = 0.0
        dxi = 2.0/nbs
        for i=1:nbs
            xi = tab_xi[i]
            R = tab_R[i]

            Sigma0 = model._Sigma0(R, params_model)

            Omega0 = sqrt(_Omega0Sq(R, model))
            kappa0Sq = _kappa0Sq(R, model)
            kappa0 = sqrt(kappa0Sq)

            tomega = omega - m*Omega0
            Delta = tomega^2 - kappa0Sq

            Uqm = tab_Unm[q+1, i]
            # Upm = tab_Unm[p+1, i]
            # dUpmdR = tab_d_Unm_dR[p+1, i]
            d2UpmdR2 = tab_d2_Unm_dR2[p+1, i]

            # fR = Upm
            # dfdR = dUpmdR
            # d2fdR2 = d2UpmdR2

            # L = - Sigma0 * d2UpmdR2 / Delta
            # L = - Sigma0 * d2UpmdR2 / (2*kappa0) * (1/(tomega-kappa0) - 1/(tomega+kappa0))

            L = - Sigma0 * d2UpmdR2 / (2*kappa0) * (1/(tomega-kappa0))
            # L = - Sigma0 * d2UpmdR2 / (2*kappa0) * (1/(tomega+kappa0))


            sum += 1.0/(1.0-xi)^2 * L * Uqm

        end
        sum *= dxi
        sum *= -2*pi*b^2

        tabLog10AbsDet[index] = log10(abs(sum))
        tabAngDet[index] = angle(sum)

        next!(prg)

    end

    println("--------------------------------")
    println("Plotting frequency space ...")
    println("--------------------------------")

    plt = contourf(tabReOmega, tabImOmega, tabLog10AbsDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |F(\omega)|",
                # size=(800,800), 
                legend=false)

    # mkpath("data/figures/")
    # savefig(plt, "data/figures/logabs_detE_eps_kuzmin_eps_$(eps).pdf")

    display(plt)
    readline()

   
    plt = contourf(tabReOmega, tabImOmega, tabAngDet, 
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\mathrm{arg} (F(\omega))",
                c=:hsv, linewidth=0, linecolor=:transparent,
                # size=(800,800), 
                legend=false)
            
    # mkpath("data/figures/")
    # savefig(plt, "data/figures/angle_detE_eps_kuzmin_eps_$(eps).pdf")

    display(plt)
    readline()


end


main()