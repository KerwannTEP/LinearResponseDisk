using Plots
using LinearAlgebra

include("../Basis.jl")
include("../basis/CluttonBrock1972.jl")
include("../Model.jl")
include("../models/KuzminPlummer.jl")


# Bi-orthogonality works
# Works

function main()

    G = 1.0
    
    ad = 1.0
    ab = 0.1
    ah = 2.0

    Md = 1.0
    Mb = 0.0
    Mh = 0.0

    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    params_basis = ParametersBasis(G, ad)
    basis = RadialBasis(_Unl_CB72, _d_Unl_dR_CB72, _d2_Unl_dR2_CB72,
                        _Dnl_CB72, _d_Dnl_dR_CB72, _d2_Dnl_dR2_CB72, 
                        params_basis)

    pref_polytrope = 0.2
    exp_polytrope = 4/3
    params_model = ParametersGas(G, pref_polytrope, exp_polytrope,
                                 ad, ab, ah, Md, Mb, Mh)
    model = ModelGas(_Sigma0_KP, _psi0_KP, 
                     _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                     _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                     _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                     params_model)

    
    # an = - 2pi int dR R Sigma(R) Un0(R)
    # R^2 = b^2 (1+xi)/(1-xi)
    # R dR = b^2 dxi/(1-xi)^2

    nmax = 20
    nbs = 100000
    b = params_basis.b

    taban = zeros(Float64, nmax+1)
    for n=0:nmax 
        an = 0.0
        dxi = 2.0/nbs
        for i=1:nbs 
            xi = -1.0 + dxi*(i-0.5)
            R = b * sqrt((1+xi)/(1-xi))
            Un0 = basis._Unl(R, n, 0, params_basis) 
            Sigma = model._Sigma0(R, params_model)
            an += dxi * b^2/(1-xi)^2 * Un0 * Sigma
        end
        an *= -2*pi 
        taban[n+1] = an 
    end

    Rmin = 0.01
    Rmax = 5.0
    nbR = 200
    tabR = range(Rmin, Rmax, length=nbR)
    tabSigma = model._Sigma0.(tabR, Ref(params_model))
    tabPsi = model._psi0.(tabR, Ref(params_model))
    tabSigmaExp = zeros(Float64, nbR)
    tabPsiExp = zeros(Float64, nbR)
    for i=1:nbR 
        SigmaExp = 0.0
        PsiExp = 0.0
        R = tabR[i]
        for n=0:nmax 
            SigmaExp += taban[n+1] * basis._Dnl(R, n, 0, params_basis)
            PsiExp += taban[n+1] * basis._Unl(R, n, 0, params_basis)
        end
        tabSigmaExp[i] = SigmaExp
        tabPsiExp[i] = PsiExp
    end

    display(taban)

    plt = plot(tabR, [tabSigma tabSigmaExp], label=["Theory" "Expansion"])
    display(plt)
    readline()

    plt = plot(tabR, [tabPsi tabPsiExp], label=["Theory" "Expansion"])
    display(plt)
    readline()


    return nothing

end

@time main()





