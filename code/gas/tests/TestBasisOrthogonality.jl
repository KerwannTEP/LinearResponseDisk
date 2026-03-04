using Plots
using LinearAlgebra

include("../Basis.jl")
include("../basis/CluttonBrock1972.jl")
include("../Model.jl")
include("../models/KuzminPlummer.jl")


# Bi-orthogonality works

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

    
    # - 2pi int dR R Unl Dn'l = delta_{nn'}
    # R^2 = b^2 (1+xi)/(1-xi)
    # R dR = b^2 dxi/(1-xi)^2

    nbs = 10000 

    b = params_basis.b
    l = 0
    nmax = 10

    matG = zeros(Float64, nmax+1, nmax+1)

    for n=0:nmax 
        for np=1:nmax
    
            sum = 0.0
            dxi = 2.0/nbs
            for i=1:nbs 
                xi = -1.0 + dxi*(i-0.5)
                R = b * sqrt((1+xi)/(1-xi))
                Unl = basis._Unl(R, n, l, params_basis)
                Dnpl = basis._Dnl(R, np, l, params_basis)
                sum += dxi * b^2/(1-xi)^2 * Unl * Dnpl 
            end
            sum *= -2*pi

            matG[n+1,np+1] = sum
        end
    end

    display(matG)


    return nothing

end

@time main()





