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
    l = 2
    n = 3

    epsr = 0.0001
    R = 0.5

    dUnldR_th = basis._d_Unl_dR(R, n, l, params_basis)
    Unl_p = basis._Unl(R+epsr, n, l, params_basis)
    Unl_m = basis._Unl(R-epsr, n, l, params_basis)
    dUnldR_num = (Unl_p - Unl_m)/(2*epsr)
    println("----------------------------")
    println("dUnl/dR [th]  = ", dUnldR_th)
    println("dUnl/dR [num] = ", dUnldR_num)

    # println("dphi/dR [th]  = ", _d_phi_dx_CB72(R/b, n, l))
    # println("dphi/dR [num] = ", (_phi_CB72(R/b+epsr,n,l)-_phi_CB72(R/b-epsr,n,l))/(2*epsr))

    dDnldR_th = basis._d_Dnl_dR(R, n, l, params_basis)
    Dnl_p = basis._Dnl(R+epsr, n, l, params_basis)
    Dnl_m = basis._Dnl(R-epsr, n, l, params_basis)
    dDnldR_num = (Dnl_p - Dnl_m)/(2*epsr)
    println("----------------------------")
    println("dDnl/dR [th]  = ", dDnldR_th)
    println("dDnl/dR [num] = ", dDnldR_num)


    d2UnldR2_th = basis._d2_Unl_dR2(R, n, l, params_basis)
    Unl_p = basis._Unl(R+epsr, n, l, params_basis)
    Unl_m = basis._Unl(R-epsr, n, l, params_basis)
    Unl = basis._Unl(R, n, l, params_basis)
    d2UnldR2_num = (Unl_p + Unl_m - 2*Unl)/(epsr^2)
    println("----------------------------")
    println("d2Unl/dR2 [th]  = ", d2UnldR2_th)
    println("d2Unl/dR2 [num] = ", d2UnldR2_num)

    d2DnldR2_th = basis._d2_Dnl_dR2(R, n, l, params_basis)
    Dnl_p = basis._Dnl(R+epsr, n, l, params_basis)
    Dnl_m = basis._Dnl(R-epsr, n, l, params_basis)
    Dnl = basis._Dnl(R, n, l, params_basis)
    d2DnldR2_num = (Dnl_p + Dnl_m - 2*Dnl)/(epsr^2)
    println("----------------------------")
    println("d2Dnl/dR2 [th]  = ", d2DnldR2_th)
    println("d2Dnl/dR2 [num] = ", d2DnldR2_num)

    return nothing

end

@time main()





