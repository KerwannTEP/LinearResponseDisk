using Plots
using LinearAlgebra

include("../Basis.jl")
include("../basis/CluttonBrock1972.jl")
include("../Model.jl")
include("../models/KuzminPlummer.jl")


function main()

    G = 1.0
    M = 1.0
    a = 1.0

    R = 1.352
    epsr = 0.001

    dpsidR_th = _d_psi_dR_gen_KP(R, G, M, a)
    psi_p = _psi_gen_KP(R+epsr, G, M, a)
    psi_m = _psi_gen_KP(R-epsr, G, M, a)
    dpsidR_num = (psi_p - psi_m)/(2*epsr)
    println("----------------------------")
    println("dpsi/dR [th]  = ", dpsidR_th)
    println("dpsi/dR [num] = ", dpsidR_num)

    dSigmadR_th = _d_Sigma_dR_gen_KP(R, M, a)
    Sigma_p = _Sigma_gen_KP(R+epsr, M, a)
    Sigma_m = _Sigma_gen_KP(R-epsr, M, a)
    dSigmadR_num = (Sigma_p - Sigma_m)/(2*epsr)
    println("----------------------------")
    println("dSigma/dR [th]  = ", dSigmadR_th)
    println("dSigma/dR [num] = ", dSigmadR_num)


    d2psidR2_th = _d2_psi_dR2_gen_KP(R, G, M, a)
    psi_p = _psi_gen_KP(R+epsr, G, M, a)
    psi_m = _psi_gen_KP(R-epsr, G, M, a)
    psi = _psi_gen_KP(R, G, M, a)
    d2psidR2_num = (psi_p + psi_m - 2*psi)/(epsr^2)
    println("----------------------------")
    println("d2psi/dR2 [th]  = ", d2psidR2_th)
    println("d2psi/dR2 [num] = ", d2psidR2_num)

    d2SigmadR2_th = _d2_Sigma_dR2_gen_KP(R, M, a)
    Sigma_p = _Sigma_gen_KP(R+epsr, M, a)
    Sigma_m = _Sigma_gen_KP(R-epsr, M, a)
    Sigma = _Sigma_gen_KP(R, M, a)
    d2SigmadR2_num = (Sigma_p + Sigma_m - 2*Sigma)/(epsr^2)
    println("----------------------------")
    println("d2Sigma/dR2 [th]  = ", d2SigmadR2_th)
    println("d2Sigma/dR2 [num] = ", d2SigmadR2_num)


    d3psidR3_th = _d3_psi_dR3_gen_KP(R, G, M, a)
    psi_p = _psi_gen_KP(R+epsr, G, M, a)
    psi_m = _psi_gen_KP(R-epsr, G, M, a)
    psi_pp = _psi_gen_KP(R+2*epsr, G, M, a)
    psi_mm = _psi_gen_KP(R-2*epsr, G, M, a)
    d3psidR3_num = (0.5*psi_pp - psi_p + psi_m - 0.5*psi_mm)/(epsr^3)
    println("----------------------------")
    println("d3psi/dR3 [th]  = ", d3psidR3_th)
    println("d3psi/dR3 [num] = ", d3psidR3_num)

    d3SigmadR3_th = _d3_Sigma_dR3_gen_KP(R, M, a)
    Sigma_p = _Sigma_gen_KP(R+epsr, M, a)
    Sigma_m = _Sigma_gen_KP(R-epsr, M, a)
    Sigma_pp = _Sigma_gen_KP(R+2*epsr, M, a)
    Sigma_mm = _Sigma_gen_KP(R-2*epsr, M, a)
    d3SigmadR3_num = (0.5*Sigma_pp - Sigma_p + Sigma_m - 0.5*Sigma_mm)/(epsr^3)
    println("----------------------------")
    println("d3Sigma/dR3 [th]  = ", d3SigmadR3_th)
    println("d3Sigma/dR3 [num] = ", d3SigmadR3_num)

    println("============================")
    println("============================")

    G = 1.0
    
    ad = 1.0
    ab = 0.1
    ah = 2.0

    Md = 1.0
    Mb = 0.2
    Mh = 0.1

    pref_polytrope = 0.5
    exp_polytrope = 2.0
    params_model = ParametersGas(G, pref_polytrope, exp_polytrope,
                                 ad, ab, ah, Md, Mb, Mh)
    model = ModelGas(_Sigma0_KP, _psi0_KP, 
                     _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                     _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                     _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                     params_model)

    dOmegaSqdR_th = _d_Omega0Sq_dR(R, model)
    OmegaSq_p = _Omega0Sq(R+epsr, model)
    OmegaSq_m = _Omega0Sq(R-epsr, model)
    dOmegaSqdR_num = (OmegaSq_p - OmegaSq_m)/(2*epsr)
    println("dOmegaSq/dR [th]  = ", dOmegaSqdR_th)
    println("dOmegaSq/dR [num] = ", dOmegaSqdR_num)

    d2OmegaSqdR2_th = _d2_Omega0Sq_dR2(R, model)
    OmegaSq_p = _Omega0Sq(R+epsr, model)
    OmegaSq_m = _Omega0Sq(R-epsr, model)
    OmegaSq = _Omega0Sq(R, model)
    d2OmegaSqdR2_num = (OmegaSq_p + OmegaSq_m - 2*OmegaSq)/(epsr^2)
    println("----------------------------")
    println("d2OmegaSq/dR2 [th]  = ", d2OmegaSqdR2_th)
    println("d2OmegaSq/dR2 [num] = ", d2OmegaSqdR2_num)


    dkappaSqdR_th = _d_kappa0Sq_dR(R, model)
    kappaSq_p = _kappa0Sq(R+epsr, model)
    kappaSq_m = _kappa0Sq(R-epsr, model)
    dkappaSqdR_num = (kappaSq_p - kappaSq_m)/(2*epsr)
    println("----------------------------")
    println("dkappaSq/dR [th]  = ", dkappaSqdR_th)
    println("dkappaSq/dR [num] = ", dkappaSqdR_num)



    println("============================")
    println("============================")

    params_basis = ParametersBasis(G, ad)
    basis = RadialBasis(_Unl_CB72, _d_Unl_dR_CB72, _d2_Unl_dR2_CB72,
                        _Dnl_CB72, _d_Dnl_dR_CB72, _d2_Dnl_dR2_CB72, 
                        params_basis)

    p = 3
    m = 3

    pref_p = params_model.pref_polytrope
    exp_p = params_model.exp_polytrope

    Sigma0 = model._Sigma0(R, params_model)
    dSigma0dR = model._d_Sigma0_dR(R, params_model)
    d2Sigma0dR2 = model._d2_Sigma0_dR2(R, params_model)

    Dpm = basis._Dnl(R, p, m, params_basis)
    dDpmdR = basis._d_Dnl_dR(R, p, m, params_basis)
    d2DpmdR2 = basis._d2_Dnl_dR2(R, p, m, params_basis)

    Sigma0_p = model._Sigma0(R+epsr, params_model)
    Dpm_p = basis._Dnl(R+epsr, p, m, params_basis)
    fR_p = pref_p*exp_p*Sigma0_p^(exp_p-2)* Dpm_p
    Sigma0_m = model._Sigma0(R+epsr, params_model)
    Dpm_m = basis._Dnl(R-epsr, p, m, params_basis)
    fR_m = pref_p*exp_p*Sigma0_m^(exp_p-2)* Dpm_m
    dfdR_num = (fR_p-fR_m)/(2*epsr)
    dfdR_th = pref_p*exp_p* ((exp_p-2)*Sigma0^(exp_p-3)*dSigma0dR* Dpm + Sigma0^(exp_p-2)* dDpmdR)
    println("df/dR [th]  = ", dfdR_th)
    println("df/dR [num] = ", dfdR_num)


    Sigma0_p = model._Sigma0(R+epsr, params_model)
    Dpm_p = basis._Dnl(R+epsr, p, m, params_basis)
    fR_p = pref_p*exp_p*Sigma0_p^(exp_p-2)* Dpm_p
    Sigma0_m = model._Sigma0(R+epsr, params_model)
    Dpm_m = basis._Dnl(R-epsr, p, m, params_basis)
    fR_m = pref_p*exp_p*Sigma0_m^(exp_p-2)* Dpm_m
    Sigma0 = model._Sigma0(R, params_model)
    Dpm = basis._Dnl(R, p, m, params_basis)
    fR = pref_p*exp_p*Sigma0^(exp_p-2)* Dpm
    d2fRdR2_num = (fR_p + fR_m - 2*fR)/(epsr^2)
    d2fRdR2_th = pref_p*exp_p* ( ( (exp_p-2)*(exp_p-3)*Sigma0^(exp_p-4)*dSigma0dR^2 + (exp_p-2)*Sigma0^(exp_p-3)*d2Sigma0dR2)* Dpm + 2*(exp_p-2)*Sigma0^(exp_p-3)*dSigma0dR* dDpmdR + Sigma0^(exp_p-2)* d2DpmdR2)
    println("----------------------------")
    println("d2fR/dR2 [th]  = ", d2fRdR2_th)
    println("d2fR/dR2 [num] = ", d2fRdR2_num)


    return nothing

end

@time main()





