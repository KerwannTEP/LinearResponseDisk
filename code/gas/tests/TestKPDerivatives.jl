
include("../models/KuzminPlummer.jl")

using Plots
using LinearAlgebra

function main()

    G = 1.0
    M = 1.0
    a = 1.0

    R = 1.352
    eps = 0.001

    dpsidR_th = _d_psi_dR_gen_KP(R, G, M, a)
    psi_p = _psi_gen_KP(R+eps, G, M, a)
    psi_m = _psi_gen_KP(R-eps, G, M, a)
    dpsidR_num = (psi_p - psi_m)/(2*eps)
    println("----------------------------")
    println("dpsi/dR [th]  = ", dpsidR_th)
    println("dpsi/dR [num] = ", dpsidR_num)

    dSigmadR_th = _d_Sigma_dR_gen_KP(R, M, a)
    Sigma_p = _Sigma_gen_KP(R+eps, M, a)
    Sigma_m = _Sigma_gen_KP(R-eps, M, a)
    dSigmadR_num = (Sigma_p - Sigma_m)/(2*eps)
    println("----------------------------")
    println("dSigma/dR [th]  = ", dSigmadR_th)
    println("dSigma/dR [num] = ", dSigmadR_num)


    d2psidR2_th = _d2_psi_dR2_gen_KP(R, G, M, a)
    psi_p = _psi_gen_KP(R+eps, G, M, a)
    psi_m = _psi_gen_KP(R-eps, G, M, a)
    psi = _psi_gen_KP(R, G, M, a)
    d2psidR2_num = (psi_p + psi_m - 2*psi)/(eps^2)
    println("----------------------------")
    println("d2psi/dR2 [th]  = ", d2psidR2_th)
    println("d2psi/dR2 [num] = ", d2psidR2_num)

    d2SigmadR2_th = _d2_Sigma_dR2_gen_KP(R, M, a)
    Sigma_p = _Sigma_gen_KP(R+eps, M, a)
    Sigma_m = _Sigma_gen_KP(R-eps, M, a)
    Sigma = _Sigma_gen_KP(R, M, a)
    d2SigmadR2_num = (Sigma_p + Sigma_m - 2*Sigma)/(eps^2)
    println("----------------------------")
    println("d2Sigma/dR2 [th]  = ", d2SigmadR2_th)
    println("d2Sigma/dR2 [num] = ", d2SigmadR2_num)


    d3psidR3_th = _d3_psi_dR3_gen_KP(R, G, M, a)
    psi_p = _psi_gen_KP(R+eps, G, M, a)
    psi_m = _psi_gen_KP(R-eps, G, M, a)
    psi_pp = _psi_gen_KP(R+2*eps, G, M, a)
    psi_mm = _psi_gen_KP(R-2*eps, G, M, a)
    d3psidR3_num = (0.5*psi_pp - psi_p + psi_m - 0.5*psi_mm)/(eps^3)
    println("----------------------------")
    println("d3psi/dR3 [th]  = ", d3psidR3_th)
    println("d3psi/dR3 [num] = ", d3psidR3_num)

    d3SigmadR3_th = _d3_Sigma_dR3_gen_KP(R, M, a)
    Sigma_p = _Sigma_gen_KP(R+eps, M, a)
    Sigma_m = _Sigma_gen_KP(R-eps, M, a)
    Sigma_pp = _Sigma_gen_KP(R+2*eps, M, a)
    Sigma_mm = _Sigma_gen_KP(R-2*eps, M, a)
    d3SigmadR3_num = (0.5*Sigma_pp - Sigma_p + Sigma_m - 0.5*Sigma_mm)/(eps^3)
    println("----------------------------")
    println("d3Sigma/dR3 [th]  = ", d3SigmadR3_th)
    println("d3Sigma/dR3 [num] = ", d3SigmadR3_num)


    return nothing

end

@time main()





