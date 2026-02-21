######################################################
# Gas component
######################################################

struct ParametersGas
    c::Float64
    G::Float64 

    ad::Float64
    ab::Float64
    ah::Float64
    Md::Float64
    Mb::Float64
    Mh::Float64

end

mutable struct ModelGas{T1<:Function, T2<:Function, T3<:Function, T4<:Function, T5<:Function, T6<:Function}

    _Sigma0::T1
    _psi0::T2
    _d_Sigma0_dR::T3
    _d_psi0_dR::T4
    _d2_Sigma0_dR2::T5
    _d2_psi0_dR2::T6

    params::ParametersGas

end

# Omega0^2 = 1/R (dpsi0/dR + c^2/Sigma0 dSigma0/dR)
function _Omega0Sq(R::Float64, model::ModelGas)

    params = model.params
    c = params.c

    dpsi0dR = model._d_psi0_dR(R)
    Sigma0 = model._Sigma0(R)
    dSigma0dR = model._d_Sigma0_dR(R)

    return 1.0/R * (dpsi0dR + c^2/Sigma0 * dSigma0dR)

end

# d(Omega0^2)/dR = -1/R^2 (dpsi0/dR + c^2/Sigma0 dSigma0/dR) + 1/R (d2psi0/dR2 + c^2 d(1/Sigma0 dSigma0/dR)/dR )
# = -1/R^2 (dpsi0/dR + c^2/Sigma0 dSigma0/dR) + 1/R (d2psi0/dR2 + c^2 (Sigma0 d2Sigma0/dR2 - dSigma0/dR dSigma0/dR)/Sigma0^2 )
function _d_Omega0Sq_dR(R::Float64, model::ModelGas)

    params = model.params
    c = params.c

    dpsi0dR = model._d_psi0_dR(R)
    d2psi0dR2 = model._d2_psi0_dR2(R)
    Sigma0 = model._Sigma0(R)
    dSigma0dR = model._d_Sigma0_dR(R)
    d2Sigma0dR2 = model._d2_Sigma0_dR2(R)

    return -1.0/R^2 * (dpsi0dR + c^2/Sigma0 * dSigma0dR) + 1.0/R * (d2psi0dR2 + c^2 * (Sigma0 * d2Sigma0dR2 - dSigma0dR^2)/Sigma0^2 )

end

# kappa0^2 = 1/R^3 d/dR(R^4 Omega0^2) = 1/R^3 d/dR(R^3 (dpsi0/dR + c^2/Sigma0 dSigma0/dR) )
# = 1/R^3 d/dR(R^3 dpsi0/dR) + c^2/R^3 d/dR(R^3/Sigma0 dSigma0/dR)
# = 3/R dpsi0/dR + d2psi0/dR2 + c^2/R^3 d/dR(R^3/Sigma0) dSigma0/dR + c^2/Sigma0 d2Sigma0/dR2
# = 3/R dpsi0/dR + d2psi0/dR2 + c^2/R^3 (3*R^2*Sigma0 - R^3*dSigma0/dR)/Sigma0^2 dSigma0/dR + c^2/Sigma0 d2Sigma0/dR2
# = 3/R dpsi0/dR + d2psi0/dR2 + c^2*(3*Sigma0/R - dSigma0/dR)/Sigma0^2 dSigma0/dR + c^2/Sigma0 d2Sigma0/dR2
function _kappa0Sq(R::Float64, model::ModelGas)

    params = model.params
    c = params.c

    dpsi0dR = model._d_psi0_dR(R)
    d2psi0dR2 = model._d2_psi0_dR2(R)
    Sigma0 = model._Sigma0(R)
    dSigma0dR = model._d_Sigma0_dR(R)
    d2Sigma0dR2 = model._d2_Sigma0_dR2(R)

    return 3.0/R*dpsi0dR + d2psi0dR2 + c^2*(3.0*Sigma0/R-dSigma0dR)/Sigma0^2 * dSigma0dR + c^2/Sigma0 * d2Sigma0dR2

end

function _d_kappa0Sq_dR(R::Float64, model::ModelGas)

    # TODO

end


function _L(omega::T, R::Float64, fR::Float64, dfdR::Float64, d2fdR2::Float64, m::Float64, model::ModelGas) where T

    params = model.params
    c = params.c

    # d(Omega^2)/dR = 2 Omega0 dOmega0dR

    Sigma0 = model._Sigma0(R)
    dSigma0dR = model._d_Sigma0_dR(R)

    Omega0 = sqrt(_Omega0Sq(R, model))
    dOmega0dR = _d_Omega0Sq_dR(R, model) / (2.0 * Omega0)
    kappa0Sq = _kappa0Sq(R, model)
    dkappa0SqdR = _d_kappa0Sq_dR(R, model)

    tomega = omega - m*Omega0
    Delta = tomega^2 - kappa0Sq
    dDeltadR = 2*tomega*(-m*dOmega0dR) - dkappa0SqdR

    pref2 = -Sigma0/Delta
    pref1 = -1.0/R * ((Sigma0+R*dSigma0dR)*Delta - (R*Sigma0)*dDeltadR)/Delta^2
    pref0 = m^2*Sigma0/(R*Delta) + 2.0*m/(R*tomega) * ((dSigma0dR*Omega0+Sigma0*dOmega0dR)*Delta - (Sigma0*Omega0)*dDeltadR)/Delta^2

    return pref2 * d2fdR2 + pref1 * dfdR + pref0 * fR

end