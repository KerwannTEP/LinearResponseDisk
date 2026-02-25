######################################################
# Gas component
######################################################

struct ParametersGas
    G::Float64 
    pref_polytrope::Float64 # gamma
    exp_polytrope::Float64 # Gamma
    # P = gamma * Sigma^Gamma
    # Isothermal case : Gamma=1 and gamma=c^2 where c is the sound speed

    ad::Float64
    ab::Float64
    ah::Float64
    Md::Float64
    Mb::Float64
    Mh::Float64

end

mutable struct ModelGas{T1<:Function, T2<:Function, T3<:Function, T4<:Function, T5<:Function, T6<:Function, T7<:Function, T8<:Function}

    _Sigma0::T1
    _psi0::T2
    _d_Sigma0_dR::T3
    _d_psi0_dR::T4
    _d2_Sigma0_dR2::T5
    _d2_psi0_dR2::T6
    _d3_Sigma0_dR3::T7
    _d3_psi0_dR3::T8

    params::ParametersGas

end


function _Omega0Sq(R::Float64, model::ModelGas)

    params = model.params
    pref_p = params.pref_polytrope
    exp_p = params.exp_polytrope

    dpsi0dR = model._d_psi0_dR(R, params)
    Sigma0 = model._Sigma0(R, params)
    dSigma0dR = model._d_Sigma0_dR(R, params)

    return 1.0/R * (dpsi0dR + pref_p*exp_p*Sigma0^(exp_p-2) * dSigma0dR)

end

function _d_Omega0Sq_dR(R::Float64, model::ModelGas)

    params = model.params
    pref_p = params.pref_polytrope
    exp_p = params.exp_polytrope

    dpsi0dR = model._d_psi0_dR(R, params)
    d2psi0dR2 = model._d2_psi0_dR2(R, params)
    Sigma0 = model._Sigma0(R, params)
    dSigma0dR = model._d_Sigma0_dR(R, params)
    d2Sigma0dR2 = model._d2_Sigma0_dR2(R, params)

    return -1.0/R^2 * (dpsi0dR + pref_p*exp_p*Sigma0^(exp_p-2) * dSigma0dR) + 1.0/R * (d2psi0dR2 + pref_p*exp_p * ((exp_p-2)*Sigma0^(exp_p-3) * dSigma0dR^2 -Sigma0^(exp_p-2)* d2Sigma0dR2) )

end

function _d2_Omega0Sq_dR2(R::Float64, model::ModelGas)

    params = model.params
    pref_p = params.pref_polytrope
    exp_p = params.exp_polytrope

    dpsi0dR = model._d_psi0_dR(R, params)
    d2psi0dR2 = model._d2_psi0_dR2(R, params)
    d3psi0dR3 = model._d3_psi0_dR3(R, params)
    Sigma0 = model._Sigma0(R, params)
    dSigma0dR = model._d_Sigma0_dR(R, params)
    d2Sigma0dR2 = model._d2_Sigma0_dR2(R, params)
    d3Sigma0dR3 = model._d3_Sigma0_dR3(R, params)

    line1 = 2.0/R^3 * (dpsi0dR + pref_p*exp_p*Sigma0^(exp_p-2) * dSigma0dR) - 1.0/R^2 * (d2psi0dR2 + pref_p*exp_p * ((exp_p-2)*Sigma0^(exp_p-3) * dSigma0dR^2 -Sigma0^(exp_p-2)* d2Sigma0dR2))
    line2 = -1.0/R^2 * (d2psi0dR2 + pref_p*exp_p * ((exp_p-2)*Sigma0^(exp_p-3) * dSigma0dR^2 -Sigma0^(exp_p-2)* d2Sigma0dR2))
    line3 = 1.0/R * (d3psi0dR3 + pref_p*exp_p * ((exp_p-2)*(exp_p-3)*Sigma0^(exp_p-4)*dSigma0dR^3 + 2*(exp_p-2)*Sigma0^(exp_p-3)*dSigma0dR*d2Sigma0dR2 + (exp_p-2)*Sigma0^(exp_p-3)*dSigma0dR*d2Sigma0dR2 + Sigma0^(exp_p-2)*d3Sigma0dR3) )

    return line1 + line2 + line3

end


function _kappa0Sq(R::Float64, model::ModelGas)

    Omega0Sq = _Omega0Sq(R, model)
    dOmegaSqdR = _d_Omega0Sq_dR(R, model)

    return 4.0*Omega0Sq + R*dOmegaSqdR

end

function _d_kappa0Sq_dR(R::Float64, model::ModelGas)

    dOmegaSqdR = _d_Omega0Sq_dR(R, model)
    d2OmegaSqdR2 = _d2_Omega0Sq_dR2(R, model)

    return 5.0*dOmegaSqdR + R*d2OmegaSqdR2

end


function _L(omega::T, R::Float64, fR::Float64, dfdR::Float64, d2fdR2::Float64, m::Int64, model::ModelGas) where T

    # d(Omega^2)/dR = 2 Omega0 dOmega0dR

    params = model.params

    Sigma0 = model._Sigma0(R, params)
    dSigma0dR = model._d_Sigma0_dR(R, params)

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