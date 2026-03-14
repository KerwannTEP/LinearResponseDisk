function _psi_gen_KP(R::Float64, G::Float64, M::Float64, a::Float64)

    return -G*M/sqrt(R^2+a^2)

end

function _d_psi_dR_gen_KP(R::Float64, G::Float64, M::Float64, a::Float64)

    return G*M*R/(R^2+a^2)^(3/2)

end

function _d2_psi_dR2_gen_KP(R::Float64, G::Float64, M::Float64, a::Float64)

    return G*M*(a^2-2*R^2)/(R^2+a^2)^(5/2)

end

function _d3_psi_dR3_gen_KP(R::Float64, G::Float64, M::Float64, a::Float64)

    return 3*G*M*(-3*a^2*R+2*R^3)/(R^2+a^2)^(7/2)

end


function _Sigma_gen_KP(R::Float64, M::Float64, a::Float64)

    return M/(2*pi) * a/(a^2+R^2)^(3/2)

end

function _d_Sigma_dR_gen_KP(R::Float64, M::Float64, a::Float64)

    return - (3*a*M*R)/(2*pi*(a^2+R^2)^(5/2))

end

function _d2_Sigma_dR2_gen_KP(R::Float64, M::Float64, a::Float64)

    return - (3*a*M*(a^2-4*R^2))/(2*pi*(a^2+R^2)^(7/2))

end

function _d3_Sigma_dR3_gen_KP(R::Float64, M::Float64, a::Float64)

    return (15*a*M*(3*a^2*R-4*R^3))/(2*pi*(a^2+R^2)^(9/2))

end



function _psi0_KP(R::Float64, params::ParametersGas)

    G = params.G

    psig = _psi_gen_KP(R, G, M_g, ac)
    psis = _psi_gen_KP(R, G, M_s, ac)
    psih = _psi_gen_KP(R, G, M_h, ac)

    return psig + psis + psih 

end

function _d_psi0_dR_KP(R::Float64, params::ParametersGas)

    G = params.G

    dpsig = _d_psi_dR_gen_KP(R, G, M_g, ac)
    dpsis = _d_psi_dR_gen_KP(R, G, M_s, ac)
    dpsih = _d_psi_dR_gen_KP(R, G, M_h, ac)

    return dpsig + dpsis + dpsih 

end

function _d2_psi0_dR2_KP(R::Float64, params::ParametersGas)

    G = params.G

    d2psig = _d2_psi_dR2_gen_KP(R, G, M_g, ac)
    d2psis = _d2_psi_dR2_gen_KP(R, G, M_s, ac)
    d2psih = _d2_psi_dR2_gen_KP(R, G, M_h, ac)

    return d2psig + d2psis + d2psih 

end

function _d3_psi0_dR3_KP(R::Float64, params::ParametersGas)

    G = params.G

    d3psig = _d3_psi_dR3_gen_KP(R, G, M_g, ac)
    d3psis = _d3_psi_dR3_gen_KP(R, G, M_s, ac)
    d3psih = _d3_psi_dR3_gen_KP(R, G, M_h, ac)

    return d3psig + d3psis + d3psih 

end


function _Sigma0_KP(R::Float64, params::ParametersGas)

    Sigmag = _Sigma_gen_KP(R, M_g, ac)

    return Sigmag

end

function _d_Sigma0_dR_KP(R::Float64, params::ParametersGas)

    dSigmag = _d_Sigma_dR_gen_KP(R, M_g, ac)

    return dSigmag

end

function _d2_Sigma0_dR2_KP(R::Float64, params::ParametersGas)

    d2Sigmag = _d2_Sigma_dR2_gen_KP(R, M_g, ac)

    return d2Sigmag

end

function _d3_Sigma0_dR_KP(R::Float64, params::ParametersGas)

    d3Sigmag = _d3_Sigma_dR3_gen_KP(R, M_g, ac)

    return d3Sigmag

end