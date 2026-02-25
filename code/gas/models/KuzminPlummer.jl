include("../Model.jl")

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
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    psid = _psi_gen_KP(R, G, Md, ad)
    psib = _psi_gen_KP(R, G, Mb, ab)
    psih = _psi_gen_KP(R, G, Mh, ah)

    return psid + psib + psih 

end

function _d_psi0_dR_KP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    dpsid = _d_psi_dR_gen_KP(R, G, Md, ad)
    dpsib = _d_psi_dR_gen_KP(R, G, Mb, ab)
    dpsih = _d_psi_dR_gen_KP(R, G, Mh, ah)

    return dpsid + dpsib + dpsih 

end

function _d2_psi0_dR2_KP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d2psid = _d2_psi_dR2_gen_KP(R, G, Md, ad)
    d2psib = _d2_psi_dR2_gen_KP(R, G, Mb, ab)
    d2psih = _d2_psi_dR2_gen_KP(R, G, Mh, ah)

    return d2psid + d2psib + d2psih 

end

function _d3_psi0_dR3_KP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d3psid = _d3_psi_dR3_gen_KP(R, G, Md, ad)
    d3psib = _d3_psi_dR3_gen_KP(R, G, Mb, ab)
    d3psih = _d3_psi_dR3_gen_KP(R, G, Mh, ah)

    return d3psid + d3psib + d3psih 

end


function _Sigma0_KP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    Sigmad = _Sigma_gen_KP(R, Md, ad)
    Sigmab = _Sigma_gen_KP(R, Mb, ab)
    Sigmah = _Sigma_gen_KP(R, Mh, ah)

    return Sigmad + Sigmab + Sigmah 

end

function _d_Sigma0_dR_KP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    dSigmad = _d_Sigma_dR_gen_KP(R, Md, ad)
    dSigmab = _d_Sigma_dR_gen_KP(R, Mb, ab)
    dSigmah = _d_Sigma_dR_gen_KP(R, Mh, ah)

    return dSigmad + dSigmab + dSigmah 

end

function _d2_Sigma0_dR2_KP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d2Sigmad = _d2_Sigma_dR2_gen_KP(R, Md, ad)
    d2Sigmab = _d2_Sigma_dR2_gen_KP(R, Mb, ab)
    d2Sigmah = _d2_Sigma_dR2_gen_KP(R, Mh, ah)

    return d2Sigmad + d2Sigmab + d2Sigmah 

end

function _d3_Sigma0_dR_KP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d3Sigmad = _d3_Sigma_dR3_gen_KP(R, Md, ad)
    d3Sigmab = _d3_Sigma_dR3_gen_KP(R, Mb, ab)
    d3Sigmah = _d3_Sigma_dR3_gen_KP(R, Mh, ah)

    return d3Sigmad + d3Sigmab + d3Sigmah 

end