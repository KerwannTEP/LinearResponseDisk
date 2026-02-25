include("../Model.jl")

using Bessels

########################################################################################################################
# Plummer component (bulge + halo)
########################################################################################################################

function _psi_gen_P(R::Float64, G::Float64, M::Float64, a::Float64)

    return -G*M/sqrt(R^2+a^2)

end

function _d_psi_dR_gen_P(R::Float64, G::Float64, M::Float64, a::Float64)

    return G*M*R/(R^2+a^2)^(3/2)

end

function _d2_psi_dR2_gen_P(R::Float64, G::Float64, M::Float64, a::Float64)

    return G*M*(a^2-2*R^2)/(R^2+a^2)^(5/2)

end

function _d3_psi_dR3_gen_P(R::Float64, G::Float64, M::Float64, a::Float64)

    return 3*G*M*(-3*a^2*R+2*R^3)/(R^2+a^2)^(7/2)

end


function _Sigma_gen_P(R::Float64, M::Float64, a::Float64)

    return M/(2*pi) * a/(a^2+R^2)^(3/2)

end

function _d_Sigma_dR_gen_P(R::Float64, M::Float64, a::Float64)

    return - (3*a*M*R)/(2*pi*(a^2+R^2)^(5/2))

end

function _d2_Sigma_dR2_gen_P(R::Float64, M::Float64, a::Float64)

    return - (3*a*M*(a^2-4*R^2))/(2*pi*(a^2+R^2)^(7/2))

end

function _d3_Sigma_dR3_gen_P(R::Float64, M::Float64, a::Float64)

    return (15*a*M*(3*a^2*R-4*R^3))/(2*pi*(a^2+R^2)^(9/2))

end


########################################################################################################################
# Exponential disk component
########################################################################################################################

function _Sigma_gen_E(R::Float64, M::Float64, a::Float64)

    Sigma0 = M/(2*pi*a^2)
    x = R/a 

    Sigma = Sigma0 * exp(-x)

    return Sigma

end

function _d_Sigma_dR_gen_E(R::Float64, M::Float64, a::Float64)

    Sigma0 = M/(2*pi*a^2)
    x = R/a 

    dSigmadx = - Sigma0 * exp(-x)

    return dSigmadx/a

end

function _d2_Sigma_dR2_gen_E(R::Float64, M::Float64, a::Float64)

    Sigma0 = M/(2*pi*a^2)
    x = R/a 

    d2Sigmadx2 = Sigma0 * exp(-x)

    return d2Sigmadx2/a^2

end

function _d3_Sigma_dR3_gen_E(R::Float64, M::Float64, a::Float64)

    Sigma0 = M/(2*pi*a^2)
    x = R/a 

    d3Sigmadx3 = - Sigma0 * exp(-x)

    return d3Sigmadx3/a^3

end


function _psi_gen_E(R::Float64, G::Float64, M::Float64, a::Float64)

    y = R/(2*a)
    
    I0 = besseli0(y)
    K0 = besselk0(y)
    I1 = besseli1(y)
    K1 = besselk1(y)

    psi = -G*M/a * (I0*K1 - I1*K0)

    return psi

end

function _d_psi_dR_gen_E(R::Float64, G::Float64, M::Float64, a::Float64)

    y = R/(2*a)
    
    I0 = besseli0(y)
    K0 = besselk0(y)
    I1 = besseli1(y)
    K1 = besselk1(y)

    # dI0/dy = I1
    # dI1/dy = I0 - 1/y I1
    # dK0/dy = -K1
    # dK1/dy = -K0 - 1/y K1

    dpsidy = -G*M/a * ( 2*(I1*K1 - I0*K0) + 1/y*(I1*K0-I0*K1))

    return dpsidy/(2*a)

end

function _d2_psi_dR2_gen_E(R::Float64, G::Float64, M::Float64, a::Float64)

    y = R/(2*a)
    
    I0 = besseli0(y)
    K0 = besselk0(y)
    I1 = besseli1(y)
    K1 = besselk1(y)

    # dI0/dy = I1
    # dI1/dy = I0 - 1/y I1
    # dK0/dy = -K1
    # dK1/dy = -K0 - 1/y K1

    d2psidy2 = -G*M/a * (  (6*I0*K1 - 2*I1*K0) + 1/y * (2*I0*K0 - 6*I1*K1) + 1/y^2*(2*I0*K1 - 2*I1*K0) )

    return d2psidy2/(2*a)^2

end

function _d3_psi_dR3_gen_E(R::Float64, G::Float64, M::Float64, a::Float64)

    y = R/(2*a)
    
    I0 = besseli0(y)
    K0 = besselk0(y)
    I1 = besseli1(y)
    K1 = besselk1(y)

    # dI0/dy = I1
    # dI1/dy = I0 - 1/y I1
    # dK0/dy = -K1
    # dK1/dy = -K0 - 1/y K1

    d3psidy3 = -G*M/a * (  (8*I1*K1 - 8*I1*K1) + 1/y * (10*I1*K0 - 14*I0*K1) + 1/y^2*(22*I1*K1 - 6*I0*K0) + 1/y^3*(6*I1*K0 - 6*I0*K1) )

    return d3psidy3/(2*a)^3

end


########################################################################################################################
# Total system
########################################################################################################################



function _psi0_EP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    psid = _psi_gen_E(R, G, Md, ad)
    psib = _psi_gen_P(R, G, Mb, ab)
    psih = _psi_gen_P(R, G, Mh, ah)

    return psid + psib + psih 

end

function _d_psi0_dR_EP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    dpsid = _d_psi_dR_gen_E(R, G, Md, ad)
    dpsib = _d_psi_dR_gen_P(R, G, Mb, ab)
    dpsih = _d_psi_dR_gen_P(R, G, Mh, ah)

    return dpsid + dpsib + dpsih 

end

function _d2_psi0_dR2_EP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d2psid = _d2_psi_dR2_gen_E(R, G, Md, ad)
    d2psib = _d2_psi_dR2_gen_P(R, G, Mb, ab)
    d2psih = _d2_psi_dR2_gen_P(R, G, Mh, ah)

    return d2psid + d2psib + d2psih 

end

function _d3_psi0_dR3_EP(R::Float64, params::ParametersGas)

    G = params.G
    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d3psid = _d3_psi_dR3_gen_E(R, G, Md, ad)
    d3psib = _d3_psi_dR3_gen_P(R, G, Mb, ab)
    d3psih = _d3_psi_dR3_gen_P(R, G, Mh, ah)

    return d3psid + d3psib + d3psih 

end


function _Sigma0_EP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    Sigmad = _Sigma_gen_E(R, Md, ad)
    Sigmab = _Sigma_gen_P(R, Mb, ab)
    Sigmah = _Sigma_gen_P(R, Mh, ah)

    return Sigmad + Sigmab + Sigmah 

end

function _d_Sigma0_dR_EP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    dSigmad = _d_Sigma_dR_gen_E(R, Md, ad)
    dSigmab = _d_Sigma_dR_gen_P(R, Mb, ab)
    dSigmah = _d_Sigma_dR_gen_P(R, Mh, ah)

    return dSigmad + dSigmab + dSigmah 

end

function _d2_Sigma0_dR2_EP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d2Sigmad = _d2_Sigma_dR2_gen_E(R, Md, ad)
    d2Sigmab = _d2_Sigma_dR2_gen_P(R, Mb, ab)
    d2Sigmah = _d2_Sigma_dR2_gen_P(R, Mh, ah)

    return d2Sigmad + d2Sigmab + d2Sigmah 

end

function _d3_Sigma0_dR_EP(R::Float64, params::ParametersGas)

    ad = params.ad
    ab = params.ab
    ah = params.ah
    Md = params.Md
    Mb = params.Mb
    Mh = params.Mh

    d3Sigmad = _d3_Sigma_dR3_gen_E(R, Md, ad)
    d3Sigmab = _d3_Sigma_dR3_gen_P(R, Mb, ab)
    d3Sigmah = _d3_Sigma_dR3_gen_P(R, Mh, ah)

    return d3Sigmad + d3Sigmab + d3Sigmah 

end