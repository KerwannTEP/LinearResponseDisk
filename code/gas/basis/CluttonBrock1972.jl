# psi_nm(R, theta) = -r^m e^(i m theta) phi_nm(R)
# sigma_nm(R, theta) = 1/(2pi) r^m e^(i m theta) mu_nm(R)

# mu_nm(R) = phi_{n,m+1}(R) - phi_{n-2,m+1}(R) for n >= 2
# mu_nm(R) = phi_{n,m+1}(R) for n<2

# phi_00(R) = 1/(1+R^2)^(1/2)
# phi_{0,m}(R) = (2m-1)/(1+R^2) phi_{0,m-1}(R)
# phi_{1,m}(R) = (2m+1)(R^2-1)/(R^2+1) phi_{0,m}(R)

# phi_{nm}(R) = (2 + (2m-1)/n) (R^2-1)/(R^2+1) phi_{n-1,m}(R) - (1 + (2m-1)/n) phi_{n-2,m}(R)

# For n>=2
# dphi_{nm}/dR = -R (phi_{n,m+1}(R) - 2 phi_{n-1,m+1}(R) + phi_{n-2,m+1}(R))

# For n=0,1
# dphi_{0,m}/dR = -R phi_0^{m+1}
# dphi_{1,m}/dR = -R (phi_{1,m+1}(R) - phi_{0,m+1}(R))

# I_{nm} = (n+2m)(n+2m-1)...(n+1)/2^(2m+1)
# int dR R dtheta sigma_{n'm'} psi_{nm} = - I_{nm} delta_{nn'} delta_{mm'}


# Include R -> R/b 
# phi(R) -> 1/b phi(R/b)
# mu(R) -> 1/b^2 sigma(R/b)
# I -> 1/b I

# 1/b^2 psi = G rho

# phi : sqrt(G/b)
# sigma : 1/(sqrt(G) b^{3/2})

using Bessels

include("../Basis.jl")

function _phi_CB72(x::Float64, n::Int64, m::int64)

    if (n==0)
        if (m==0)
            return 1.0 / sqrt(1 + x^2)
        else
            return (2*m-1)/(1 + x^2) * _phi_CB72(x, 0, m-1)
        end
    elseif (n==1)
        return (2*m+1)*(x^2-1)/(x^2+1) * _phi_CB72(x, 0, m)
    else
        return (2 + (2*m-1)/n) * (x^2-1)/(x^2+1)*_phi_CB72(x,n-1,m) - (1 + (2*m-1)/n)*_phi_CB72(x,n-2,m)
    end
    
end

function _mu_CB72(x::Float64, n::Int64, m::int64)

    if (n >= 2)
        return _phi_CB72(x,n,m+1)
    else
        return _phi_CB72(x,n,m+1) - _phi_CB72(x,n-2,m+1)
    end

end

function _d_phi_dx_CB72(x::Float64, n::Int64, m::int64)

    if (n==0)
        return -x*_phi_CB72(x,0,m+1)
    elseif (n==1)
        return -x*(_phi_CB72(x,1,m+1) - _phi_CB72(x,0,m+1))
    else
        return -x*(_phi_CB72(x,n,m+1) - 2*_phi_CB72(x,n-1,m+1) + _phi_CB72(x,n-2,m+1))
    end

end

function _d_mu_dx_CB72(x::Float64, n::Int64, m::int64)

    if (n >= 2)
        return _d_phi_dx_CB72(x,n,m+1)
    else
        return _d_phi_dx_CB72(x,n,m+1) - _d_phi_dx_CB72(x,n-2,m+1)
    end

end

function _d2_phi_dx2_CB72(x::Float64, n::Int64, m::int64)

    if (n==0)
        return -_phi_CB72(x,0,m+1) -x*_d_phi_dx_CB72(x,0,m+1)
    elseif (n==1)
        return -(_phi_CB72(x,1,m+1) - _phi_CB72(x,0,m+1)) -x*(_d_phi_dx_CB72(x,1,m+1) - _d_phi_dx_CB72(x,0,m+1))
    else
        return -(_phi_CB72(x,n,m+1) - 2*_phi_CB72(x,n-1,m+1) + _phi_CB72(x,n-2,m+1)) -x*(_d_phi_dx_CB72(x,n,m+1) - 2*_d_phi_dx_CB72(x,n-1,m+1) + _d_phi_dx_CB72(x,n-2,m+1))
    end

end

function _d2_mu_dx2_CB72(x::Float64, n::Int64, m::int64)

    if (n >= 2)
        return _d2_phi_dx2_CB72(x,n,m+1)
    else
        return _d2_phi_dx2_CB72(x,n,m+1) - _d2_phi_dx2_CB72(x,n-2,m+1)
    end

end

function _I_norm_CB72(n::Int64, m::Int64)

    prod = 0.5
    for k=1:2*m 
        prod *= (n+k)/2
    end

    return prod

end


function _Unl_CB72(R::Float64, n::Int64, l::Int64, params::ParametersBasis)

    G = params.G 
    b = params.b

    x = R/b 
    I_nl = _I_norm_CB72(n, l)
    phi_nl = _phi_CB72(x, n, l) / sqrt(I_nl)
    
    Unl = - sqrt(G/b) * x^m * phi_nl

    return Unl

end

function _d_Unl_dR_CB72(R::Float64, n::Int64, l::Int64, params::ParametersBasis)

    G = params.G 
    b = params.b

    x = R/b 
    I_nl = _I_norm_CB72(n, l)
    phi_nl = _phi_CB72(x, n, l) / sqrt(I_nl)
    dphidx_nl = _d_phi_dx_CB72(x, n, l) / sqrt(I_nl)
    
    if (m == 0)
        dUnldx = - sqrt(G/b) * dphidx_nl
    else
        dUnldx = - sqrt(G/b) * (m*x^(m-1) * phi_nl + x^m * dphidx_nl)
    end

    return dUnldx / b

end

function _d2_Unl_dR2_CB72(R::Float64, n::Int64, l::Int64, params::ParametersBasis)

    G = params.G 
    b = params.b

    x = R/b 
    I_nl = _I_norm_CB72(n, l)
    phi_nl = _phi_CB72(x, n, l) / sqrt(I_nl)
    dphidx_nl = _d_phi_dx_CB72(x, n, l) / sqrt(I_nl)
    d2phidx2_nl = _d2_phi_dx2_CB72(x, n, l) / sqrt(I_nl)
    
    if (m == 0)
        d2Unldx2 = - sqrt(G/b) * d2phidx2_nl
    elseif (m == 1)
        d2Unldx2 = - sqrt(G/b) * (dphidx_nl + dphidx_nl + x * d2phidx2_nl)
    else
        d2Unldx2 = - sqrt(G/b) * (m*(m-1)*x^(m-2) * phi_nl + 2*m*x^(m-1) * dphidx_nl + x^m * d2phidx2_nl)
    end

    return d2Unldx2 / b^2

end

function _Dnl_CB72(R::Float64, n::Int64, l::Int64, params::ParametersBasis)

    G = params.G 
    b = params.b

    x = R/b 
    I_nl = _I_norm_CB72(n, l)
    mu_nl = _mu_CB72(x, n, l) / sqrt(I_nl)
    
    Dnl = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * x^m * mu_nl

    return Dnl

end

function _d_Dnl_dR_CB72(R::Float64, n::Int64, l::Int64, params::ParametersBasis)

    G = params.G 
    b = params.b

    x = R/b 
    I_nl = _I_norm_CB72(n, l)
    mu_nl = _mu_CB72(x, n, l) / sqrt(I_nl)
    dmudx_nl = _d_mu_dx_CB72(x, n, l) / sqrt(I_nl)

    if (m == 0)
        dDnldx = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * dmudx_nl
    else
        dDnldx = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (m*x^(m-1) * mu_nl + x^m * dmudx_nl)
    end

    return dDnldx / b

end

function _d2_Dnl_dR2_CB72(R::Float64, n::Int64, l::Int64, params::ParametersBasis)

    G = params.G 
    b = params.b

    x = R/b 
    I_nl = _I_norm_CB72(n, l)
    mu_nl = _mu_CB72(x, n, l) / sqrt(I_nl)
    dmudx_nl = _d_mu_dx_CB72(x, n, l) / sqrt(I_nl)
    d2mudx2_nl = _d2_mu_dx2_CB72(x, n, l) / sqrt(I_nl)

    if (m == 0)
        d2Dnldx2 =  1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * d2mudx2_nl
    elseif (m == 1)
        d2Dnldx2 =  1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (dmudx_nl + dmudx_nl + x * d2mudx2_nl)
    else
        d2Dnldx2 =  1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (m*(m-1)*x^(m-2) * mu_nl + 2*m*x^(m-1) * dmudx_nl + x^m * d2mudx2_nl)
    end

    return d2Dnldx2 / b^2

end
