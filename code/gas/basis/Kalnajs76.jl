include("../Basis.jl")

using SpecialFunctions

function _P(s::Int64, l::Int64, n::Int64)

    num = (2*s + l + 2*n + 1/2) * gamma(2*s + l + n + 1/2) * gamma(l + n + 1/2)
    den = gamma(2*s + n + 1) * gamma(l+1)^2 * gamma(n+1)

    return sqrt(num/den)

end

function _S(s::Int64, l::Int64, n::Int64)

    num = (2*s + l + 2*n + 1/2) * gamma(2*s + n + 1.0) * gamma(2*s + l + n + 1/2)
    den = gamma(l + n + 1/2) * gamma(n+1)

    pref = gamma(s+1) / (pi * gamma(2*s+1) * gamma(s+1/2))

    return pref * sqrt(num/den)

end

function pochhammer(a::T, i::Int64) where T

    if (i==0)
        return 1.0
    else
        return gamma(a+i)/gamma(a)
    end

end

function _alpha(s::Int64, l::Int64, n::Int64, i::Int64, j::Int64)

    num = pochhammer(-s,i) * pochhammer(l+1/2,i) * pochhammer(2*s+l+n+1/2,j) * pochhammer(i+l+1/2,j) * pochhammer(-n,j)
    den = pochhammer(l+1,i) * pochhammer(1.0,i) * pochhammer(l+i+1,j) * pochhammer(l+1/2,j) * pochhammer(1.0,j)

    return num/den 

end

function _beta(s::Int64, l::Int64, n::Int64, j::Int64)

    num = pochhammer(2*s+l+n+1/2,j) * pochhammer(k+1,j) * pochhammer(-n,j)
    den = pochhammer(2*s+1,j) * pochhammer(k+1/2,j) * pochhammer(1.0,j)

    return num/den

end

# TODO : precompute the coefficients

function _Unl_K76(R::Float64, n::Float64, l::Float64, params::ParametersBasis)

    s = params.s
    G = params.G
    b = params.b

    x = R/b

    sum = 0.0
    for i=0:s
        for j=0:n
            sum += _alpha(s,l,n,i,j) * x^(2*i+2*j)
        end
    end
    sum *= -sqrt(G/b) * _P(s,l,n) * x^l

    return sum

end

function _d_Unl_dR_K76(R::Float64, n::Float64, l::Float64, params::ParametersBasis)

    s = params.s
    G = params.G
    b = params.b

    x = R/b

    sum = 0.0
    for i=0:s
        for j=0:n
            sum += _alpha(s,l,n,i,j) * (2*i+2*j+l) * x^(2*i+2*j+l-1)
        end
    end
    sum *= -sqrt(G/b) * _P(s,l,n)

    return sum/b

end

function _d2_Unl_dR2_K76(R::Float64, n::Float64, l::Float64, params::ParametersBasis)

    s = params.s
    G = params.G
    b = params.b

    x = R/b

    sum = 0.0
    for i=0:s
        for j=0:n
            sum += _alpha(s,l,n,i,j) * (2*i+2*j+l) * (2*i+2*j+l-1) * x^(2*i+2*j+l-2)
        end
    end
    sum *= -sqrt(G/b) * _P(s,l,n)

    return sum/b^2

end


function _Dnl_K76(R::Float64, n::Float64, l::Float64, params::ParametersBasis)

    s = params.s
    G = params.G
    b = params.b

    x = R/b

    sum = 0.0
    for j=0:n
        sum += _beta(s,l,n,j) * (1.0 - x^2)^j
    end
    sum *= (-1.0)^n/(sqrt(G)*b^(3/2)) * _S(s,l,n) * (1.0 - x^2)^(s-1/2) * x^l
    
    return sum

end

function _d_Dnl_dR_K76(R::Float64, n::Float64, l::Float64, params::ParametersBasis)

    s = params.s
    G = params.G
    b = params.b

    x = R/b

    sum = 0.0
    for j=0:n
        sum += _beta(s,l,n,j) * x^(l-1) * (1.0 - x^2)^(j+s-3/2) * (l - (2*j+2*s+l-1)*x^2)
    end
    sum *= (-1.0)^n/(sqrt(G)*b^(3/2)) * _S(s,l,n)
    
    return sum/b

end

function _d2_Dnl_dR2_K76(R::Float64, n::Float64, l::Float64, params::ParametersBasis)

    s = params.s
    G = params.G
    b = params.b

    x = R/b

    sum = 0.0
    for j=0:n
        sum += _beta(s,l,n,j) * x^(l-2) * (1.0 - x^2)^(j+s-5/2) * (l*(l-1) - (j*(4*l+2)+2*s+2*l*(2*s+l-2)-1)*x^2 + (2*j+2*s+l-2)*(2*j+2*s+l-1)*x^4)
    end
    sum *= (-1.0)^n/(sqrt(G)*b^(3/2)) * _S(s,l,n)
    
    return sum/b^2

end