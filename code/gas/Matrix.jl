# For gas only

include("Basis.jl")
include("Model.jl")


# R -> xi = (x^2-1)/(x^2+1) with x=R/b ; b : basis parameter
# x^2 = (1+xi)/(1-xi)
# 2 x dx = (1-xi + 1+xi)/(1-xi)^2 dxi = 2/(1-xi)^2 dxi 
# x dx = 2/(1-xi)^2 dxi 
# R dR = 2*b^2/(1-xi)^2 dxi

function _P_pq(p::Int64, q::Int64, m::Int64, omega::T, model::ModelGas, basis::RadialBasis, nbs::Int64=100) where T

    params_basis = basis.params
    b = params_basis.b

    params_model = model.params
    pref_p = params_model.pref_polytrope
    exp_p = params_model.exp_polytrope

    sum = 0.0
    dxi = 2.0/nbs
    for i=1:nbs
        xi = -1.0 + dx*(i-0.5)
        R = b * sqrt((1.0+xi)/(1.0-xi))

        Sigma0 = model._Sigma0(R)
        dSigma0dR = model._d_Sigma0_dR(R)
        d2Sigma0dR2 = model._d2_Sigma0_dR2(R)

        Uqm = basis._Unl(q, m, R)
        Dpm = basis._Dnl(p, m, R)
        dDpmdR = basis._d_Dnl_dR(p, m, R)
        d2DpmdR2 = basis._d2_Dnl_dR2(p, m, R)

        fR = pref_p*exp_p*Sigma0^(exp_p-2)* Dpm
        dfdR = pref_p*exp_p* ((exp_p-2)*Sigma0^(exp_p-3)*dSigma0dR* Dpm + Sigma0^(exp_p-2)* dDpmdR)
        d2fdR2 = pref_p*exp_p* (((exp_p-2)*(exp_p-3)*Sigma0^(exp_p-4)*dSigma0dR^2 + (exp_p-2)*Sigma0^(exp_p-3)*d2Sigma0dR2)* Dpm + 2*(exp_p-2)*Sigma0^(exp_p-3)*dSigma0dR* dDpmdR + Sigma0^(exp_p-2)* d2DpmdR2)

        L = _L(omega, R, fR, dfdR, d2fdR2, m, model)
        sum += 1.0/(1.0-xi)^2 * L * Uqm

    end
    sum *= dxi
    sum *= -2*pi*b^2

    return sum

end

function _L_pq(p::Int64, q::Int64, m::Int64, omega::T, model::ModelGas, basis::RadialBasis, nbs::Int64=100) where T

    params_basis = basis.params
    b = params_basis.b

    sum = 0.0
    dxi = 2.0/nbs
    for i=1:nbs
        xi = -1.0 + dx*(i-0.5)
        R = b * sqrt((1.0+xi)/(1.0-xi))

        Uqm = basis._Unl(q, m, R)
        dUpmdR = basis._d_Unl_dR(p, m, R)
        d2UpmdR2 = basis._d2_Unl_dR2(p, m, R)

        fR = Uqm
        dfdR = dUpmdR
        d2fdR2 = d2UpmdR2

        L = _L(omega, R, fR, dfdR, d2fdR2, m, model)
        sum += 1.0/(1.0-xi)^2 * L * Uqm

    end
    sum *= dxi
    sum *= -2*pi*b^2

    return sum

end


function fill_matrix_P!(matrixP::Array,  m::Int64, omega::T, model::ModelGas, basis::RadialBasis, nbs::Int64=100) where T

    nbasis = size(matrixP)[1] # Number of basis elements : n = 0, 1, ..., nbasis-1

    for p=0:nbasis-1
        for q=0:nbasis-1
            P_pq = _P_pq(p, q, m, omega, model, basis, nbs)
            matrixP[p+1,q+1] = P_pq
        end
    end

    return nothing

end

function fill_matrix_L!(matrixL::Array,  m::Int64, omega::T, model::ModelGas, basis::RadialBasis, nbs::Int64=100) where T

    nbasis = size(matrixL)[1] # Number of basis elements : n = 0, 1, ..., nbasis-1

    for p=0:nbasis-1
        for q=0:nbasis-1
            L_pq = _L_pq(p, q, m, omega, model, basis, nbs)
            matrixL[p+1,q+1] = L_pq
        end
    end

    return nothing

end

# For a gas-only system : size is (nbasis, nbasis)
# M = P + L