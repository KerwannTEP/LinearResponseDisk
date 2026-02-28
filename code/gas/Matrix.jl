# For gas only

include("Basis.jl")
include("Model.jl")


########################################################################################################################
# Use recursive functions
########################################################################################################################


# R -> xi = (x^2-1)/(x^2+1) with x=R/b ; b : basis parameter
# x^2 = (1+xi)/(1-xi)
# 2 x dx = (1-xi + 1+xi)/(1-xi)^2 dxi = 2/(1-xi)^2 dxi 
# x dx = 1/(1-xi)^2 dxi 
# R dR = b^2/(1-xi)^2 dxi

function _P_pq(p::Int64, q::Int64, m::Int64, omega::T, model::ModelGas, basis::RadialBasis, nbs::Int64=100) where T

    params_basis = basis.params
    b = params_basis.b

    params_model = model.params
    pref_p = params_model.pref_polytrope
    exp_p = params_model.exp_polytrope

    sum = 0.0
    dxi = 2.0/nbs
    for i=1:nbs
        xi = -1.0 + dxi*(i-0.5)
        R = b * sqrt((1.0+xi)/(1.0-xi))

        Sigma0 = model._Sigma0(R, params_model)
        dSigma0dR = model._d_Sigma0_dR(R, params_model)
        d2Sigma0dR2 = model._d2_Sigma0_dR2(R, params_model)

        Uqm = basis._Unl(R, q, m, params_basis)
        Dpm = basis._Dnl(R, p, m, params_basis)
        dDpmdR = basis._d_Dnl_dR(R, p, m, params_basis)
        d2DpmdR2 = basis._d2_Dnl_dR2(R, p, m, params_basis)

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
        xi = -1.0 + dxi*(i-0.5)
        R = b * sqrt((1.0+xi)/(1.0-xi))

        Uqm = basis._Unl(R, q, m, params_basis)
        Upm = basis._Unl(R, p, m, params_basis)
        dUpmdR = basis._d_Unl_dR(R, p, m, params_basis)
        d2UpmdR2 = basis._d2_Unl_dR2(R, p, m, params_basis)

        fR = Upm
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

########################################################################################################################
# Use tabulated functions
########################################################################################################################


function _P_pq_tables(p::Int64, q::Int64, omega::T, model::ModelGas, tables_basis::TableBasis) where T

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = tables_basis.nbxi
    m = tables_basis.m
    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_Unm = tables_basis.tab_Unm
    tab_Dnm = tables_basis.tab_Dnm
    tab_d_Dnm_dR = tables_basis.tab_d_Dnm_dR
    tab_d2_Dnm_dR2 = tables_basis.tab_d2_Dnm_dR2

    params_model = model.params
    pref_p = params_model.pref_polytrope
    exp_p = params_model.exp_polytrope

    sum = 0.0
    dxi = 2.0/nbs
    for i=1:nbs
        xi = tab_xi[i]
        R = tab_R[i]

        Sigma0 = model._Sigma0(R, params_model)
        dSigma0dR = model._d_Sigma0_dR(R, params_model)
        d2Sigma0dR2 = model._d2_Sigma0_dR2(R, params_model)

        Uqm = tab_Unm[q+1, i]
        Dpm = tab_Dnm[p+1, i]
        dDpmdR = tab_d_Dnm_dR[p+1, i]
        d2DpmdR2 = tab_d2_Dnm_dR2[p+1, i]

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


function _L_pq_tables(p::Int64, q::Int64, omega::T, model::ModelGas, tables_basis::TableBasis) where T

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = tables_basis.nbxi
    m = tables_basis.m
    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_Unm = tables_basis.tab_Unm
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2

    sum = 0.0
    dxi = 2.0/nbs
    for i=1:nbs
        xi = tab_xi[i]
        R = tab_R[i]

        Uqm = tab_Unm[q+1, i]
        Upm = tab_Unm[p+1, i]
        dUpmdR = tab_d_Unm_dR[p+1, i]
        d2UpmdR2 = tab_d2_Unm_dR2[p+1, i]

        fR = Upm
        dfdR = dUpmdR
        d2fdR2 = d2UpmdR2

        L = _L(omega, R, fR, dfdR, d2fdR2, m, model)
        sum += 1.0/(1.0-xi)^2 * L * Uqm

    end
    sum *= dxi
    sum *= -2*pi*b^2

    return sum

end

function fill_matrix_P_tables!(matrixP::Array, omega::T, model::ModelGas, tables_basis::TableBasis) where T

    nbasis = size(matrixP)[1] # Number of basis elements : n = 0, 1, ..., nbasis-1

    for p=0:nbasis-1
        for q=0:nbasis-1
            P_pq = _P_pq_tables(p, q, omega, model, tables_basis)
            matrixP[p+1,q+1] = P_pq
        end
    end

    return nothing

end

function fill_matrix_L_tables!(matrixL::Array, omega::T, model::ModelGas, tables_basis::TableBasis) where T

    nbasis = size(matrixL)[1] # Number of basis elements : n = 0, 1, ..., nbasis-1

    for p=0:nbasis-1
        for q=0:nbasis-1
            L_pq = _L_pq_tables(p, q, omega, model, tables_basis)
            matrixL[p+1,q+1] = L_pq
        end
    end

    return nothing

end
