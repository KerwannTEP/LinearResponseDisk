# Arrays of size nbxi
mutable struct MatrixArrays

    tab_Sigma0::Array{Float64, 1}
    tab_d_Sigma0_dR::Array{Float64, 1}
    tab_d2_Sigma0_dR2::Array{Float64, 1}
    tab_Omega0::Array{Float64, 1}
    tab_d_Omega0_dR::Array{Float64, 1}
    tab_kappa0Sq::Array{Float64, 1}
    tab_d_kappa0Sq_dR::Array{Float64, 1}

    tab_Sigma0_exp_m_2::Array{Float64, 1}
    tab_Sigma0_exp_m_3::Array{Float64, 1}
    tab_Sigma0_exp_m_4::Array{Float64, 1}

end

function MatrixArrays_create(model::ModelGas, tables_basis::TableBasis)

    tab_R = tables_basis.tab_R

    params_gas = model.params
    exp_p = params_gas.exp_polytrope

    tab_Sigma0 = zeros(Float64, nbxi)
    tab_d_Sigma0_dR = zeros(Float64, nbxi)
    tab_d2_Sigma0_dR2 = zeros(Float64, nbxi)
    tab_Omega0 = zeros(Float64, nbxi)
    tab_d_Omega0_dR = zeros(Float64, nbxi)
    tab_kappa0Sq = zeros(Float64, nbxi)
    tab_d_kappa0Sq_dR = zeros(Float64, nbxi)

    tab_Sigma0_exp_m_2 = zeros(Float64, nbxi)
    tab_Sigma0_exp_m_3 = zeros(Float64, nbxi)
    tab_Sigma0_exp_m_4 = zeros(Float64, nbxi)

    tab_Sigma0 .= model._Sigma0.(tab_R, Ref(params_gas))
    tab_d_Sigma0_dR .= model._d_Sigma0_dR.(tab_R, Ref(params_gas))
    tab_d2_Sigma0_dR2 .= model._d2_Sigma0_dR2.(tab_R, Ref(params_gas))

    tab_Sigma0_exp_m_2 = tab_Sigma0 .^ (exp_p-2)
    tab_Sigma0_exp_m_3 = tab_Sigma0_exp_m_2 ./ tab_Sigma0
    tab_Sigma0_exp_m_4 = tab_Sigma0_exp_m_3 ./ tab_Sigma0

    tab_Omega0 .= sqrt.(_Omega0Sq.(tab_R, Ref(model)))
    tab_d_Omega0_dR .= _d_Omega0Sq_dR.(tab_R, Ref(model)) ./ (2.0 .* tab_Omega0)
    tab_kappa0Sq .= _kappa0Sq.(tab_R, Ref(model))
    tab_d_kappa0Sq_dR .= _d_kappa0Sq_dR.(tab_R, Ref(model))

    matrix_arrays = MatrixArrays(tab_Sigma0, tab_d_Sigma0_dR, tab_d2_Sigma0_dR2, 
                                 tab_Omega0, tab_d_Omega0_dR, tab_kappa0Sq, tab_d_kappa0Sq_dR,
                                 tab_Sigma0_exp_m_2, tab_Sigma0_exp_m_3, tab_Sigma0_exp_m_4)

    return matrix_arrays
end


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


# matrix P : (nbomega, nbasis, nbasis)
# Assume matrixP = 0 at the start
function fill_matrix_P_at_pq!(matrixP::Array{ComplexF64, 2}, p::Int64, q::Int64, omega::ComplexF64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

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

    tab_Sigma0 = matrix_arrays.tab_Sigma0
    tab_d_Sigma0_dR = matrix_arrays.tab_d_Sigma0_dR
    tab_d2_Sigma0_dR2 = matrix_arrays.tab_d2_Sigma0_dR2
    tab_Omega0 = matrix_arrays.tab_Omega0
    tab_d_Omega0_dR = matrix_arrays.tab_d_Omega0_dR
    tab_kappa0Sq = matrix_arrays.tab_kappa0Sq
    tab_d_kappa0Sq_dR = matrix_arrays.tab_d_kappa0Sq_dR

    tab_Sigma0_exp_m_2 = matrix_arrays.tab_Sigma0_exp_m_2
    tab_Sigma0_exp_m_3 = matrix_arrays.tab_Sigma0_exp_m_3
    tab_Sigma0_exp_m_4 = matrix_arrays.tab_Sigma0_exp_m_4

    dxi = 2.0/nbs
    for i=1:nbs
        xi = tab_xi[i]
        R = tab_R[i]

        Sigma0 = tab_Sigma0[i]
        dSigma0dR = tab_d_Sigma0_dR[i]
        d2Sigma0dR2 = tab_d2_Sigma0_dR2[i]

        Uqm = tab_Unm[q+1, i]
        Dpm = tab_Dnm[p+1, i]
        dDpmdR = tab_d_Dnm_dR[p+1, i]
        d2DpmdR2 = tab_d2_Dnm_dR2[p+1, i]

        Sigma_exp_m_2 = tab_Sigma0_exp_m_2[i] #Sigma0^(exp_p-2)
        Sigma_exp_m_3 = tab_Sigma0_exp_m_3[i] #Sigma_exp_m_2/Sigma0
        Sigma_exp_m_4 = tab_Sigma0_exp_m_4[i] #Sigma_exp_m_3/Sigma0

        fR = pref_p*exp_p * Sigma_exp_m_2 * Dpm
        dfdR = pref_p*exp_p* ((exp_p-2.0)*Sigma_exp_m_3*dSigma0dR* Dpm + Sigma_exp_m_2* dDpmdR)
        d2fdR2 = pref_p*exp_p* (((exp_p-2.0)*(exp_p-3)*Sigma_exp_m_4*dSigma0dR^2 + (exp_p-2)*Sigma_exp_m_3*d2Sigma0dR2)* Dpm + 2*(exp_p-2)*Sigma_exp_m_3*dSigma0dR* dDpmdR + Sigma_exp_m_2* d2DpmdR2)

        # Compute L(f)(xi, omega)

        Omega0 = tab_Omega0[i]
        dOmega0dR = tab_d_Omega0_dR[i]
        kappa0Sq = tab_kappa0Sq[i]
        dkappa0SqdR = tab_d_kappa0Sq_dR[i]

        mOmega0 = m * Omega0

        tomega = omega - mOmega0
        Delta = tomega * tomega - kappa0Sq
        dDeltadR = 2.0 * tomega * (-m * dOmega0dR) - dkappa0SqdR

        pref2 = -Sigma0 / Delta
        pref1 = (-1.0/R) * ( (Sigma0 + R * dSigma0dR) * Delta - (R * Sigma0) * dDeltadR) / (Delta * Delta)
        pref0 = (m^2) * Sigma0 / (R^2 * Delta) + (2.0*m) / (R * tomega) * ( (dSigma0dR * Omega0 + Sigma0 * dOmega0dR) * Delta - (Sigma0 * Omega0) * dDeltadR) / (Delta * Delta)

        L = pref2 * d2fdR2 + pref1 * dfdR + pref0 * fR

        matrixP[p+1, q+1] += (-2*pi*b^2) * dxi/(1.0-xi)^2 * L * Uqm

    end

    return nothing

end


function fill_matrix_L_at_pq!(matrixL::Array{ComplexF64, 2}, p::Int64, q::Int64, omega::ComplexF64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = tables_basis.nbxi
    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_Unm = tables_basis.tab_Unm
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2

    tab_Sigma0 = matrix_arrays.tab_Sigma0
    tab_d_Sigma0_dR = matrix_arrays.tab_d_Sigma0_dR
    tab_Omega0 = matrix_arrays.tab_Omega0
    tab_d_Omega0_dR = matrix_arrays.tab_d_Omega0_dR
    tab_kappa0Sq = matrix_arrays.tab_kappa0Sq
    tab_d_kappa0Sq_dR = matrix_arrays.tab_d_kappa0Sq_dR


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

        # Compute L(f)(xi, omega)

        Sigma0 = tab_Sigma0[i]
        dSigma0dR = tab_d_Sigma0_dR[i]

        Omega0 = tab_Omega0[i]
        dOmega0dR = tab_d_Omega0_dR[i]
        kappa0Sq = tab_kappa0Sq[i]
        dkappa0SqdR = tab_d_kappa0Sq_dR[i]

        mOmega0 = m*Omega0 

        tomega = omega - mOmega0
        Delta = tomega * tomega - kappa0Sq
        dDeltadR = 2.0 * tomega * (-m * dOmega0dR) - dkappa0SqdR

        pref2 = -Sigma0 / Delta
        pref1 = (-1.0/R) * ( (Sigma0 + R * dSigma0dR) * Delta - (R * Sigma0) * dDeltadR) / (Delta * Delta)
        pref0 = (m^2) * Sigma0 / (R^2 * Delta) + (2.0*m) / (R * tomega) * ( (dSigma0dR * Omega0 + Sigma0 * dOmega0dR) * Delta - (Sigma0 * Omega0) * dDeltadR) / (Delta * Delta)

        L = pref2 * d2fdR2 + pref1 * dfdR + pref0 * fR

        matrixL[p+1, q+1] += (-2*pi*b^2) * dxi/(1.0-xi)^2 * L * Uqm

    end

    return nothing


end


function fill_matrix_P_opti!(matrixP::Array{ComplexF64, 2}, omega::ComplexF64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays) #where T

    npq = (nbasis) * (nbasis)

    for pq=0:npq-1
        p = div(pq, nbasis)
        q = pq - p*nbasis

        fill_matrix_P_at_pq!(matrixP, p, q, omega, model, tables_basis, matrix_arrays)
    end

    return nothing

end


function fill_matrix_L_opti!(matrixL::Array{ComplexF64, 2}, omega::ComplexF64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays) #where T

    npq = (nbasis) * (nbasis)

    # Threads.@threads :static for pq=0:npq-1
    for pq=0:npq-1
        p = div(pq, nbasis)
        q = pq - p*nbasis

        fill_matrix_L_at_pq!(matrixL, p, q, omega, model, tables_basis, matrix_arrays)

    end

    return nothing

end



########################################################################################################################
# Use tabulated functions
# Over a grid of tab_omega
########################################################################################################################

# matrix P : (nbomega, nbasis, nbasis)
# Assume matrixP = 0 at the start
function fill_matrix_P_at_pq!(matrixP::Array{ComplexF64, 3}, p::Int64, q::Int64, tab_omega::Vector{ComplexF64}, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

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

    tab_Sigma0 = matrix_arrays.tab_Sigma0
    tab_d_Sigma0_dR = matrix_arrays.tab_d_Sigma0_dR
    tab_d2_Sigma0_dR2 = matrix_arrays.tab_d2_Sigma0_dR2
    tab_Omega0 = matrix_arrays.tab_Omega0
    tab_d_Omega0_dR = matrix_arrays.tab_d_Omega0_dR
    tab_kappa0Sq = matrix_arrays.tab_kappa0Sq
    tab_d_kappa0Sq_dR = matrix_arrays.tab_d_kappa0Sq_dR

    tab_Sigma0_exp_m_2 = matrix_arrays.tab_Sigma0_exp_m_2
    tab_Sigma0_exp_m_3 = matrix_arrays.tab_Sigma0_exp_m_3
    tab_Sigma0_exp_m_4 = matrix_arrays.tab_Sigma0_exp_m_4

    nbomega = length(tab_omega)
    tomega = zeros(ComplexF64, nbomega)
    Delta = zeros(ComplexF64, nbomega)
    dDeltadR = zeros(ComplexF64, nbomega)

    pref0 = zeros(ComplexF64, nbomega)
    pref1 = zeros(ComplexF64, nbomega)
    pref2 = zeros(ComplexF64, nbomega)

    L = zeros(ComplexF64, nbomega)

    dxi = 2.0/nbs
    for i=1:nbs
        xi = tab_xi[i]
        R = tab_R[i]

        Sigma0 = tab_Sigma0[i]
        dSigma0dR = tab_d_Sigma0_dR[i]
        d2Sigma0dR2 = tab_d2_Sigma0_dR2[i]

        Uqm = tab_Unm[q+1, i]
        Dpm = tab_Dnm[p+1, i]
        dDpmdR = tab_d_Dnm_dR[p+1, i]
        d2DpmdR2 = tab_d2_Dnm_dR2[p+1, i]

        Sigma_exp_m_2 = tab_Sigma0_exp_m_2[i] #Sigma0^(exp_p-2)
        Sigma_exp_m_3 = tab_Sigma0_exp_m_3[i] #Sigma_exp_m_2/Sigma0
        Sigma_exp_m_4 = tab_Sigma0_exp_m_4[i] #Sigma_exp_m_3/Sigma0

        fR = pref_p*exp_p * Sigma_exp_m_2 * Dpm
        dfdR = pref_p*exp_p* ((exp_p-2.0)*Sigma_exp_m_3*dSigma0dR* Dpm + Sigma_exp_m_2* dDpmdR)
        d2fdR2 = pref_p*exp_p* (((exp_p-2.0)*(exp_p-3)*Sigma_exp_m_4*dSigma0dR^2 + (exp_p-2)*Sigma_exp_m_3*d2Sigma0dR2)* Dpm + 2*(exp_p-2)*Sigma_exp_m_3*dSigma0dR* dDpmdR + Sigma_exp_m_2* d2DpmdR2)

        # Compute L(f)(xi, omega)

        Omega0 = tab_Omega0[i]
        dOmega0dR = tab_d_Omega0_dR[i]
        kappa0Sq = tab_kappa0Sq[i]
        dkappa0SqdR = tab_d_kappa0Sq_dR[i]

        mOmega0 = m * Omega0

        tomega .= tab_omega .- mOmega0
        Delta .= tomega .* tomega .- kappa0Sq
        dDeltadR .= 2.0 .* tomega .* (-m .* dOmega0dR) .- dkappa0SqdR

        pref2 .= -Sigma0 ./ Delta
        pref1 .= (-1.0/R) .* ( (Sigma0 .+ R .* dSigma0dR) .* Delta .- (R .* Sigma0) .* dDeltadR) ./ (Delta .* Delta)
        pref0 .= (m^2) .* Sigma0 ./ (R^2 .* Delta) .+ (2.0*m) ./ (R .* tomega) .* ( (dSigma0dR .* Omega0 .+ Sigma0 .* dOmega0dR) .* Delta .- (Sigma0 .* Omega0) .* dDeltadR) ./ (Delta .* Delta)

        L .= pref2 .* d2fdR2 .+ pref1 .* dfdR .+ pref0 .* fR

        matrixP[:, p+1, q+1] .+= (-2*pi*b^2) .* dxi/(1.0-xi)^2 .* L .* Uqm

    end

    return nothing

end


function fill_matrix_L_at_pq!(matrixL::Array{ComplexF64, 3}, p::Int64, q::Int64, tab_omega::Vector{ComplexF64}, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = tables_basis.nbxi
    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_Unm = tables_basis.tab_Unm
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2

    tab_Sigma0 = matrix_arrays.tab_Sigma0
    tab_d_Sigma0_dR = matrix_arrays.tab_d_Sigma0_dR
    tab_Omega0 = matrix_arrays.tab_Omega0
    tab_d_Omega0_dR = matrix_arrays.tab_d_Omega0_dR
    tab_kappa0Sq = matrix_arrays.tab_kappa0Sq
    tab_d_kappa0Sq_dR = matrix_arrays.tab_d_kappa0Sq_dR

    nbomega = length(tab_omega)
    tomega = zeros(ComplexF64, nbomega)
    Delta = zeros(ComplexF64, nbomega)
    dDeltadR = zeros(ComplexF64, nbomega)

    pref0 = zeros(ComplexF64, nbomega)
    pref1 = zeros(ComplexF64, nbomega)
    pref2 = zeros(ComplexF64, nbomega)

    L = zeros(ComplexF64, nbomega)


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

        # Compute L(f)(xi, omega)

        Sigma0 = tab_Sigma0[i]
        dSigma0dR = tab_d_Sigma0_dR[i]

        Omega0 = tab_Omega0[i]
        dOmega0dR = tab_d_Omega0_dR[i]
        kappa0Sq = tab_kappa0Sq[i]
        dkappa0SqdR = tab_d_kappa0Sq_dR[i]

        mOmega0 = m*Omega0 

        tomega .= tab_omega .- mOmega0
        Delta .= tomega .* tomega .- kappa0Sq
        dDeltadR .= 2.0 .* tomega .* (-m .* dOmega0dR) .- dkappa0SqdR

        pref2 .= -Sigma0 ./ Delta
        pref1 .= (-1.0/R) .* ( (Sigma0 .+ R .* dSigma0dR) .* Delta .- (R .* Sigma0) .* dDeltadR) ./ (Delta .* Delta)
        pref0 .= (m^2) .* Sigma0 ./ (R^2 .* Delta) .+ (2.0*m) ./ (R .* tomega) .* ( (dSigma0dR .* Omega0 .+ Sigma0 .* dOmega0dR) .* Delta .- (Sigma0 .* Omega0) .* dDeltadR) ./ (Delta .* Delta)

        L .= pref2 .* d2fdR2 .+ pref1 .* dfdR .+ pref0 .* fR

        matrixL[:, p+1, q+1] .+= (-2*pi*b^2) .* dxi/(1.0-xi)^2 .* L .* Uqm

    end

    return nothing


end


function fill_matrix_P_opti!(matrixP::Array{ComplexF64, 3}, tab_omega::Vector{ComplexF64}, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays) #where T

    npq = (nbasis) * (nbasis)

    for pq=0:npq-1
        p = div(pq, nbasis)
        q = pq - p*nbasis

        fill_matrix_P_at_pq!(matrixP, p, q, tab_omega, model, tables_basis, matrix_arrays)
    end

    return nothing

end


function fill_matrix_L_opti!(matrixL::Array{ComplexF64, 3}, tab_omega::Vector{ComplexF64}, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays) #where T

    npq = (nbasis) * (nbasis)

    # Threads.@threads :static for pq=0:npq-1
    for pq=0:npq-1
        p = div(pq, nbasis)
        q = pq - p*nbasis

        fill_matrix_L_at_pq!(matrixL, p, q, tab_omega, model, tables_basis, matrix_arrays)

    end

    return nothing

end
