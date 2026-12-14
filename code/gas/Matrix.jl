# Index convention (Appendix A.1):
#   P[p,q] = -2pi \int R dR  L_g[ gamma*Gamma*Sigma0^(Gamma-2) * D_q ] * U_p
#   L[p,q] = -2pi \int R dR  L_g[ U_q ] * U_p
# so that a_p = sum_q (P[p,q] + L[p,q]) a_q.
# In the element-wise routines, L_g acts on the q-th basis function (D_q or U_q)
# and U_p projects; the result is stored at [p+1, q+1].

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
# Use tabulated functions
# For an array of omega
########################################################################################################################


# matrix P : (nbomega, nbasis, nbasis)
# Assume matrixP = 0 at the start
function fill_matrix_P_L_at_pq!(matrixP::Array{ComplexF64, 3}, matrixL::Array{ComplexF64, 3}, p::Int64, q::Int64, tab_omega::Vector{ComplexF64}, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = tables_basis.nbxi
    m = tables_basis.m
    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_w = tables_basis.tab_w

    tab_Unm = tables_basis.tab_Unm
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2
    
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


    # Preallocate those in matrix_arrays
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
        w = tab_w[i]

        Sigma0 = tab_Sigma0[i]
        dSigma0dR = tab_d_Sigma0_dR[i]
        d2Sigma0dR2 = tab_d2_Sigma0_dR2[i]

        Upm = tab_Unm[p+1, i]
        Dqm = tab_Dnm[q+1, i]
        dDqmdR = tab_d_Dnm_dR[q+1, i]
        d2DqmdR2 = tab_d2_Dnm_dR2[q+1, i]

        Uqm = tab_Unm[q+1, i]
        dUqmdR = tab_d_Unm_dR[q+1, i]
        d2UqmdR2 = tab_d2_Unm_dR2[q+1, i]

        Sigma_exp_m_2 = tab_Sigma0_exp_m_2[i] #Sigma0^(exp_p-2)
        Sigma_exp_m_3 = tab_Sigma0_exp_m_3[i] #Sigma_exp_m_2/Sigma0
        Sigma_exp_m_4 = tab_Sigma0_exp_m_4[i] #Sigma_exp_m_3/Sigma0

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

        # Matrix P
        fR = pref_p*exp_p * Sigma_exp_m_2 * Dqm
        dfdR = pref_p*exp_p* ((exp_p-2.0)*Sigma_exp_m_3*dSigma0dR* Dqm + Sigma_exp_m_2* dDqmdR)
        d2fdR2 = pref_p*exp_p* (((exp_p-2.0)*(exp_p-3)*Sigma_exp_m_4*dSigma0dR^2 + (exp_p-2)*Sigma_exp_m_3*d2Sigma0dR2)* Dqm + 2*(exp_p-2)*Sigma_exp_m_3*dSigma0dR* dDqmdR + Sigma_exp_m_2* d2DqmdR2)
        L .= pref2 .* d2fdR2 .+ pref1 .* dfdR .+ pref0 .* fR
        matrixP[:, p+1, q+1] .+= w .* (-2*pi*b^2) .* 1.0/(1.0-xi)^2 .* L .* Upm

        # Matrix L
        fR = Uqm
        dfdR = dUqmdR
        d2fdR2 = d2UqmdR2
        L .= pref2 .* d2fdR2 .+ pref1 .* dfdR .+ pref0 .* fR
        matrixL[:, p+1, q+1] .+=  w .* (-2*pi*b^2) .* 1.0/(1.0-xi)^2 .* L .* Upm

    end

    return nothing

end



function fill_matrix_P_L!(matrixP::Array{ComplexF64, 3}, matrixL::Array{ComplexF64, 3}, tab_omega::Vector{ComplexF64}, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays) #where T

    npq = (nbasis) * (nbasis)

    Threads.@threads :static for pq=0:npq-1
        p = div(pq, nbasis)
        q = pq - p*nbasis

        fill_matrix_P_L_at_pq!(matrixP, matrixL, p, q, tab_omega, model, tables_basis, matrix_arrays)
    end

    return nothing

end



########################################################################################################################
# Use tabulated functions
# For a single omega
########################################################################################################################


# matrix P : (nbasis, nbasis)
# Assume matrixP = 0 at the start
function fill_matrix_P_L_at_pq!(matrixP::Array{ComplexF64, 2}, matrixL::Array{ComplexF64, 2}, p::Int64, q::Int64, omega::ComplexF64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = tables_basis.nbxi
    m = tables_basis.m
    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_w = tables_basis.tab_w

    tab_Unm = tables_basis.tab_Unm
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2
    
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
        w = tab_w[i]

        Sigma0 = tab_Sigma0[i]
        dSigma0dR = tab_d_Sigma0_dR[i]
        d2Sigma0dR2 = tab_d2_Sigma0_dR2[i]

        Upm = tab_Unm[p+1, i]
        Dqm = tab_Dnm[q+1, i]
        dDqmdR = tab_d_Dnm_dR[q+1, i]
        d2DqmdR2 = tab_d2_Dnm_dR2[q+1, i]

        Uqm = tab_Unm[q+1, i]
        dUqmdR = tab_d_Unm_dR[q+1, i]
        d2UqmdR2 = tab_d2_Unm_dR2[q+1, i]

        Sigma_exp_m_2 = tab_Sigma0_exp_m_2[i] #Sigma0^(exp_p-2)
        Sigma_exp_m_3 = tab_Sigma0_exp_m_3[i] #Sigma_exp_m_2/Sigma0
        Sigma_exp_m_4 = tab_Sigma0_exp_m_4[i] #Sigma_exp_m_3/Sigma0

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
        pref1 = (-1.0/R) * ( (Sigma0 + R * dSigma0dR) * Delta - (R .* Sigma0) * dDeltadR) / (Delta * Delta)
        pref0 = (m^2) * Sigma0 / (R^2 * Delta) + (2.0*m) / (R * tomega) * ( (dSigma0dR * Omega0 + Sigma0 * dOmega0dR) * Delta - (Sigma0 * Omega0) * dDeltadR) / (Delta * Delta)

        # Matrix P
        fR = pref_p*exp_p * Sigma_exp_m_2 * Dqm
        dfdR = pref_p*exp_p* ((exp_p-2.0)*Sigma_exp_m_3*dSigma0dR* Dqm + Sigma_exp_m_2* dDqmdR)
        d2fdR2 = pref_p*exp_p* (((exp_p-2.0)*(exp_p-3)*Sigma_exp_m_4*dSigma0dR^2 + (exp_p-2)*Sigma_exp_m_3*d2Sigma0dR2)* Dqm + 2*(exp_p-2)*Sigma_exp_m_3*dSigma0dR* dDqmdR + Sigma_exp_m_2* d2DqmdR2)
        L = pref2 * d2fdR2 + pref1 * dfdR + pref0 * fR
        matrixP[p+1, q+1] += w * (-2*pi*b^2) * 1.0/(1.0-xi)^2 * L * Upm

        # Matrix L
        fR = Uqm
        dfdR = dUqmdR
        d2fdR2 = d2UqmdR2
        L = pref2 * d2fdR2 + pref1 * dfdR + pref0 * fR
        matrixL[p+1, q+1] += w * (-2*pi*b^2) * 1.0/(1.0-xi)^2 * L * Upm

    end

    return nothing

end



function fill_matrix_P_L!(matrixP::Array{ComplexF64, 2}, matrixL::Array{ComplexF64, 2}, omega::ComplexF64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays, parallel::Bool=false) #where T

    npq = (nbasis) * (nbasis)

    if (parallel)
        Threads.@threads for pq=0:npq-1
            p = div(pq, nbasis)
            q = pq - p*nbasis

            fill_matrix_P_L_at_pq!(matrixP, matrixL, p, q, omega, model, tables_basis, matrix_arrays)
        end
    else
        for pq=0:npq-1
            p = div(pq, nbasis)
            q = pq - p*nbasis

            fill_matrix_P_L_at_pq!(matrixP, matrixL, p, q, omega, model, tables_basis, matrix_arrays)
        end
    end

    return nothing

end



########################################################################################################################
# Use tabulated functions
# For a single omega
# Optimize
########################################################################################################################


using LinearAlgebra

function fill_matrix_P_L_opti!(
    matrixP::Matrix{ComplexF64},
    matrixL::Matrix{ComplexF64},
    omega::ComplexF64,
    model::ModelGas,
    tables_basis::TableBasis,
    matrix_arrays::MatrixArrays
)

    params_basis = tables_basis.params
    b = params_basis.b

    nbs    = nbxi


    tab_xi = tables_basis.tab_xi
    tab_R  = tables_basis.tab_R
    tab_w = tables_basis.tab_w

    U      = tables_basis.tab_Unm
    dU     = tables_basis.tab_d_Unm_dR
    d2U    = tables_basis.tab_d2_Unm_dR2

    D      = tables_basis.tab_Dnm
    dD     = tables_basis.tab_d_Dnm_dR
    d2D    = tables_basis.tab_d2_Dnm_dR2

    params_model = model.params
    pref_p = params_model.pref_polytrope
    exp_p  = params_model.exp_polytrope

    tab_Sigma0          = matrix_arrays.tab_Sigma0
    tab_dSigma0dR       = matrix_arrays.tab_d_Sigma0_dR
    tab_d2Sigma0dR2     = matrix_arrays.tab_d2_Sigma0_dR2
    tab_Omega0          = matrix_arrays.tab_Omega0
    tab_dOmega0dR       = matrix_arrays.tab_d_Omega0_dR
    tab_kappa0Sq        = matrix_arrays.tab_kappa0Sq
    tab_dkappa0SqdR     = matrix_arrays.tab_d_kappa0Sq_dR

    tab_Sigma_exp_m_2 = matrix_arrays.tab_Sigma0_exp_m_2
    tab_Sigma_exp_m_3 = matrix_arrays.tab_Sigma0_exp_m_3
    tab_Sigma_exp_m_4 = matrix_arrays.tab_Sigma0_exp_m_4

    dxi = 2.0/nbs

    # operator result matrices
    LU = Matrix{ComplexF64}(undef, nbasis, nbs)
    LD = Matrix{ComplexF64}(undef, nbasis, nbs)

    for i in 1:nbs

        xi = tab_xi[i]
        R  = tab_R[i]
        w = tab_w[i]

        Sigma0      = tab_Sigma0[i]
        dSigma0dR   = tab_dSigma0dR[i]
        d2Sigma0dR2 = tab_d2Sigma0dR2[i]

        Omega0      = tab_Omega0[i]
        dOmega0dR   = tab_dOmega0dR[i]

        kappa0Sq    = tab_kappa0Sq[i]
        dkappa0SqdR = tab_dkappa0SqdR[i]

        Sigma_exp_m_2 = tab_Sigma_exp_m_2[i]
        Sigma_exp_m_3 = tab_Sigma_exp_m_3[i]
        Sigma_exp_m_4 = tab_Sigma_exp_m_4[i]

        mOmega0 = m * Omega0

        tomega = omega - mOmega0
        Delta  = tomega*tomega - kappa0Sq

        dDeltadR = 2.0*tomega*(-m*dOmega0dR) - dkappa0SqdR

        pref2 = -Sigma0 / Delta

        pref1 = (-1.0/R) *
                ((Sigma0 + R*dSigma0dR)*Delta -
                (R*Sigma0)*dDeltadR) / (Delta^2)

        pref0 = (m^2)*Sigma0/(R^2*Delta) +
                (2.0*m)/(R*tomega) *
                ((dSigma0dR*Omega0 + Sigma0*dOmega0dR)*Delta -
                (Sigma0*Omega0)*dDeltadR)/(Delta^2)

        weight = w * (-2*pi*b^2) * 1.0/(1.0-xi)^2

        for p in 1:nbasis

            Up   = U[p,i]
            dUp  = dU[p,i]
            d2Up = d2U[p,i]

            Dp   = D[p,i]
            dDp  = dD[p,i]
            d2Dp = d2D[p,i]

            # ----- L acting on U -----

            LUp = pref2*d2Up + pref1*dUp + pref0*Up

            LU[p,i] = weight * LUp

            # ----- L acting on D (with polytrope factor) -----

            fR = pref_p*exp_p * Sigma_exp_m_2 * Dp

            dfdR = pref_p*exp_p *
                   ((exp_p-2.0)*Sigma_exp_m_3*dSigma0dR*Dp +
                    Sigma_exp_m_2*dDp)

            d2fdR2 = pref_p*exp_p *
                    (((exp_p-2)*(exp_p-3)*Sigma_exp_m_4*dSigma0dR^2 +
                    (exp_p-2)*Sigma_exp_m_3*d2Sigma0dR2)*Dp +
                    2*(exp_p-2)*Sigma_exp_m_3*dSigma0dR*dDp +
                    Sigma_exp_m_2*d2Dp)

            LDp = pref2*d2fdR2 + pref1*dfdR + pref0*fR

            LD[p,i] = weight * LDp

        end
    end

    # BLAS matrix multiplications
    # P[p,q] = sum_i U[p,i] * LD[q,i] : L_g acts on the column index q, U on the row index p
    mul!(matrixP, U, transpose(LD))
    mul!(matrixL, U, transpose(LU))

    return nothing
end


########################################################################################################################
# Use tabulated functions
# For a single omega
# Optimize2
########################################################################################################################

struct PLPrecomp
    weights::Vector{Float64}
    mOmega0::Vector{Float64}
end

function PLPrecomp(tables_basis::TableBasis, matrix_arrays::MatrixArrays)

    params_basis = tables_basis.params
    b = params_basis.b

    nbs = nbxi

    tab_xi = tables_basis.tab_xi
    tab_Omega0 = matrix_arrays.tab_Omega0
    tab_w = tables_basis.tab_w

    dxi = 2.0 / nbs

    weights = similar(tab_xi)

    @inbounds for i in 1:nbs
        w = tab_w[i]
        weights[i] = w * (-2π*b^2) * 1.0 / (1.0 - tab_xi[i])^2
    end

    mOmega0 = m .* tab_Omega0

    return PLPrecomp(weights, mOmega0)

end


struct PLWorkspace
    LU::Matrix{ComplexF64}
    LD::Matrix{ComplexF64}
end

function PLWorkspace(nbasis::Int, nbs::Int)
    LU = Matrix{ComplexF64}(undef, nbasis, nbs)
    LD = Matrix{ComplexF64}(undef, nbasis, nbs)
    return PLWorkspace(LU, LD)
end



function fill_matrix_P_L_opti_2!(
    matrixP::Matrix{ComplexF64},
    matrixL::Matrix{ComplexF64},
    ω::ComplexF64,
    model::ModelGas,
    tables_basis::TableBasis,
    matrix_arrays::MatrixArrays,
    pre::PLPrecomp,
    work::PLWorkspace
)

    nbs    = nbxi

    tab_R = tables_basis.tab_R

    U   = tables_basis.tab_Unm
    dU  = tables_basis.tab_d_Unm_dR
    d2U = tables_basis.tab_d2_Unm_dR2

    D   = tables_basis.tab_Dnm
    dD  = tables_basis.tab_d_Dnm_dR
    d2D = tables_basis.tab_d2_Dnm_dR2

    tab_Sigma0      = matrix_arrays.tab_Sigma0
    tab_dSigma0dR   = matrix_arrays.tab_d_Sigma0_dR
    tab_d2Sigma0dR2 = matrix_arrays.tab_d2_Sigma0_dR2

    tab_Omega0      = matrix_arrays.tab_Omega0
    tab_dOmega0dR   = matrix_arrays.tab_d_Omega0_dR

    tab_kappa0Sq    = matrix_arrays.tab_kappa0Sq
    tab_dkappa0SqdR = matrix_arrays.tab_d_kappa0Sq_dR

    tab_Sigma_exp_m_2 = matrix_arrays.tab_Sigma0_exp_m_2
    tab_Sigma_exp_m_3 = matrix_arrays.tab_Sigma0_exp_m_3
    tab_Sigma_exp_m_4 = matrix_arrays.tab_Sigma0_exp_m_4

    params_model = model.params
    pref_p = params_model.pref_polytrope
    exp_p  = params_model.exp_polytrope

    weights = pre.weights
    mOmega0 = pre.mOmega0

    LU = work.LU
    LD = work.LD

    @inbounds for i in 1:nbs

        R = tab_R[i]

        Sigma0      = tab_Sigma0[i]
        dSigma0dR   = tab_dSigma0dR[i]
        d2Sigma0dR2 = tab_d2Sigma0dR2[i]

        Omega0      = tab_Omega0[i]
        dOmega0dR   = tab_dOmega0dR[i]

        kappa0Sq    = tab_kappa0Sq[i]
        dkappa0SqdR = tab_dkappa0SqdR[i]

        Sigma_exp_m_2 = tab_Sigma_exp_m_2[i]
        Sigma_exp_m_3 = tab_Sigma_exp_m_3[i]
        Sigma_exp_m_4 = tab_Sigma_exp_m_4[i]

        δ = ω - mOmega0[i]

        Δ = δ*δ - kappa0Sq

        dΔdR = 2.0*δ*(-m*dOmega0dR) - dkappa0SqdR

        pref2 = -Sigma0 / Δ

        pref1 = (-1.0/R) *
                ((Sigma0 + R*dSigma0dR)*Δ -
                 (R*Sigma0)*dΔdR) / (Δ^2)

        pref0 = (m^2)*Sigma0/(R^2*Δ) +
                (2m)/(R*δ) *
                ((dSigma0dR*Omega0 + Sigma0*dOmega0dR)*Δ -
                 (Sigma0*Omega0)*dΔdR)/(Δ^2)

        weight = weights[i]

        for p in 1:nbasis

            Up   = U[p,i]
            dUp  = dU[p,i]
            d2Up = d2U[p,i]

            Dp   = D[p,i]
            dDp  = dD[p,i]
            d2Dp = d2D[p,i]

            LU[p,i] = weight*(pref2*d2Up + pref1*dUp + pref0*Up)

            fR = pref_p*exp_p * Sigma_exp_m_2 * Dp

            dfdR = pref_p*exp_p *
                   ((exp_p-2)*Sigma_exp_m_3*dSigma0dR*Dp +
                    Sigma_exp_m_2*dDp)

            d2fdR2 = pref_p*exp_p *
                     (((exp_p-2)*(exp_p-3)*Sigma_exp_m_4*dSigma0dR^2 +
                       (exp_p-2)*Sigma_exp_m_3*d2Sigma0dR2)*Dp +
                       2*(exp_p-2)*Sigma_exp_m_3*dSigma0dR*dDp +
                       Sigma_exp_m_2*d2Dp)

            LD[p,i] = weight*(pref2*d2fdR2 + pref1*dfdR + pref0*fR)

        end
    end

    # P[p,q] = sum_i U[p,i] * LD[q,i] : L_g acts on the column index q, U on the row index p
    mul!(matrixP, U, transpose(LD))
    mul!(matrixL, U, transpose(LU))

end