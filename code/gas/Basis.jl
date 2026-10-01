#####################################
# Radial basis for gas
# At fixed m
#####################################

struct ParametersBasis

    G::Float64
    b::Float64

end

# https://discourse.julialang.org/t/functions-as-a-struct-field/107013
# Model can be a 2-component KK, an extended Fricke, etc.
struct RadialBasis{T1<:Function, T2<:Function, T3<:Function, T4<:Function, T5<:Function, T6<:Function}

    _Unl::T1
    _d_Unl_dR::T2
    _d2_Unl_dR2::T3
    _Dnl::T4
    _d_Dnl_dR::T5
    _d2_Dnl_dR2::T6

    params::ParametersBasis

end

struct TableBasis

    params::ParametersBasis

    m::Int64
    nmax::Int64
    nbxi::Int64

    tab_xi::Array{Float64, 1}
    tab_R::Array{Float64, 1}

    tab_w::Array{Float64, 1}

    tab_Unm::Array{Float64, 2}
    tab_d_Unm_dR::Array{Float64, 2}
    tab_d2_Unm_dR2::Array{Float64, 2}
    tab_Dnm::Array{Float64, 2}
    tab_d_Dnm_dR::Array{Float64, 2}
    tab_d2_Dnm_dR2::Array{Float64, 2}

end