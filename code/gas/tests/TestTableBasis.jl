using Plots
using LinearAlgebra
using LaTeXStrings

include("../Basis.jl")
include("../basis/CluttonBrock1972.jl")
include("../tables_basis/TabulateCB72.jl")


function main()

    G = 1.0
    ad = 1.0


    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    params_basis = ParametersBasis(G, ad)
    basis = RadialBasis(_Unl_CB72, _d_Unl_dR_CB72, _d2_Unl_dR2_CB72,
                        _Dnl_CB72, _d_Dnl_dR_CB72, _d2_Dnl_dR2_CB72, 
                        params_basis)

    m = 2
    nmax = 10
    nbxi = 500 
    tables_basis = TableBasis(params_basis, m, nmax, nbxi,
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi))

    @time fill_tables!(tables_basis)

    n = nmax

    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R
    tab_U = tables_basis.tab_Unm[n+1, :]
    tab_U_fct = basis._Unl.(tab_R, Ref(n), Ref(m), Ref(params_basis))

    plt = plot(tab_xi, [tab_U tab_U_fct], label=["Table" " Function"], 
                style=[:solid :dash], c=[:red :black],
                frame=:box, xlabel=L"\xi", ylabel=L"U_{n}^{m}")
    display(plt)
    readline()

    tab_dU = tables_basis.tab_d_Unm_dR[n+1, :]
    tab_dU_fct = basis._d_Unl_dR.(tab_R, Ref(n), Ref(m), Ref(params_basis))

    plt = plot(tab_xi, [tab_dU tab_dU_fct], label=["Table" " Function"], 
                style=[:solid :dash], c=[:red :black],
                frame=:box, xlabel=L"\xi", ylabel=L"d(U_{n}^{m})/dR")
    display(plt)
    readline()

    tab_d2U = tables_basis.tab_d2_Unm_dR2[n+1, :]
    tab_d2U_fct = basis._d2_Unl_dR2.(tab_R, Ref(n), Ref(m), Ref(params_basis))

    plt = plot(tab_xi, [tab_d2U tab_d2U_fct], label=["Table" " Function"], 
                style=[:solid :dash], c=[:red :black],
                frame=:box, xlabel=L"\xi", ylabel=L"d^2(U_{n}^{m})/dR^2")
    display(plt)
    readline()


    tab_D = tables_basis.tab_Dnm[n+1, :]
    tab_D_fct = basis._Dnl.(tab_R, Ref(n), Ref(m), Ref(params_basis))

    plt = plot(tab_xi, [tab_D tab_D_fct], label=["Table" " Function"], 
                style=[:solid :dash], c=[:red :black],
                frame=:box, xlabel=L"\xi", ylabel=L"D_{n}^{m}")
    display(plt)
    readline()

    tab_dD = tables_basis.tab_d_Dnm_dR[n+1, :]
    tab_dD_fct = basis._d_Dnl_dR.(tab_R, Ref(n), Ref(m), Ref(params_basis))

    plt = plot(tab_xi, [tab_dD tab_dD_fct], label=["Table" " Function"], 
                style=[:solid :dash], c=[:red :black],
                frame=:box, xlabel=L"\xi", ylabel=L"d(D_{n}^{m})/dR")
    display(plt)
    readline()

    tab_d2D = tables_basis.tab_d2_Dnm_dR2[n+1, :]
    tab_d2D_fct = basis._d2_Dnl_dR2.(tab_R, Ref(n), Ref(m), Ref(params_basis))

    plt = plot(tab_xi, [tab_d2D tab_d2D_fct], label=["Table" " Function"], 
                style=[:solid :dash], c=[:red :black],
                frame=:box, xlabel=L"\xi", ylabel=L"d^2(D_{n}^{m})/dR^2")
    display(plt)
    readline()

    return nothing 

end

main()