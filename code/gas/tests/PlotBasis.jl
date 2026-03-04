using Plots
using LinearAlgebra

include("../Basis.jl")
include("../basis/CluttonBrock1972.jl")


function main()

    G = 1.0
    
    ad = 1.0
    ab = 0.1
    ah = 2.0

    Md = 1.0
    Mb = 0.0
    Mh = 0.0

    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    params_basis = ParametersBasis(G, ad)
    basis = RadialBasis(_Unl_CB72, _d_Unl_dR_CB72, _d2_Unl_dR2_CB72,
                        _Dnl_CB72, _d_Dnl_dR_CB72, _d2_Dnl_dR2_CB72, 
                        params_basis)

    
   
    l = 0
    nmax = 5
    
    Rmin = 0.1
    Rmax = 100.0
    nbR = 200
    tabR = exp.(range(log(Rmin), log(Rmax), length=nbR))
    tabDnl = [basis._Dnl.(tabR, Ref(n), Ref(l), Ref(params_basis)) for n=0:nmax]
    tabUnl = [basis._Unl.(tabR, Ref(n), Ref(l), Ref(params_basis)) for n=0:nmax]


    plt = plot(tabR, tabDnl, label=[0 1 2 3 4 5 6 7 8 9 10], xaxis=:log10, xticks=10.0 .^ (-3:1:3), xminorticks=10, frame=:box)
    display(plt)
    readline()

    plt = plot(tabR, tabUnl, label=[0 1 2 3 4 5 6 7 8 9 10], xaxis=:log10, xticks=10.0 .^ (-3:1:3), xminorticks=10, frame=:box)
    display(plt)
    readline()


    return nothing

end

@time main()





