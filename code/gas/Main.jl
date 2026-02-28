include("models/KuzminPlummer.jl")
include("basis/CluttonBrock1972.jl")
include("tables_basis/TabulateCB72.jl")
include("Matrix.jl")
include("FindModes.jl")
include("ModeShape.jl")

using Plots
using Plots.Measures
using LinearAlgebra
using LaTeXStrings
using ProgressMeter
using HDF5

function main()

    println("--------------------------------")
    println("Creating gas model ...")
    println("--------------------------------")

    G = 1.0
    
    ad = 1.0
    ab = 0.1
    ah = 2.0

    Md = 1.0
    Mb = 0.0
    Mh = 0.0

    eps = 0.10
    exp_polytrope = 4/3

    pref_polytrope = (G * Md) / (3 * exp_polytrope * ad) * eps / (Md/(2*pi* ad^2))^(exp_polytrope-1)
    println("gamma = ", pref_polytrope)

    params_model = ParametersGas(G, pref_polytrope, exp_polytrope,
                                 ad, ab, ah, Md, Mb, Mh)
    model = ModelGas(_Sigma0_KP, _psi0_KP, 
                     _d_Sigma0_dR_KP, _d_psi0_dR_KP,
                     _d2_Sigma0_dR2_KP, _d2_psi0_dR2_KP,
                     _d3_Sigma0_dR_KP, _d3_psi0_dR3_KP,
                     params_model)


    # Use Clutton-Brock+72
    # https://articles.adsabs.harvard.edu/pdf/1972Ap%26SS..16..101C

    println("--------------------------------")
    println("Constructing the basis ...")
    println("--------------------------------")

    m = 2 # Assume m >= 0
    nmax = 15
    nbxi = 200 

    params_basis = ParametersBasis(G, ad)
    tables_basis = TableBasis(params_basis, m, nmax, nbxi,
                                zeros(Float64, nbxi),
                                zeros(Float64, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi),
                                zeros(Float64, nmax+1, nbxi))

    @time fill_tables!(tables_basis)
    nbasis = nmax + 1

    println("--------------------------------")
    println("Searching for unstable modes ...")
    println("--------------------------------")

    nbRe = 15
    nbIm = 15
    nbomega = nbRe * nbIm

    omegaReMin = 0.0
    omegaReMax = 2.5

    omegaImMin = 0.05
    omegaImMax = 2.0

    tabReOmega = range(omegaReMin, omegaReMax, length=nbRe)
    tabImOmega = range(omegaImMin, omegaImMax, length=nbIm)

    tab_omega0 = [tabReOmega[i] + 1im * tabImOmega[j] for i=1:nbRe,j=1:nbIm]
    tab_omega = zeros(ComplexF64, nbomega)
    tab_log10absdetE = zeros(ComplexF64, nbomega)

    p = Progress(nbomega)

    Threads.@threads for index=1:nbomega
        omega0 = tab_omega0[index]
        omega, log10absdetE = local_minimize_log10absdetE(omega0, nbasis, model, tables_basis)
        tab_omega[index] = omega 
        tab_log10absdetE[index] = log10absdetE
        
        next!(p)

    end


    println("--------------------------------")
    println("Filtering the unstable modes ...")
    println("--------------------------------")

    separation = 0.01
    tab_modes = filter_modes(tab_omega, separation)

    println("List of the unstable modes : ")
    display(tab_modes)


    println("--------------------------------")
    println("Plotting the unstable modes ...")
    println("--------------------------------")

    plt = scatter(real.(tab_omega), imag.(tab_omega),
                xlabel=L"\mathrm{Re}\, \omega", ylabel=L"\mathrm{Im}\, \omega", 
                title=L"\log |\det (\mathbf{I} - \mathbf{M})|",
                xlims=(omegaReMin, omegaReMax),
                ylims=(omegaImMin, omegaImMax),
                c=:blue,
                frame=:box,
                size=(500,600), legend=false)

    scatter!(plt, real.(tab_modes), imag.(tab_modes),
                c=:red,
                legend=false)

    mkpath("data/figures/")
    savefig(plt, "data/figures/modes_kuzmin_eps_$(eps).pdf")

    display(plt)
    readline()

    println("--------------------------------")
    println("Shape of the modes ...")
    println("--------------------------------")

    basis = RadialBasis(_Unl_CB72, _d_Unl_dR_CB72, _d2_Unl_dR2_CB72,
                        _Dnl_CB72, _d_Dnl_dR_CB72, _d2_Dnl_dR2_CB72, 
                        params_basis)

    Lmax = 0.5

    xmin = -Lmax 
    xmax = Lmax 
    ymin = -Lmax 
    ymax = Lmax

    nbx = 100
    nby = 100

    tabx = range(xmin, xmax, length=nbx)
    taby = range(ymin, ymax, length=nby)
    tabSigma = zeros(Float64, nbx*nby)

    for (k, omega) in enumerate(tab_modes)

        println("--------------------------------")
        taban = find_eigenmode(omega, nbasis, model, tables_basis) 
        
        println("Eigenvector for the mode $(k):")
        display(taban)

        index = 1
        for iy=1:nby 
            y = taby[iy]
            for ix=1:nbx 
                x = tabx[ix]
                R = sqrt(x^2 + y^2)
                theta = atan(y, x)
                Sigma = 0.0
                for n=0:nmax
                    Sigma += taban[n+1] * basis._Dnl(R, n, m, params_basis) * exp(1im * m * theta)
                end
                tabSigma[index] = real(Sigma)
                index += 1
            end
        end

        plt = contourf(tabx, taby, tabSigma, 
                        xlims=(xmin, xmax),
                        ylims=(ymin, ymax),
                        xlabel=L"x", ylabel=L"y", 
                        aspect_ratio=1,
                        margin=0Plots.mm,
                        title=L"\delta \Sigma_{m=2}")

        mkpath("data/figures/")
        savefig(plt, "data/figures/shape_mode_$(k)_kuzmin_eps_$(eps).pdf")

        display(plt)
        readline()

    end

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_kuzmin_eps_$(eps).hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "G", G)
    write(file, "ad", ad)
    write(file, "ab", ab)
    write(file, "ah", ah)
    write(file, "Md", Md)
    write(file, "Mb", Mb)
    write(file, "Mh", Mh)
    write(file, "eps", eps)
    write(file, "Gamma", exp_polytrope)
    write(file, "gamma", pref_polytrope)

    # Basis parameters
    write(file, "m", m)
    write(file, "b", ad)
    write(file, "nmax", nmax)
    write(file, "nbxi", nbxi)

    # Frequency sampling
    write(file, "nbRe", nbRe)
    write(file, "nbIm", nbIm)
    write(file, "nbomega", nbomega)
    write(file, "omegaReMin", omegaReMin)
    write(file, "omegaReMax", omegaReMax)
    write(file, "omegaImMin", omegaImMin)
    write(file, "omegaImMax", omegaImMax)

    # Modes
    write(file, "separation", separation)
    write(file, "tab_modes", tab_modes)

    close(file)

    return nothing

end

main()