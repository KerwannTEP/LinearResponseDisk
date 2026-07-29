function save_data_gas!(omega::ComplexF64)

    # Save as hf5 file all data
    mkpath("data/temp/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/temp/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/omega_dominant_fstar_$(f_star)_fdisk_$(f_disk).hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "a", ac)
    write(file, "M", Mtot)
    write(file, "f_disk", f_disk)
    write(file, "eps0", eps0)
    write(file, "Gamma", exp_polytrope)
    write(file, "gamma", pref_polytrope)
    write(file, "nbxi", nbxi)

    # Stellar parameters
    write(file, "f_star", 0.0)
    write(file, "n1max", 0)
    write(file, "Ku", 0)
    write(file, "Kv", 0)
    write(file, "Kw", 0)
    write(file, "KuTruncation", 0)

    # Basis parameters
    write(file, "G", G)
    write(file, "m", m)
    write(file, "b", ac)
    write(file, "nmax", nmax)

    # Modes
    write(file, "omega", omega)

    close(file)

    return nothing

end

function save_mode_shape_gas!(tabx::Array{Float64}, taby::Array{Float64}, tabxy::Array{Float64}, tabSigma::Array{Float64})

    # Save as hf5 file all data
    mkpath("data/mode_shape/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/mode_shape/gas/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/mode_shape_fstar_$(f_star)_fdisk_$(f_disk).hf5"


    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "a", ac)
    write(file, "M", Mtot)
    write(file, "f_disk", f_disk)
    write(file, "eps0", eps0)
    write(file, "Gamma", exp_polytrope)
    write(file, "gamma", pref_polytrope)
    write(file, "nbxi", nbxi)

     # Stellar parameters
    write(file, "f_star", 0.0)
    write(file, "n1max", 0)
    write(file, "Ku", 0)
    write(file, "Kv", 0)
    write(file, "Kw", 0)
    write(file, "KuTruncation", 0)

    # Basis parameters
    write(file, "G", G)
    write(file, "m", m)
    write(file, "b", ac)
    write(file, "nmax", nmax)

    # Modes
    write(file, "tabx", tabx)
    write(file, "taby", taby)
    write(file, "tabxy", tabxy)
    write(file, "tabSigma_gas", tabSigma)

    close(file)

    return nothing

end