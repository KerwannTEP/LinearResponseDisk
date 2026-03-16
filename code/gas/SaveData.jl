function save_data_gas!(tab_modes::Array{ComplexF64, 1}, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_gas.hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "a", ac)
    write(file, "M", Mtot)
    write(file, "f_disk", f_disk)
    write(file, "eps", eps)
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
    write(file, "separation", separation)
    write(file, "tab_modes", tab_modes)

    close(file)

    return nothing

end


function save_dominant_mode_gas!(omega::ComplexF64, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/temp/gas/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/temp/gas/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/omega_dominant_fstar_$(f_star)_fdisk_$(f_disk).hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "a", ac)
    write(file, "M", Mtot)
    write(file, "f_disk", f_disk)
    write(file, "eps", eps)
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
    write(file, "separation", separation)
    write(file, "omega", omega)

    close(file)

    return nothing

end