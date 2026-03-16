function save_data_total!(tab_modes::Array{ComplexF64, 1}, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_total.hf5"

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
    write(file, "f_star", f_star)
    write(file, "n1max", n1max)
    write(file, "Ku", Ku)
    write(file, "Kv", Kv)
    write(file, "Kw", Kw)
    write(file, "KuTruncation", KuTruncation)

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


function save_dominant_mode_total!(omega::ComplexF64, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/temp/total/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/temp/total/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/omega_dominant_fstar_$(f_star)_fdisk_$(f_disk).hf5"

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
    write(file, "f_star", f_star)
    write(file, "n1max", n1max)
    write(file, "Ku", Ku)
    write(file, "Kv", Kv)
    write(file, "Kw", Kw)
    write(file, "KuTruncation", KuTruncation)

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