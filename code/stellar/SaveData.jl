function save_data_stellar!(omega::ComplexF64)

    # Save as hf5 file all data
    mkpath("data/temp/stars/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/temp/stars/eps_$(eps)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/omega_dominant_fstar_$(f_star)_fdisk_$(f_disk).hf5"

    file = h5open(namefile, "w")

   # Gas model parameters
    write(file, "a", ac)
    write(file, "M", Mtot)
    write(file, "f_disk", f_disk)
    write(file, "eps", 0.0)
    write(file, "Gamma", 0.0)
    write(file, "gamma", 0.0)
    write(file, "nbxi", 0.0)

    # Stellar parameters
    write(file, "f_star", 1.0)
    write(file, "alphaM", alphaM)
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
    write(file, "omega", omega)

    close(file)

    return nothing

end