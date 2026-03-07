function save_data_gas!(tab_modes::Array{ComplexF64, 1}, separation::Float64=0.01)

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

    # Modes
    write(file, "separation", separation)
    write(file, "tab_modes", tab_modes)

    close(file)

    return nothing

end