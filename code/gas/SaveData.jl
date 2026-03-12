function save_data_gas!(tab_modes::Array{ComplexF64, 1}, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_kuzmin_eps_$(eps).hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "ad", ad)
    write(file, "ab", ab)
    write(file, "ah", ah)
    write(file, "Md", Md)
    write(file, "Mb", Mb)
    write(file, "Mh", Mh)
    write(file, "eps", eps)
    write(file, "Gamma", exp_polytrope)
    write(file, "gamma", pref_polytrope)
    write(file, "nbxi", nbxi)

    # Gas stellar parameters
    write(file, "bc", 0.0)
    write(file, "M", 0.0)
    write(file, "n1max", 0)
    write(file, "Ku", 0)
    write(file, "Kv", 0)
    write(file, "Kw", 0)
    write(file, "KuTruncation", 0)

    # Basis parameters
    write(file, "G", G)
    write(file, "m", m)
    write(file, "b", bc)
    write(file, "nmax", nmax)

    # Modes
    write(file, "separation", separation)
    write(file, "tab_modes", tab_modes)

    close(file)

    return nothing

end


function save_dominant_mode_gas!(omega::ComplexF64, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_dominant_mode_kuzmin_eps_$(eps).hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "ad", ad)
    write(file, "ab", ab)
    write(file, "ah", ah)
    write(file, "Md", Md)
    write(file, "Mb", Mb)
    write(file, "Mh", Mh)
    write(file, "eps", eps)
    write(file, "Gamma", exp_polytrope)
    write(file, "gamma", pref_polytrope)
    write(file, "nbxi", nbxi)

    # Gas stellar parameters
    write(file, "bc", 0.0)
    write(file, "M", 0.0)
    write(file, "n1max", 0)
    write(file, "Ku", 0)
    write(file, "Kv", 0)
    write(file, "Kw", 0)
    write(file, "KuTruncation", 0)

    # Basis parameters
    write(file, "G", G)
    write(file, "m", m)
    write(file, "b", bc)
    write(file, "nmax", nmax)

    # Modes
    write(file, "separation", separation)
    write(file, "omega", omega)

    close(file)

    return nothing

end