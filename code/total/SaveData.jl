function save_data_total!(tab_modes::Array{ComplexF64, 1}, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_total_eps_$(eps).hf5"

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
    write(file, "bc", bc)
    write(file, "M", M)
    write(file, "n1max", n1max)
    write(file, "Ku", Ku)
    write(file, "Kv", Kv)
    write(file, "Kw", Kw)
    write(file, "KuTruncation", KuTruncation)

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


function save_dominant_mode_total!(omega::ComplexF64, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_dominant_mode_total_eps_$(eps).hf5"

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
    write(file, "bc", bc)
    write(file, "M", M)
    write(file, "n1max", n1max)
    write(file, "Ku", Ku)
    write(file, "Kv", Kv)
    write(file, "Kw", Kw)
    write(file, "KuTruncation", KuTruncation)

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