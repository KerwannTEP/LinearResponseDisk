function save_data_stellar!(tab_modes::Array{ComplexF64, 1}, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_toomre.hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "ad", 0.0)
    write(file, "ab", 0.0)
    write(file, "ah", 0.0)
    write(file, "Md", 0.0)
    write(file, "Mb", 0.0)
    write(file, "Mh", 0.0)
    write(file, "eps", 0.0)
    write(file, "Gamma", 0.0)
    write(file, "gamma", 0.0)
    write(file, "nbxi", 0)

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


function save_dominant_mode_stellar!(omega::ComplexF64, separation::Float64=0.01)

    # Save as hf5 file all data
    mkpath("data/binary/")
    namefile = "data/binary/data_dominant_mode_toomre.hf5"

    file = h5open(namefile, "w")

    # Gas model parameters
    write(file, "ad", 0.0)
    write(file, "ab", 0.0)
    write(file, "ah", 0.0)
    write(file, "Md", 0.0)
    write(file, "Mb", 0.0)
    write(file, "Mh", 0.0)
    write(file, "eps", 0.0)
    write(file, "Gamma", 0.0)
    write(file, "gamma", 0.0)
    write(file, "nbxi", 0)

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