function save_data_total!(omega::ComplexF64, overlap_rad::Float64=-2.0, overlap_ang::Float64=-2.0,
                                             gas_arm_width::Float64=-2.0, stellar_arm_width::Float64=-2.0)

    # Save as hf5 file all data
    mkpath("data/temp/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/temp/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/omega_dominant_fstar_$(f_star)_fdisk_$(f_disk).hf5"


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
    write(file, "f_star", f_star)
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
    write(file, "overlap_rad", overlap_rad) # Set to -2.0 by default (e.g., when there are no modes)
    write(file, "overlap_ang", overlap_ang) # Set to -2.0 by default (e.g., when there are no modes)
    write(file, "gas_arm_width", gas_arm_width) # Set to -2.0 by default (e.g., when there are no modes)
    write(file, "stellar_arm_width", stellar_arm_width) # Set to -2.0 by default (e.g., when there are no modes)

    close(file)

    return nothing

end

function save_mode_shape_total!(tabx::Array{Float64}, taby::Array{Float64}, tabxy::Array{Float64}, tabSigma_gas::Array{Float64}, tabSigma_stellar::Array{Float64})

    # Save as hf5 file all data
    mkpath("data/mode_shape/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)")
    namefile = "data/mode_shape/total/eps0_$(eps0)/m_$(m)/mM_$(mM)/alpha_$(alphaM)/mode_shape_fstar_$(f_star)_fdisk_$(f_disk).hf5"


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
    write(file, "f_star", f_star)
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
    write(file, "tabx", tabx)
    write(file, "taby", taby)
    write(file, "tabxy", tabxy)
    write(file, "tabSigma_stellar", tabSigma_stellar)
    write(file, "tabSigma_gas", tabSigma_gas)

    close(file)

    return nothing

end