function filter_modes(tab_omega::Array{ComplexF64}, separation::Float64=0.01)

    tab_modes = ComplexF64[]
    for omega in tab_omega
        if all(abs(omega - mode) > separation for mode in tab_modes)
            push!(tab_modes, omega)
        end
    end

    tab_modes = sort(tab_modes, by = imag, rev = true)
    tab_modes = filter(z -> real(z) >= 0, tab_modes)
    tab_modes = filter(z -> imag(z) >= 0, tab_modes)

    return tab_modes

end