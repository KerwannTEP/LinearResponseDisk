function filter_modes(tab_omega::Array{ComplexF64}, separation::Float64=0.01)

    tab_modes = ComplexF64[]
    for omega in tab_omega
        if all(abs(omega - mode) > separation for mode in tab_modes)
            push!(tab_modes, omega)
        end
    end

    tab_modes = sort(tab_modes, by = imag, rev = true)

    # Ms(omega) = Ms(-omega) for even DF
    tab_modes = filter(z -> real(z) >= 0, tab_modes)
    tab_modes = filter(z -> imag(z) >= 0, tab_modes)

    return tab_modes

end

function filter_modes2(tab_omega::Array{ComplexF64}, tab_log10absdetE::Array{Float64}, separation::Float64=0.01, min_re_omega::Float64=0.005, min_im_omega::Float64=0.005)

    # display(tab_omega)
    # display(tab_log10absdetE)

    tab_modes = ComplexF64[]
    for (i, omega) in enumerate(tab_omega)
        # log10absdetE = tab_log10absdetE[i]
        # if (log10absdetE < -3.0)
            if all(abs(omega - mode) > separation for mode in tab_modes)
                push!(tab_modes, omega)
            end
        # end
    end

    tab_modes = sort(tab_modes, by = imag, rev = true)
    # tab_modes = filter(z -> real(z) >= 0, tab_modes)
    # tab_modes = filter(z -> imag(z) >= 0, tab_modes)
    tab_modes = filter(z -> real(z) > min_re_omega, tab_modes)
    tab_modes = filter(z -> imag(z) > min_im_omega, tab_modes)

    return tab_modes

end