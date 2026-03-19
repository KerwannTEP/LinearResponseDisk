########################################################################################################################
# Filter out modes
########################################################################################################################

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

function filter_modes2(tab_omega::Array{ComplexF64}, tab_log10absdetE::Array{Float64}, tab_winding::Array{Float64}, separation::Float64=0.01, min_re_omega::Float64=0.005, min_im_omega::Float64=0.005)

    pairs = Tuple{ComplexF64, Float64, Float64}[]

    for i in eachindex(tab_omega)
        omega = tab_omega[i]
        logval = tab_log10absdetE[i]
        winding = tab_winding[i]

        if all(abs(omega - p[1]) > separation for p in pairs)
            push!(pairs, (omega, logval, winding))
        end
    end

    # sort by imaginary part of omega
    pairs = sort(pairs, by = x -> imag(x[1]), rev = true)

    # apply filters
    pairs = filter(x -> imag(x[1]) > min_im_omega, pairs)

    # split back into two arrays
    tab_modes = [x[1] for x in pairs]
    tab_vals  = [x[2] for x in pairs]
    tab_winding0 = [x[3] for x in pairs]

    return tab_modes, tab_vals, tab_winding0

end


########################################################################################################################
# Compute Lc and alpha
########################################################################################################################

function _compute_Lc(E::Float64)

    tE = ac*E/(G*Mtot)
    # tL = L/sqrt(G*Mtot*ac)

    r2 = roots([8*tE^4-16*tE^2+8, 12*tE^3+20*tE, 6*tE^2+1/2, tE])
    sort!(r2, by = x->abs(imag(x)))

    Lc2 = real(G*Mtot*ac * r2[1])

    return sqrt(Lc2)

end