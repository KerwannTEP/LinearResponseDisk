function _log10detabsE(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_opti!(matrixP, omega, model, tables_basis, matrix_arrays)
    fill_matrix_L_opti!(matrixL, omega, model, tables_basis, matrix_arrays)

    log10absdetE = logabsdet(I - matrixP - matrixL)[1] / log(10.0)

    return log10absdetE

end

function local_minimize_log10absdetE(omega0::T, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays;
                         step=0.01, error_z::Float64=1e-5, logabsdet_cutoff::Float64=log(1e-15),
                         maxiter=200) where T

    omega = omega0
    best = _log10detabsE(omega, nbasis, model, tables_basis, matrix_arrays)

    for k in 1:maxiter
        improved = false

        for domega in ( step, -step, step*im, -step*im,
                    step*(1+im), step*(1-im),
                   -step*(1+im), -step*(1-im) )

            omega_test = omega + domega
            val = _log10detabsE(omega_test, nbasis, model, tables_basis, matrix_arrays)

            if val < best
                omega = omega_test
                best = val
                improved = true
            end
        end

        if !improved
            step *= 0.5
        end

        if ((step < error_z) || (best < logabsdet_cutoff))
            break
        end
    end

    return omega, best
end


function filter_modes(tab_omega::Array, separation::Float64=0.01)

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