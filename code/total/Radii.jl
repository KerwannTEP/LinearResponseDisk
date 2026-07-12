########################################################################################################################
# Compute corotation radius R_C and ILR radius R_ILR
# m * Omega(R_C) = omega_0 with Omega^2 = 1/R * dPsi/dR
# m * Omega(R_ILR) - kappa = omega_0 with kappa^2 = R*d(Omega^2)/dR + 4*Omega^2
########################################################################################################################

function compute_corotation_radius(omega_0::Float64, model::ModelGas, tolx::Float64=1.e-10, tolf::Float64=1.e-10, iterMAX::Int64=50)

    # m * Omega(R_C) = omega_0 with Omega^2 = 1/R * dPsi/dR

    R = 1.0
    Rnext = 1.0

    # Newton's method
    iter = 0

    while true 

        R = Rnext
        f =  m^2 * _Omega0Sq(R, model) - omega_0^2
        if (abs(f) <= tolf)
            return R
        end

        dfdR = m^2 * _d_Omega0Sq_dR(R, model)
        Rnext = R - f/dfdR
        iter += 1

        if ((abs(R-Rnext) <= tolx) || (iter > iterMAX)) # The considered bracket is smaller than the tolerance, or we have made too many iterations
            return Rnext # Returning the middle value
        end

    end

end