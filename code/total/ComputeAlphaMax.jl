function MiyamotoDistributionEven(E::Float64, L::Float64)

    tE = -E/(G*Mtot/ac)
    tL = L/sqrt(G*Mtot*ac)

    return Mtot / (G*Mtot*ac) *  (
        (2mM + 3)
        * (tE)^(2mM + 2)
        * _₂F₁(-mM, -2-2mM, 1/2, tL^2/(2tE))
        / (4*pi^2)
    )

end

function MiyamotoDistributionOdd(E::Float64, L::Float64)

    tE = -E/(G*Mtot/ac)
    tL = L/sqrt(G*Mtot*ac)

    return Mtot / (G*Mtot*ac) *  (
        (4mM + 7) * (4mM + 9)
        * (tE)^(2mM + 5/2) * tL
        * _₂F₁(-mM, -5/2-2mM, 3/2, tL^2/(2tE))
        / (16*pi^2)
    )

end

function compute_alpha_max(nbE::Int64=100, nbL::Int64=100)

    # xi = (R^2-a^2)/(R^2+a^2)

    alphamax = Inf
    Fmin = Inf
    Eloc, Lloc = 0.0, 0.0

    Emin = -G*Mtot/ac
    Emax = 0.0

    for iE=1:nbE
        E = Emin + (Emax-Emin)/(nbE-1) * (iE-1)

        Lc = _compute_Lc(E)
        for iL=1:nbL
            L = Lc/(nbL-1) * (iL-1)

            Feven = MiyamotoDistributionEven(E, L)
            Fodd = MiyamotoDistributionOdd(E, L)

            alpha_loc = Feven/abs(Fodd) # Prefactor f_star * f_disk cancels out
            if (alpha_loc < alphamax)
                alphamax = alpha_loc
                Fmin = Feven - alpha_loc * Fodd
                Eloc = E 
                Lloc = L
            end

        end
    end

    return alphamax

end


const alpha_max = compute_alpha_max()

println("alpha_max = $(alpha_max)")