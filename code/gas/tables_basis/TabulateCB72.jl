# For integration
function fill_tables!(tables_basis::TableBasis)

    params = tables_basis.params
    G = params.G
    b = params.b

    m = tables_basis.m
    nmax = tables_basis.nmax
    nbxi = tables_basis.nbxi

    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_w = tables_basis.tab_w

    tab_phinl = zeros(Float64, nmax+1, 4, nbxi) # (n, l, xi) : l=m,m+1,m+2,m+3
    tab_r = zeros(Float64, nbxi)


    # Compute phi_{nl}(r)
    dxi = 2.0/nbxi
    for ixi=1:nbxi
        xi = tab_xi_GL[ixi] #-1.0 + dxi * (ixi-0.5)
        r = sqrt((1+xi)/(1-xi)) # r = R/b

        tab_xi[ixi] = xi
        tab_r[ixi] = r
        tab_R[ixi] = r * b

        tab_w[ixi] = tab_w_GL[ixi]

        # n=0
        phi = 1.0/sqrt(1+r^2) # Initialize at m=0

        if (m >= 1)
            for l=1:m
                phi = (2*l-1)/(1+r^2) * phi
            end
        end
        tab_phinl[1, 1, ixi] = phi # phi_{0,m}(r)

        for l=m+1:m+3
            phi = (2*l-1)/(1+r^2) * phi
            tab_phinl[1, l-m+1, ixi] = phi # phi_{0,l}(r)
        end


        if (nmax >= 1)
            # n=1
            for l=m:m+3
                phi = (2*l+1) * (r^2-1)/(r^2+1) * tab_phinl[1, l-m+1, ixi]
                tab_phinl[2, l-m+1, ixi] = phi # phi_{1,l}(r)
            end
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                for l=m:m+3
                    phi = (2+(2*l-1)/n) * (r^2-1)/(r^2+1) * tab_phinl[n, l-m+1, ixi] - (1 + (2*l-1)/n) * tab_phinl[n-1, l-m+1, ixi]
                    tab_phinl[n+1, l-m+1, ixi] = phi # phi_{n,l}(r)
                end
            end
        end

    end

    
    # Compute dphi/dr
    tab_dphidr = zeros(Float64, nmax+1, 3, nbxi) # l=m,m+1,m+2
    for ixi=1:nbxi
        r = tab_r[ixi]

        for l=m:m+2

            # n=0
            dphidr = -r * tab_phinl[1, l-m+2, ixi]
            tab_dphidr[1, l-m+1, ixi] = dphidr

            if (nmax >= 1)
                # n=1
                dphidr = -r * (tab_phinl[2, l-m+2, ixi] - 2*tab_phinl[1, l-m+2, ixi])
                tab_dphidr[2, l-m+1, ixi] = dphidr
            end

            if (nmax >= 2)
                # n>=2
                for n=2:nmax 
                    dphidr = -r * (tab_phinl[n+1, l-m+2, ixi] - 2*tab_phinl[n, l-m+2, ixi] + tab_phinl[n-1, l-m+2, ixi])
                    tab_dphidr[n+1, l-m+1, ixi] = dphidr
                end
            end

        end

    end


    # Compute d2phi/dr2
    tab_d2phidr2 = zeros(Float64, nmax+1, 2, nbxi) # l=m,m+1
    for ixi=1:nbxi
        r = tab_r[ixi]

        for l=m:m+1

            # n=0
            phi = tab_phinl[1, l-m+2, ixi]
            dphidr = tab_dphidr[1, l-m+2, ixi]
            d2phidr2 = -phi - r*dphidr
            tab_d2phidr2[1, l-m+1, ixi] = d2phidr2

            if (nmax >= 1)
                # n=1
                phi0 = tab_phinl[1, l-m+2, ixi]
                phi1 = tab_phinl[2, l-m+2, ixi]
                dphidr_0 = tab_dphidr[1, l-m+2, ixi]
                dphidr_1 = tab_dphidr[2, l-m+2, ixi]
                d2phidr2 = - (phi1 - 2*phi0) - r * (dphidr_1 - 2*dphidr_0)
                tab_d2phidr2[2, l-m+1, ixi] = d2phidr2
            end

            if (nmax >= 2)
                # n>=2
                for n=2:nmax 
                    phi_n = tab_phinl[n+1, l-m+2, ixi]
                    phi_n1 = tab_phinl[n, l-m+2, ixi]
                    phi_n2 = tab_phinl[n-1, l-m+2, ixi]
                    dphidr_n = tab_dphidr[n+1, l-m+2, ixi]
                    dphidr_n1 = tab_dphidr[n, l-m+2, ixi]
                    dphidr_n2 = tab_dphidr[n-1, l-m+2, ixi]
                    d2phidr2 = - (phi_n - 2*phi_n1 + phi_n2) - r * (dphidr_n - 2*dphidr_n1 + dphidr_n2)
                    tab_d2phidr2[n+1, l-m+1, ixi] = d2phidr2

                end
            end

        end

    end



    # Compute mu
    tab_munl = zeros(Float64, nmax+1, nbxi) # Only l=m
    for ixi=1:nbxi
        r = tab_r[ixi]

        # n=0,1
        for n=0:min(1, nmax)
            mu = tab_phinl[n+1, 2, ixi]
            tab_munl[n+1, ixi] = mu
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                mu = tab_phinl[n+1, 2, ixi] - tab_phinl[n-1, 2, ixi]
                tab_munl[n+1, ixi] = mu
            end
        end

    end

    # Compute dmu/dr
    tab_dmudr = zeros(Float64, nmax+1, nbxi) # Only l=m
    for ixi=1:nbxi
        r = tab_r[ixi]

        # n=0,1
        for n=0:min(1, nmax)
            dmudr = tab_dphidr[n+1, 2, ixi]
            tab_dmudr[n+1, ixi] = dmudr
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                dmudr = tab_dphidr[n+1, 2, ixi] - tab_dphidr[n-1, 2, ixi]
                tab_dmudr[n+1, ixi] = dmudr
            end
        end

    end

    # Compute d2mu/dr2
    tab_d2mudr2 = zeros(Float64, nmax+1, nbxi) # Only l=m
    for ixi=1:nbxi
        r = tab_r[ixi]

        # n=0,1
        for n=0:min(1, nmax)
            d2mudr2 = tab_d2phidr2[n+1, 2, ixi]
            tab_d2mudr2[n+1, ixi] = d2mudr2
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                d2mudr2 = tab_d2phidr2[n+1, 2, ixi] - tab_d2phidr2[n-1, 2, ixi]
                tab_d2mudr2[n+1, ixi] = d2mudr2
            end
        end

    end


    # I_{n} = (n+2m)(n+2m-1)(n+2m-2)...(n+3)(n+2)(n+1) / 2^(2m+1)

    # I_{n+1} = (n+1+2m)(n+1+2m-1)(n+1+2m-2)...(n+1+3)(n+1+2)(n+1+1) / 2^(2m+1)
    # I_{n+1} = (n+2m+1)(n+2m)(n+2m-1)...(n+4)(n+3)(n+2) / 2^(2m+1)

    # I_{n+1} = (n+2m+1) * I_{n} / (n+1)
    # I_{n+1} = (n+2m+1)/(n+1) * I_{n} 

    # I_{n} = (n+2m)/n * I_{n-1} 

    # I_{0} = (2m)(2m-1)(2m-2)...(3)(2)(1) / 2^(2m+1)
    # I_{0} = (2m)! / 2^(2m+1)

    tabIn = zeros(Float64, nmax+1) # I_n^m : n=0,1,...,nmax
    In = 0.5
    for k=1:2*m 
        In *= k/2
    end
    tabIn[1] = In # I_0^m

    for n=1:nmax
        In = (n+2*m)/n * In
        tabIn[n+1] = In
    end


    # Compute Unl
    tab_Unm = tables_basis.tab_Unm
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            phi = tab_phinl[n+1, 1, ixi] / sqrt(In)
            Unm = - sqrt(G/b) * r^m * phi
            tab_Unm[n+1, ixi] = Unm

        end

    end

    # Compute dUnl/dR
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            phi = tab_phinl[n+1, 1, ixi] / sqrt(In)
            dphidr = tab_dphidr[n+1, 1, ixi] / sqrt(In)
            if (m==0)
                dUnldx = - sqrt(G/b) * dphidr
            else
                dUnldx = - sqrt(G/b) * (m*r^(m-1) * phi + r^m * dphidr)
            end
            tab_d_Unm_dR[n+1, ixi] = dUnldx/b

        end

    end

    # Compute d2Unl/dR2
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            phi = tab_phinl[n+1, 1, ixi] / sqrt(In)
            dphidr = tab_dphidr[n+1, 1, ixi] / sqrt(In)
            d2phidr2 = tab_d2phidr2[n+1, 1, ixi] / sqrt(In)
            if (m==0)
                d2Unldr2 = - sqrt(G/b) * d2phidr2
            elseif (m==1)
                d2Unldr2 = - sqrt(G/b) * (2*dphidr + r * d2phidr2)
            else
                d2Unldr2 = - sqrt(G/b) * (m*(m-1)*r^(m-2) * phi + 2*m*r^(m-1) * dphidr + r^m * d2phidr2)
            end
            tab_d2_Unm_dR2[n+1, ixi] = d2Unldr2/b^2

        end

    end

    # Compute Dnl
    tab_Dnm = tables_basis.tab_Dnm
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            mu = tab_munl[n+1, ixi] / sqrt(In)
            Dnm = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * r^m * mu
            tab_Dnm[n+1, ixi] = Dnm

        end

    end


    # Compute dDnl/dR
    tab_d_Dnm_dR = tables_basis.tab_d_Dnm_dR
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            mu = tab_munl[n+1, ixi] / sqrt(In)
            dmudr = tab_dmudr[n+1, ixi] / sqrt(In)
            if (m==0)
                dDnmdr = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * dmudr
            else
                dDnmdr = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (m*r^(m-1) * mu + r^m * dmudr)
            end
            tab_d_Dnm_dR[n+1, ixi] = dDnmdr/b

        end

    end


    # Compute d2Dnl/dR2
    tab_d2_Dnm_dR2 = tables_basis.tab_d2_Dnm_dR2
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            mu = tab_munl[n+1, ixi] / sqrt(In)
            dmudr = tab_dmudr[n+1, ixi] / sqrt(In)
            d2mudr2 = tab_d2mudr2[n+1, ixi] / sqrt(In)
            if (m==0)
                d2Dnmdr2 = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * d2mudr2
            elseif (m==1)
                d2Dnmdr2 = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (2* dmudr + r * d2mudr2)
            else
                d2Dnmdr2 = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (m*(m-1)r^(m-2) * mu + 2*m*r^(m-1) * dmudr + r^m * d2mudr2)
            end
            tab_d2_Dnm_dR2[n+1, ixi] = d2Dnmdr2/b^2

        end

    end


    return nothing

end



# For plotting
function fill_tables!(tables_basis::TableBasis, _tab_R::Array{Float64, 1})

    params = tables_basis.params
    G = params.G
    b = params.b

    m = tables_basis.m
    nmax = tables_basis.nmax
    nbxi = tables_basis.nbxi

    tab_xi = tables_basis.tab_xi
    tab_R = tables_basis.tab_R

    tab_w = tables_basis.tab_w

    tab_phinl = zeros(Float64, nmax+1, 4, nbxi) # (n, l, xi) : l=m,m+1,m+2,m+3
    tab_r = zeros(Float64, nbxi)

    # Compute phi_{nl}(r)
    dxi = 2.0/nbxi
    for ixi=1:nbxi

        R = _tab_R[ixi]
        r = R/b
        xi = (r^2-1)/(r^2+1)

        tab_R[ixi] = R 
        tab_r[ixi] = r 
        tab_xi[ixi] = xi

        tab_w[ixi] = dxi


        # n=0
        phi = 1.0/sqrt(1+r^2) # Initialize at m=0

        if (m >= 1)
            for l=1:m
                phi = (2*l-1)/(1+r^2) * phi
            end
        end
        tab_phinl[1, 1, ixi] = phi # phi_{0,m}(r)

        for l=m+1:m+3
            phi = (2*l-1)/(1+r^2) * phi
            tab_phinl[1, l-m+1, ixi] = phi # phi_{0,l}(r)
        end


        if (nmax >= 1)
            # n=1
            for l=m:m+3
                phi = (2*l+1) * (r^2-1)/(r^2+1) * tab_phinl[1, l-m+1, ixi]
                tab_phinl[2, l-m+1, ixi] = phi # phi_{1,l}(r)
            end
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                for l=m:m+3
                    phi = (2+(2*l-1)/n) * (r^2-1)/(r^2+1) * tab_phinl[n, l-m+1, ixi] - (1 + (2*l-1)/n) * tab_phinl[n-1, l-m+1, ixi]
                    tab_phinl[n+1, l-m+1, ixi] = phi # phi_{n,l}(r)
                end
            end
        end

    end

    
    # Compute dphi/dr
    tab_dphidr = zeros(Float64, nmax+1, 3, nbxi) # l=m,m+1,m+2
    for ixi=1:nbxi
        r = tab_r[ixi]

        for l=m:m+2

            # n=0
            dphidr = -r * tab_phinl[1, l-m+2, ixi]
            tab_dphidr[1, l-m+1, ixi] = dphidr

            if (nmax >= 1)
                # n=1
                dphidr = -r * (tab_phinl[2, l-m+2, ixi] - 2*tab_phinl[1, l-m+2, ixi])
                tab_dphidr[2, l-m+1, ixi] = dphidr
            end

            if (nmax >= 2)
                # n>=2
                for n=2:nmax 
                    dphidr = -r * (tab_phinl[n+1, l-m+2, ixi] - 2*tab_phinl[n, l-m+2, ixi] + tab_phinl[n-1, l-m+2, ixi])
                    tab_dphidr[n+1, l-m+1, ixi] = dphidr
                end
            end

        end

    end


    # Compute d2phi/dr2
    tab_d2phidr2 = zeros(Float64, nmax+1, 2, nbxi) # l=m,m+1
    for ixi=1:nbxi
        r = tab_r[ixi]

        for l=m:m+1

            # n=0
            phi = tab_phinl[1, l-m+2, ixi]
            dphidr = tab_dphidr[1, l-m+2, ixi]
            d2phidr2 = -phi - r*dphidr
            tab_d2phidr2[1, l-m+1, ixi] = d2phidr2

            if (nmax >= 1)
                # n=1
                phi0 = tab_phinl[1, l-m+2, ixi]
                phi1 = tab_phinl[2, l-m+2, ixi]
                dphidr_0 = tab_dphidr[1, l-m+2, ixi]
                dphidr_1 = tab_dphidr[2, l-m+2, ixi]
                d2phidr2 = - (phi1 - 2*phi0) - r * (dphidr_1 - 2*dphidr_0)
                tab_d2phidr2[2, l-m+1, ixi] = d2phidr2
            end

            if (nmax >= 2)
                # n>=2
                for n=2:nmax 
                    phi_n = tab_phinl[n+1, l-m+2, ixi]
                    phi_n1 = tab_phinl[n, l-m+2, ixi]
                    phi_n2 = tab_phinl[n-1, l-m+2, ixi]
                    dphidr_n = tab_dphidr[n+1, l-m+2, ixi]
                    dphidr_n1 = tab_dphidr[n, l-m+2, ixi]
                    dphidr_n2 = tab_dphidr[n-1, l-m+2, ixi]
                    d2phidr2 = - (phi_n - 2*phi_n1 + phi_n2) - r * (dphidr_n - 2*dphidr_n1 + dphidr_n2)
                    tab_d2phidr2[n+1, l-m+1, ixi] = d2phidr2

                end
            end

        end

    end



    # Compute mu
    tab_munl = zeros(Float64, nmax+1, nbxi) # Only l=m
    for ixi=1:nbxi
        r = tab_r[ixi]

        # n=0,1
        for n=0:min(1, nmax)
            mu = tab_phinl[n+1, 2, ixi]
            tab_munl[n+1, ixi] = mu
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                mu = tab_phinl[n+1, 2, ixi] - tab_phinl[n-1, 2, ixi]
                tab_munl[n+1, ixi] = mu
            end
        end

    end

    # Compute dmu/dr
    tab_dmudr = zeros(Float64, nmax+1, nbxi) # Only l=m
    for ixi=1:nbxi
        r = tab_r[ixi]

        # n=0,1
        for n=0:min(1, nmax)
            dmudr = tab_dphidr[n+1, 2, ixi]
            tab_dmudr[n+1, ixi] = dmudr
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                dmudr = tab_dphidr[n+1, 2, ixi] - tab_dphidr[n-1, 2, ixi]
                tab_dmudr[n+1, ixi] = dmudr
            end
        end

    end

    # Compute d2mu/dr2
    tab_d2mudr2 = zeros(Float64, nmax+1, nbxi) # Only l=m
    for ixi=1:nbxi
        r = tab_r[ixi]

        # n=0,1
        for n=0:min(1, nmax)
            d2mudr2 = tab_d2phidr2[n+1, 2, ixi]
            tab_d2mudr2[n+1, ixi] = d2mudr2
        end

        if (nmax >= 2)
            # n>=2
            for n=2:nmax
                d2mudr2 = tab_d2phidr2[n+1, 2, ixi] - tab_d2phidr2[n-1, 2, ixi]
                tab_d2mudr2[n+1, ixi] = d2mudr2
            end
        end

    end


    # I_{n} = (n+2m)(n+2m-1)(n+2m-2)...(n+3)(n+2)(n+1) / 2^(2m+1)

    # I_{n+1} = (n+1+2m)(n+1+2m-1)(n+1+2m-2)...(n+1+3)(n+1+2)(n+1+1) / 2^(2m+1)
    # I_{n+1} = (n+2m+1)(n+2m)(n+2m-1)...(n+4)(n+3)(n+2) / 2^(2m+1)

    # I_{n+1} = (n+2m+1) * I_{n} / (n+1)
    # I_{n+1} = (n+2m+1)/(n+1) * I_{n} 

    # I_{n} = (n+2m)/n * I_{n-1} 

    # I_{0} = (2m)(2m-1)(2m-2)...(3)(2)(1) / 2^(2m+1)
    # I_{0} = (2m)! / 2^(2m+1)

    tabIn = zeros(Float64, nmax+1) # I_n^m : n=0,1,...,nmax
    In = 0.5
    for k=1:2*m 
        In *= k/2
    end
    tabIn[1] = In # I_0^m

    for n=1:nmax
        In = (n+2*m)/n * In
        tabIn[n+1] = In
    end


    # Compute Unl
    tab_Unm = tables_basis.tab_Unm
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            phi = tab_phinl[n+1, 1, ixi] / sqrt(In)
            Unm = - sqrt(G/b) * r^m * phi
            tab_Unm[n+1, ixi] = Unm

        end

    end

    # Compute dUnl/dR
    tab_d_Unm_dR = tables_basis.tab_d_Unm_dR
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            phi = tab_phinl[n+1, 1, ixi] / sqrt(In)
            dphidr = tab_dphidr[n+1, 1, ixi] / sqrt(In)
            if (m==0)
                dUnldx = - sqrt(G/b) * dphidr
            else
                dUnldx = - sqrt(G/b) * (m*r^(m-1) * phi + r^m * dphidr)
            end
            tab_d_Unm_dR[n+1, ixi] = dUnldx/b

        end

    end

    # Compute d2Unl/dR2
    tab_d2_Unm_dR2 = tables_basis.tab_d2_Unm_dR2
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            phi = tab_phinl[n+1, 1, ixi] / sqrt(In)
            dphidr = tab_dphidr[n+1, 1, ixi] / sqrt(In)
            d2phidr2 = tab_d2phidr2[n+1, 1, ixi] / sqrt(In)
            if (m==0)
                d2Unldr2 = - sqrt(G/b) * d2phidr2
            elseif (m==1)
                d2Unldr2 = - sqrt(G/b) * (2*dphidr + r * d2phidr2)
            else
                d2Unldr2 = - sqrt(G/b) * (m*(m-1)*r^(m-2) * phi + 2*m*r^(m-1) * dphidr + r^m * d2phidr2)
            end
            tab_d2_Unm_dR2[n+1, ixi] = d2Unldr2/b^2

        end

    end

    # Compute Dnl
    tab_Dnm = tables_basis.tab_Dnm
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            mu = tab_munl[n+1, ixi] / sqrt(In)
            Dnm = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * r^m * mu
            tab_Dnm[n+1, ixi] = Dnm

        end

    end


    # Compute dDnl/dR
    tab_d_Dnm_dR = tables_basis.tab_d_Dnm_dR
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            mu = tab_munl[n+1, ixi] / sqrt(In)
            dmudr = tab_dmudr[n+1, ixi] / sqrt(In)
            if (m==0)
                dDnmdr = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * dmudr
            else
                dDnmdr = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (m*r^(m-1) * mu + r^m * dmudr)
            end
            tab_d_Dnm_dR[n+1, ixi] = dDnmdr/b

        end

    end


    # Compute d2Dnl/dR2
    tab_d2_Dnm_dR2 = tables_basis.tab_d2_Dnm_dR2
    for ixi=1:nbxi
        r = tab_r[ixi]

        for n=0:nmax 
            In = tabIn[n+1]
            mu = tab_munl[n+1, ixi] / sqrt(In)
            dmudr = tab_dmudr[n+1, ixi] / sqrt(In)
            d2mudr2 = tab_d2mudr2[n+1, ixi] / sqrt(In)
            if (m==0)
                d2Dnmdr2 = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * d2mudr2
            elseif (m==1)
                d2Dnmdr2 = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (2* dmudr + r * d2mudr2)
            else
                d2Dnmdr2 = 1.0/(2*pi) * 1.0/(sqrt(G) * b^(3/2)) * (m*(m-1)r^(m-2) * mu + 2*m*r^(m-1) * dmudr + r^m * d2mudr2)
            end
            tab_d2_Dnm_dR2[n+1, ixi] = d2Dnmdr2/b^2

        end

    end


    return nothing

end