# Adapted from https://github.com/JuliaStellarDynamics/LinearResponse.jl/blob/v0.11.0/examples/MestelZang/MestelUnstable.jl


function stellar_model_setup()

    ##############################
    # Clutton-Brock (1972) basis
    ##############################

    basis = AstroBasis.CB72Basis(lmax=m,nradial=nbasis,G=G,rb=bc) 

    ##############################
    # Model Potential
    ##############################

    # modelname = "Toomre"
    # model = OrbitalElements.NumericalToomre(G=G, M=M, bc=bc)
    
    modelname = "ToomreAnalytic"
    model = OrbitalElements.SemiAnalyticToomre(G=G, M=M, bc=bc)

    ##############################
    # Outputs directories
    ##############################

    wmatdir="wmat/"
    gfuncdir="gfunc/"
    axidir = "xifunc/"
    modedir = "xifunc/"

    mkpath(wmatdir)
    mkpath(gfuncdir)
    mkpath(axidir)
    mkpath(modedir)

    #############################
    # Model DF
    ##############################

    mDF = 4 #3 #2 #5 #1
    distributionfunction = ToomreDisc(model, mDF, G)
    dfname = "$(modelname)_m_$(mDF)"

    # Parameter for thin-disc DF :
    # Is the DF even w.r.t L, or does it vanishes smoothly for L<=0 (e.g., with F(L)->0 for L->0+ ) ?
    # isEven = true if the DF is even 
    # isEven = false if it vanishes smoothly for L<=0
    # The Miyamoto (1971) DF is even, so this parameter is set to true
    isEven = true

    #####
    # Parameters
    #####

    # OrbitalElements parameters
    EDGE = 0.01
    TOLECC = 0.01

    # Radii for frequency truncations
    rmin = 0.0
    rmax = Inf


    Orbitalparams = OrbitalElements.OrbitalParameters(;rmin=rmin,rmax=rmax,EDGE=EDGE,TOLECC=TOLECC)
    FHT = FiniteHilbertTransform.LegendreFHT(Ku)

    params = LinearResponse.LinearParameters(basis;Orbitalparams=Orbitalparams,
                                         isEven=isEven,
                                         Ω₀=frequency_scale(model),
                                         Ku=Ku,Kv=Kv,Kw=Kw,
                                         VMAPN=VMAPN,ADAPTIVEKW=ADAPTIVEKW,KuTruncation=KuTruncation,
                                         modelname=modelname,dfname=dfname,
                                         wmatdir=wmatdir,gfuncdir=gfuncdir,axidir=axidir,modedir=modedir,
                                         OVERWRITE=OVERWRITE,
                                         lharmonic=m,n1max=n1max,
                                         VERBOSE=VERBOSE)


    return model, FHT, basis, params, distributionfunction

end