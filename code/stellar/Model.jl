# Adapted from https://github.com/JuliaStellarDynamics/LinearResponse.jl/blob/v0.11.0/examples/MestelZang/MestelUnstable.jl


function stellar_model_setup_even()

    ##############################
    # Clutton-Brock (1972) basis
    ##############################

    basis = AstroBasis.CB72Basis(lmax=m,nradial=nbasis,G=G,rb=ac) 

    ##############################
    # Model Potential
    ##############################

    modelname = "Toomre_even"
    model = OrbitalElements.NumericalToomre(G=G, M=Mtot, bc=ac)
    
    # modelname = "ToomreAnalytic_even"
    # model = OrbitalElements.SemiAnalyticToomre(G=G, M=Mtot, bc=ac)

    ##############################
    # Outputs directories
    ##############################

    wmatdir="wmat_even/"
    gfuncdir="gfunc_even/"
    axidir = "xifunc_even/"
    modedir = "xifunc_even/"

    mkpath(wmatdir)
    mkpath(gfuncdir)
    mkpath(axidir)
    mkpath(modedir)

    #############################
    # Model : Lz-even DF
    ##############################

    distributionfunction = ToomreDisc(potential=model, mM=mM, G=G)
    dfname = "$(modelname)_m_$(mM)"
    isVanishing = distributionfunction.isVanishing
    println("isVanishingEven : $(isVanishing)")

    # distributionfunction = ToomreDisc(model, mM, G, false, true)
    # dfname = "$(modelname)_m_$(mM)"
    # isVanishing = distributionfunction.isVanishing
    # println("isVanishingEven : $(isVanishing)")

    # Parameter for thin-disc DF :
    # Does the DF vanishes smoothly for L<=0 (e.g., with F(L)->0 for L->0+ ) ?
    # isVanishing = true if it does 
    # isVanishing = false if it does not (e.g., it is smooth, and either even or odd w.r.t. Lz)
    # The Miyamoto (1971) DF is smooth and even, so this parameter is set to false
    # isVanishing = false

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
                                         isVanishing=isVanishing,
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


# TODO : rotating model
function stellar_model_setup_odd()

    ##############################
    # Clutton-Brock (1972) basis
    ##############################

    basis = AstroBasis.CB72Basis(lmax=m,nradial=nbasis,G=G,rb=ac) 

    ##############################
    # Model Potential
    ##############################
    
    modelname = "Toomre_odd"
    model = OrbitalElements.NumericalToomre(G=G, M=Mtot, bc=ac)

    ##############################
    # Outputs directories
    ##############################

    wmatdir="wmat_odd/"
    gfuncdir="gfunc_odd/"
    axidir = "xifunc_odd/"
    modedir = "xifunc_odd/"

    mkpath(wmatdir)
    mkpath(gfuncdir)
    mkpath(axidir)
    mkpath(modedir)

    #############################
    # Model : Lz-even DF
    ##############################

    distributionfunction = ToomreDiscOdd(potential=model, mM=mM, G=G)
    dfname = "$(modelname)_m_$(mM)"
    isVanishing = distributionfunction.isVanishing
    println("isVanishingOdd : $(isVanishing)")

    # df_even = ToomreDisc(potential=model, mM=mM, G=G)

    # aRot = 0.001 #0.005
    # distributionfunction = ToomreDiscSmoothOdd(df_even=df_even, a=aRot, Lc=1.0)
    # dfname = "$(modelname)_m_$(mM)"
    # isVanishing = distributionfunction.isVanishing
    # println("isVanishingOdd : $(isVanishing)")

    # Parameter for thin-disc DF :
    # Does the DF vanishes smoothly for L<=0 (e.g., with F(L)->0 for L->0+ ) ?
    # isVanishing = true if it does 
    # isVanishing = false if it does not (e.g., it is smooth, and either even or odd w.r.t. Lz)
    # The odd Miyamoto (1971) DF is smooth and odd, so this parameter is set to false
    # isVanishing = false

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
                                         isVanishing=isVanishing,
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