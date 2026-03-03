# Adapted from https://github.com/JuliaStellarDynamics/LinearResponse.jl/blob/v0.11.0/examples/MestelZang/MestelUnstable.jl

using OrbitalElements
using AstroBasis
using DistributionFunctions
using FiniteHilbertTransform
using LinearResponse
using HDF5



##############################
# Basis
##############################
const G  = 1.

# Clutton-Brock (1972) basis
const basisname = "CluttonBrock"
const rb = 1.
const lmax,nradial = 2,15 # Usually lmax corresponds to the considered harmonics lharmonic
const basis = AstroBasis.CB72Basis(lmax=lmax,nradial=nradial,G=G,rb=rb) 

##############################
# Model Potential
##############################
const modelname = "Toomre"

const M, bc = 1.,1., 1.
model = OrbitalElements.ToomrePotential(G=G, M=M, bc=bc)

##############################
# Outputs directories
##############################
const wmatdir="wmat/"
const gfuncdir="gfunc/"
const axidir = "xifunc/"
const modedir = "xifunc/"

mkpath(wmatdir)
mkpath(gfuncdir)
mkpath(axidir)
mkpath(modedir)

#############################
# Model DF
##############################
const mDF = 1

distributionfunction = ToomreDisc(model, mDF, G)

const dfname = "Toomre_m_"*string(mDF)

#####
# Parameters
#####
# OrbitalElements parameters
const EDGE = 0.01
const TOLECC = 0.01
# Radii for frequency truncations
const rmin = 0.2
const rmax = 20.0

const Orbitalparams = OrbitalElements.OrbitalParameters(;rmin=rmin,rmax=rmax,EDGE=EDGE,TOLECC=TOLECC)


const Ku = 200           # number of u integration sample points
const FHT = FiniteHilbertTransform.LegendreFHT(Ku)

const Kv = 200    # number of allocations is directly proportional to this
const Kw = 200    # number of allocations is insensitive to this (also time, largely?

const VMAPN = 2
const KuTruncation=1000

const lharmonic = 2
const n1max = 2  # maximum number of radial resonances to consider

####

const VERBOSE = 1
const OVERWRITE = false

####


const ADAPTIVEKW = false

params = LinearResponse.LinearParameters(basis;Orbitalparams=Orbitalparams,Ω₀=frequency_scale(model),
                                         Ku=Ku,Kv=Kv,Kw=Kw,
                                         VMAPN=VMAPN,ADAPTIVEKW=ADAPTIVEKW,KuTruncation=KuTruncation,
                                         modelname=modelname,dfname=dfname,
                                         wmatdir=wmatdir,gfuncdir=gfuncdir,axidir=axidir,modedir=modedir,
                                         OVERWRITE=OVERWRITE,
                                         lharmonic=lharmonic,n1max=n1max,
                                         VERBOSE=VERBOSE)