using Pkg 

Pkg.activate("../../packages/LocalEnv/")

using OrbitalElements
using AstroBasis
using DistributionFunctions
using FiniteHilbertTransform
using LinearResponse

using ArgParse
using Plots
using Plots.Measures
using LinearAlgebra
using LaTeXStrings
using ProgressMeter
using HDF5
using HypergeometricFunctions
using PolynomialRoots
using DSP # For unwrapping angles

using FastGaussQuadrature

include("Args.jl")
include("Multithreading.jl")
include("Tools.jl")
include("ComputeAlphaMax.jl") # TODO : Set alphaM to min(alpha_max, alphaM_read)

include("../gas/Gas.jl")
include("../stellar/Stellar.jl")

include("Radii.jl")
include("FindModes.jl")
include("ModeShape.jl")
include("SaveData.jl")
include("GenerateModes.jl")

include("FindModesRotation.jl")
include("ModeShapeRotation.jl")
include("GenerateModesRotation.jl")
include("DFShape.jl")
include("DFShapeRotation.jl")


const pos_threadid = get_pos_threadid()

println("Number of threads : $(Threads.nthreads())")


# generate_modes!()
compute_dominant_modes!()