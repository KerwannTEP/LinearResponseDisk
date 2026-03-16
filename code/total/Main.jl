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
using DelimitedFiles


include("Args.jl")
include("Multithreading.jl")
include("Tools.jl")

include("../gas/Gas.jl")
include("../stellar/Stellar.jl")


include("FindModes.jl")
include("ModeShape.jl")
include("SaveData.jl")
include("GenerateModes.jl")


const pos_threadid = get_pos_threadid()


# generate_modes!()
compute_dominant_modes!()