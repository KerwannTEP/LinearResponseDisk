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


include("Args.jl")
include("Multithreading.jl")
include("Tools.jl")

include("../gas/GenerateModes.jl")
include("../stellar/GenerateModes.jl")


include("FindModes.jl")
include("ModeShape.jl")
include("SaveData.jl")
include("GenerateModes.jl")


const pos_threadid = get_pos_threadid()


generate_modes!()