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

include("../gas/Main.jl")
include("../stellar/Main.jl")


# main_gas()
main_stellar()