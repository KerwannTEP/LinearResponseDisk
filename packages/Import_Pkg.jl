using Pkg

Pkg.add(url="https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git")
# Pkg.add(url="https://github.com/JuliaStellarDynamics/DistributionFunctions.jl.git")
Pkg.add(url="https://github.com/JuliaStellarDynamics/DistributionFunctions.jl.git", rev="ktep/rotational_miyamoto")
Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git")
Pkg.add(url="https://github.com/JuliaStellarDynamics/FiniteHilbertTransform.jl.git")
# Pkg.add(url="https://github.com/JuliaStellarDynamics/LinearResponse.jl.git", rev="v0.11.0")
Pkg.add(url="https://github.com/JuliaStellarDynamics/LinearResponse.jl.git", rev="ktep/fix_MMat_2d")

Pkg.add("ArgParse")
Pkg.add("HDF5")
Pkg.add("LaTeXStrings")
Pkg.add("LinearAlgebra")
Pkg.add("Plots")
Pkg.add("ProgressMeter")
Pkg.add("PolynomialRoots")
Pkg.add("HypergeometricFunctions")
Pkg.add("DSP")