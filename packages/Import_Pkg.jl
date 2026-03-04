using Pkg

Pkg.add(url="https://github.com/JuliaStellarDynamics/DistributionFunctions.jl.git", rev="ktep/miyamoto")
Pkg.add(url="https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git", rev="ktep/toomre_potential")
Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git")
Pkg.add(url="https://github.com/JuliaStellarDynamics/FiniteHilbertTransform.jl.git", rev="ktep/fix_multithreading")
Pkg.add(url="https://github.com/JuliaStellarDynamics/LinearResponse.jl.git", rev="ktep/fix_multithreading")

Pkg.add("ArgParse")
Pkg.add("HDF5")
Pkg.add("LaTeXStrings")
Pkg.add("LinearAlgebra")
Pkg.add("Plots")
Pkg.add("ProgressMeter")