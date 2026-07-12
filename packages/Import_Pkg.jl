using Pkg

Pkg.generate("LocalEnv")
Pkg.activate("LocalEnv")

Pkg.add(url="https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git", rev="aee748514907c8fbb7970efe416616586b111b49") # March 10th 2026
Pkg.add(url="https://github.com/JuliaStellarDynamics/DistributionFunctions.jl.git", rev="9f574cb193f5bed8cb6057f87d1cc8dee890e3aa") # July 11th 2026 : ktep/rotational_miyamoto
Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git", rev="a802d8c11116471084593bfa6cf5f7cb09e9ab50") # June 12th 2024
Pkg.add(url="https://github.com/JuliaStellarDynamics/FiniteHilbertTransform.jl.git", rev="b600e43f7743b37149c2bd77172fbc615155c1ef") # March 8th 2026
Pkg.add(url="https://github.com/JuliaStellarDynamics/LinearResponse.jl.git", rev="e6a89b3d14a6047e69634e958554b9e3b3a34dff") # March 12th 2026 : ktep/fix_MMat_2d

Pkg.add("ArgParse")
Pkg.add("HDF5")
Pkg.add("LaTeXStrings")
Pkg.add("LinearAlgebra")
Pkg.add("Plots")
Pkg.add("ProgressMeter")
Pkg.add("PolynomialRoots")
Pkg.add("HypergeometricFunctions")
Pkg.add("DSP")