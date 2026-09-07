using Pkg

Pkg.generate("LocalEnv")
Pkg.activate("LocalEnv")

Pkg.add(url="https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git", rev="aee748514907c8fbb7970efe416616586b111b49") # March 10th 2026
Pkg.add(url="https://github.com/JuliaStellarDynamics/DistributionFunctions.jl.git", rev="575060a8418610255036d92a098f0651f6455bb4") # July 28th 2026 : ktep/rotational_miyamoto
Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git", rev="a802d8c11116471084593bfa6cf5f7cb09e9ab50") # June 12th 2024
Pkg.add(url="https://github.com/JuliaStellarDynamics/FiniteHilbertTransform.jl.git", rev="b600e43f7743b37149c2bd77172fbc615155c1ef") # March 8th 2026
Pkg.add(url="https://github.com/JuliaStellarDynamics/LinearResponse.jl.git", rev="577aad75835f5af3e8f8be27572b7867400f2c36") # September 7th 2026 : ktep/fix_MMat_2d

Pkg.add("ArgParse")
Pkg.add("HDF5")
Pkg.add("LaTeXStrings")
Pkg.add("LinearAlgebra")
Pkg.add("Plots")
Pkg.add("ProgressMeter")
Pkg.add("PolynomialRoots")
Pkg.add("HypergeometricFunctions")
Pkg.add("DSP")