# LinearResponseDisk
Linear response of a disk with stars and gas



To install and use the LinearResponse package

julia -e 'using Pkg;
Pkg.add(url="https://github.com/JuliaStellarDynamics/DistributionFunctions.jl.git", rev="ktep/miyamoto");
Pkg.add(url="https://github.com/JuliaStellarDynamics/OrbitalElements.jl.git", rev="ktep/toomre_potential");
Pkg.add(url="https://github.com/JuliaStellarDynamics/AstroBasis.jl.git");
Pkg.add(url="https://github.com/JuliaStellarDynamics/FiniteHilbertTransform.jl.git");
Pkg.add(url="https://github.com/JuliaStellarDynamics/LinearResponse.jl.git", rev="v0.11.0")'


Ceci fonctionne:
julia -t 1 runlinearresponsePlummerROI.jl

Ceci ne fonctionne pas:
julia runlinearresponsePlummerROI.jl