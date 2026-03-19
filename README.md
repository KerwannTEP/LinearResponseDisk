# LinearResponseDisk
Linear response of a disk with stars and gas.

## Aim of the code

This code aims to compute the unstable mode of a coupled gas-star galactic system. The gas component is made of a thin Kuzmin-Toomre galactic disc, which is influenced by the presence of two Toomre sphere potential modeling a central bulge and a surrounding dark matter halo. The stellar component describes a thin Kuzmin-Toomre galactic disc.

The velocity anisotropy of the stellar thin disc is parameterised by the two-parameter [Miyamoto (1971)](https://ui.adsabs.harvard.edu/abs/1971PASJ...23...21M/abstract) distribution function, even with respect to $L_{\mathrm{z}}$,  through a single positive integer parameter $m_{\mathrm{M}}$. The $m_{\mathrm{M}}=0$ case corresponds to the isotropic disc, whereas the $m_{\mathrm{M}}=\infty$ case corresponds to a disc composed only of circular orbits.

This repository makes use of the Julia Language  (see [Bezanson et al. 2017](https://doi.org/10.1137/141000671)), whose repository is located at [JuliaLang](https://github.com/JuliaLang/julia/tree/master).

## Installation

Install Julia by following the instructions at [julialang.org/downloads/](https://julialang.org/downloads/).

To invoke Julia in the Terminal, you need to make sure that the julia command-line program is in your `PATH`. See [here](https://julialang.org/downloads/platform/#optional_add_julia_to_path) for detailed instructions.

On MacOS, we may have to create a link in `/usr/local/bin`.

## Packages

Open the terminal in the folder `packages` and type

```
julia Import_pkg.jl
```

to install the following packages:

- `DistributionFunctions`
- `OrbitalElements`
- `AstroBasis`
- `FiniteHilbertTransform`
- `LinearResponse`
- `ArgParse`
- `HDF5`
- `LaTeXStrings`
- `LinearAlgebra`
- `Plots`
- `ProgressMeter`
- `HypergeometricFunctions`
- `PolynomialRoots`
- `DSP`

The first five packages are part of the [JuliaStellarDynamics](https://github.com/JuliaStellarDynamics) package. The branches we require are given in the `Import_pkg.jl`.

> [!IMPORTANT]
> DO NOT INTERRUPT THE DOWNLOADING OF THE PACKAGES !!!!

## Local Julia environment

You may create a local Julia environment by following the instructions at [https://jkrumbiegel.com/pages/2022-08-26-pkg-introduction/](https://jkrumbiegel.com/pages/2022-08-26-pkg-introduction/).

You may create a local environment called `LocalEnv` by following the next instructions. First, open `Julia` on the console.

```
module load julia/1.12.3
julia
```

Then, open the Pkg mode and create the local environment

```
julia> ]
(@v1.12) pkg> generate LocalEnv
```


You may import packages within that local environment by following the instructions at [https://pkgdocs.julialang.org/v1/environments/](https://pkgdocs.julialang.org/v1/environments/).

First, go to the folder containing `LocalEnv/` and open Julia. Then, add the packages (here, `SpecialFunctions`) in Pkg mode after activating the local environment.

```
julia> ]
(@v1.12) pkg> activate LocalEnv
(LocalEnv) pkg> add SpecialFunctions
```

You may also deactivate the local environment by writing in Pkg mode

```
(LocalEnv) pkg> activate
```

Alternatively, you may activate the local environment without having to switch to Pkg mode by writing 

```
julia> using Pkg; Pkg.activate("LocalEnv")
```

Similarly, deactivating the local environment can by done through the line

```
julia> using Pkg; Pkg.activate()
```

## Computing the unstable modes

To compute the list of the unstable modes of the galaxy model, you need to open the bash script `run_response.sh`, which is located in `script/`. You can also find in that file a detailed list of all the parameters of the model.

Running the command

```
bash run_response.sh
```

will create a `data/` folder in the `code/total/` folder, which contains a list of figures and a binary HDF5 file regrouping the parameters of the model and the list of unstable modes.