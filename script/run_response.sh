#!/bin/bash

HAS_GAS=false       # Is there a gas component ?
HAS_STARS=true      # Is there a stellar component ?

G=1.0               # Gravitational constant
m=2                 # Azimuthal number
nmax=25 #35         # Maximal radial number of the basis expansion


# Gas component
ad=1.0              # Characteristic length of the gas disk
ab=0.1              # Characteristic length of the gas bulge
ah=2.0              # Characteristic length of the gas halo
Md=1.0              # Total mass of the gas disk
Mb=0.0              # Total mass of the gas bulge
Mh=0.0              # Total mass of the gas halo
eps=0.1             # Strength of the pressure component (eps=0 : no pressure; eps=1 : no gravity for a disk-only gas-only model)
Gamma=1.333333334   # Polytropic index exponent for the gas
nbxi=200            # Number of nodes for the xi-integration (radial integral)


# Stellar component
bc=1.0              # Characteristic length of the stellar disk
M=1.0               # Total mass of the stellar disk
mM=4                # Anisotropy of the stellar thin disk (Miyamoto 1971)
alphaM=0.0          # Rotational parameter of the stellar thin disk (Miyamoto 1971)
M=1.0               # Total mass of the stellar disk
n1max=20            # Number of resonance numbers
Ku=100              # Number of nodes for the u-Legendre integration (action integral). Also impact where the Legendre function calculation switch recursion algorithm from forward to backward
Kv=200              # Number of nodes for the v-integration (action integral)
Kw=200              # Number of nodes for the w-integration (angular Fourier transform)
VMAPN=2             # Exponent for v-mapping (1 is linear)
KuTruncation=10000  # Truncate Ku beyond this value
VERBOSE=1           # Verbosity
OVERWRITE=false     # If the quantities have already been pre-computed
ADAPTIVEKW=false    # Use Adaptative Kw depending on the eccentricity of each orbits


cd ../code/total/

julia -t 12 Main.jl --gas ${HAS_GAS} --stars ${HAS_STARS} --G ${G} --m ${m} \
                    --nmax ${nmax} --ad ${ad} --ab ${ab} --ah ${ah} \
                    --Md ${Md} --Mb ${Mb} --Mh ${Mh} --eps ${eps} \
                    --Gamma ${Gamma} --nbxi ${nbxi} --bc ${bc} --M ${M} \
                    --mM ${mM} --alphaM ${alphaM} \
                    --n1max ${n1max} --Ku ${Ku} --Kv ${Kv} --Kw ${Kw} \
                    --VMAPN ${VMAPN} --KuTruncation ${KuTruncation} \
                    --VERBOSE ${VERBOSE} --OVERWRITE ${OVERWRITE} \
                    --ADAPTIVEKW ${ADAPTIVEKW}