#!/bin/bash

HAS_GAS=true        # Is there a gas component ?
HAS_STARS=true      # Is there a stellar component ?

G=1.0               # Gravitational constant
M=1.0               # Total mass of the system
a=1.0               # Characteristic length of the system
m=2                 # Azimuthal number
nmax=35             # Maximal radial number of the basis expansion


# Disk component
f_star=1.0          # Mass fraction of the stars in the disk
f_disk=1.0          # Mass fraction of the disk in the total system
eps=0.1             # Strength of the pressure component in the gas disk (eps=0 : no pressure; eps=1 : no gravity)
# eps0=0.1             # Strength of the pressure component in the gas disk (eps=0 : no pressure; eps=1 : no gravity)
nbxi=800            # Number of nodes for the xi-integration (radial integral)


# Stellar component
mM=30               # Anisotropy of the stellar thin disk (Miyamoto 1971)
alphaM=0.0          # Rotational parameter of the stellar thin disk (Miyamoto 1971)
n1max=20            # Number of resonance numbers
Ku=100              # Number of nodes for the u-Legendre integration (action integral). Also impact where the Legendre function calculation switch recursion algorithm from forward to backward
Kv=200              # Number of nodes for the v-integration (action integral)
Kw=200              # Number of nodes for the w-integration (angular Fourier transform)
VMAPN=2             # Exponent for v-mapping (1 is linear)
KuTruncation=10000  # Truncate Ku beyond this value
VERBOSE=1           # Verbosity
OVERWRITE=false     # If the quantities have already been pre-computed
ADAPTIVEKW=false    # Use Adaptative Kw depending on the eccentricity of each orbits


# Region of mode searching
growth_rate_min=0.01
growth_rate_max=3.0
pattern_speed_min=-3.0
pattern_speed_max=3.0


# Plotting of mode shape
Lmax=1.5 #2.0


cd ../code/total/

julia -t 12 Main.jl --gas ${HAS_GAS} --stars ${HAS_STARS} --G ${G} --M ${M} \
                    --a ${a} --m ${m} --nmax ${nmax} --f_star ${f_star} --f_disk ${f_disk} \
                    --eps ${eps} --nbxi ${nbxi} --mM ${mM} --alphaM ${alphaM} \
                    --n1max ${n1max} --Ku ${Ku} --Kv ${Kv} --Kw ${Kw} \
                    --VMAPN ${VMAPN} --KuTruncation ${KuTruncation} \
                    --VERBOSE ${VERBOSE} --OVERWRITE ${OVERWRITE} \
                    --ADAPTIVEKW ${ADAPTIVEKW} \
                    --growth_rate_min ${growth_rate_min} --growth_rate_max ${growth_rate_max} \
                    --pattern_speed_min ${pattern_speed_min} --pattern_speed_max ${pattern_speed_max} \
                    --Lmax ${Lmax}