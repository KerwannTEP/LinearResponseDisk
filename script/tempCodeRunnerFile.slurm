#!/bin/bash
#SBATCH --job-name=gas_stars_scan
#SBATCH --output=logs/map_dom_mode_%j.out
#SBATCH --error=logs/map_dom_mode_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --constraint=hasnogpu
#SBATCH --time=48:00:00


module purge
module load julia/1.11.3


export OPENBLAS_NUM_THREADS=1
export OPENBLAS_DYNAMIC=0

export OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK


HAS_GAS=true        # Is there a gas component ?
HAS_STARS=true      # Is there a stellar component ?

G=1.0               # Gravitational constant
M=1.0               # Total mass of the system
a=1.0               # Characteristic length of the system
m=2                 # Azimuthal number
nmax=45             # Maximal radial number of the basis expansion


# Disk component
eps0=0.1            # Strength of the pressure component in the gas disk (eps=0 : no pressure; eps=1 : no gravity)
nbxi=100            # Number of nodes for the xi-integration (radial integral)


# Stellar component
mM=30               # Anisotropy of the stellar thin disk (Miyamoto 1971)
alphaM=0.0          # Rotational parameter of the stellar thin disk (Miyamoto 1971)
n1max=20            # Number of resonance numbers
Ku=100              # Number of nodes for the u-Legendre integration (action integral). Also impact where the Legendre function calculation switch recursion algorithm from forward to backward
Kv=200              # Number of nodes for the v-integration (action integral)
Kw=200              # Number of nodes for the w-integration (angular Fourier transform)
VMAPN=2             # Exponent for v-mapping (1 is linear)
KuTruncation=10000  # Truncate Ku beyond this value
VERBOSE=-1          # Verbosity
OVERWRITE=false     # If the quantities have already been pre-computed
ADAPTIVEKW=false    # Use Adaptative Kw depending on the eccentricity of each orbits


# Region of mode searching
growth_rate_min=0.01
growth_rate_max=3.0
pattern_speed_min=-3.0
pattern_speed_max=3.0


# Plotting of mode shape
Lmax=2.0


PATH_TO_CODE=/path/to/LinearResponseDisk/code/total/
CODE=Main.jl

PATH_TO_POST=/path/to/LinearResponseDisk/post_treatment/
POST=GatherData.jl

cd ${PATH_TO_CODE}


# Parameter ranges
f_star_min=0.00001
f_star_max=0.99999
f_disk_min=0.00001
f_disk_max=0.99999

nstar=30
ndisk=30


for ((j=0; j<ndisk; j++)); do
    f_disk=$(awk "BEGIN {print $f_disk_min + $j*($f_disk_max-$f_disk_min)/($ndisk-1)}")

    for ((i=0; i<nstar; i++)); do
        f_star=$(awk "BEGIN {print $f_star_min + $i*($f_star_max-$f_star_min)/($nstar-1)}")

        echo "Running with f_star=$f_star f_disk=$f_disk"

        julia -t ${SLURM_CPUS_PER_TASK} ${PATH_TO_CODE}${CODE} \
            --gas ${HAS_GAS} --stars ${HAS_STARS} \
            --G ${G} --M ${M} \
            --a ${a} --m ${m} --nmax ${nmax} \
            --f_star ${f_star} --f_disk ${f_disk} \
            --eps0 ${eps0} --nbxi ${nbxi} \
            --mM ${mM} --alphaM ${alphaM} \
            --n1max ${n1max} --Ku ${Ku} --Kv ${Kv} --Kw ${Kw} \
            --VMAPN ${VMAPN} --KuTruncation ${KuTruncation} \
            --VERBOSE ${VERBOSE} --OVERWRITE ${OVERWRITE} \
            --ADAPTIVEKW ${ADAPTIVEKW} \
            --growth_rate_min ${growth_rate_min} --growth_rate_max ${growth_rate_max} \
            --pattern_speed_min ${pattern_speed_min} --pattern_speed_max ${pattern_speed_max} \
            --Lmax ${Lmax}

    done
done


cd ${PATH_TO_POST}

julia ${PATH_TO_POST}${POST} --eps0 ${eps0} --m ${m} --mM ${mM} --alphaM ${alphaM}

