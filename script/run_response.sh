#!/bin/bash

HAS_GAS=true
HAS_STARS=false

G=1.0
m=2
nmax=15 # 35 # 15

# Gas component
ad=1.0
ab=0.1
ah=2.0
Md=1.0
Mb=0.0
Mh=0.0
eps=0.1
Gamma=1.333333334
nbxi=200

# Stellar component
bc=1.0
M=1.0
n1max=20
Ku=200
Kv=200
Kw=200
VMAPN=2
KuTruncation=1000
VERBOSE=1
OVERWRITE=false
ADAPTIVEKW=false


cd ../code/total/

julia -t 12 Main.jl --gas ${HAS_GAS} --stars ${HAS_STARS} --G ${G} --m ${m} \
                    --nmax ${nmax} --ad ${ad} --ab ${ad} --ah ${ad} \
                    --Md ${ad} --Mb ${ad} --Mh ${ad} --eps ${eps} \
                    --Gamma ${Gamma} --nbxi ${nbxi} --bc ${bc} --M ${M} \
                    --n1max ${n1max} --Ku ${Ku} --Kv ${Kv} --Kw ${Kw} \
                    --VMAPN ${VMAPN} --KuTruncation ${KuTruncation} \
                    --VERBOSE ${VERBOSE} --OVERWRITE ${OVERWRITE} \
                    --ADAPTIVEKW ${ADAPTIVEKW}