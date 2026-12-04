#!/bin/bash
# Full anchored-pair validation of the Soret term on a remote 16-core host.
#
# Stage 1  (settling, 1 ms each):
#   openfoam-off   from the Cantera solution without Soret, U_in = 2.297220 m/s
#   openfoam-soret from the Cantera solution with Soret,    U_in = 2.109708 m/s
#   Each front is anchored by its own Cantera flame speed, so it stays put.
#
# Stage 2  (measurement, 1.5 ms each):
#   the last time directory of each stage-1 run becomes 0/ of `anchored/{off,on}`
#   and the run continues to t = 0.0025 s.  The quasi-steady drift gives
#   S_L = U_in - dx_f/dt, and dS = S_L(off) - S_L(on) is the Soret effect.
#
# Usage:  scp this file to the host, run it there (or adapt the paths).
set -e
source /opt/openfoam14/etc/bashrc
cd ~/kt_run/soret
tar xzf soret_cases.tgz

# ---------- stage 1: settle both flames --------------------------------
for c in openfoam-off openfoam-soret; do
    cd ~/kt_run/soret/$c
    blockMesh > log.blockMesh 2>&1
    decomposePar -force > log.decomposePar 2>&1
    mpirun -np 16 foamRun -parallel > log.foamRun 2>&1
done

# ---------- stage 2: anchored continuation -----------------------------
cd ~/kt_run/soret
rm -rf anchored && mkdir -p anchored
for c in off on; do
    src=openfoam-$c; [ "$c" = on ] && src=openfoam-soret
    mkdir -p "anchored/$c"
    cp -r "$src/constant" "$src/system" "anchored/$c/"
    t=$(ls -d "$src"/[0-9]* | grep -v '/0$' | sort -g | tail -1)
    cp -r "$t" "anchored/$c/0"
    sed -i 's/^endTime .*/endTime         0.0025;/; s/^writeInterval .*/writeInterval   500;/' \
        "anchored/$c/system/controlDict"
done

for c in off on; do
    cd ~/kt_run/soret/anchored/$c
    decomposePar -force > log.decomposePar 2>&1
    mpirun -np 16 foamRun -parallel > log.foamRun 2>&1
    reconstructPar > log.reconstructPar 2>&1
    touch DONE
done
