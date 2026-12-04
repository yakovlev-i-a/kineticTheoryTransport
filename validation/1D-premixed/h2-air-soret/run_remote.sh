#!/usr/bin/env bash
# Two-stage run of the H2/air Soret validation on a remote 16-core host.
#
#   stage 1  warm-up: the Soret-off case (from the Cantera solution) runs
#            0 -> 1 ms.  The resulting state is the OpenFOAM steady flame.
#   stage 2  matched pair: the settled state is copied to both cases with the
#            same inlet velocity; the only difference is thermalDiffusion.
#            Both run 0.6 ms, the differential front motion is the Soret signal.
#
# Usage:  ./run_remote.sh [host]        (default host: t6)
set -euo pipefail

HOST=${1:-t6}
REMOTE=kt_run/soret
PACKAGE=$(cd "$(dirname "$0")" && pwd)

tar czf /tmp/soret_cases.tgz -C "$PACKAGE" \
    --exclude="processor*" --exclude="constant/polyMesh" openfoam-off openfoam-soret
scp -q /tmp/soret_cases.tgz "$HOST:~/$REMOTE/soret_cases.tgz"

cat > /tmp/run_soret.sh <<'EOS'
#!/bin/bash
source /opt/openfoam14/etc/bashrc
set -e
cd ~/kt_run/soret
tar xzf soret_cases.tgz

# ---- stage 1: warm-up (Soret off) ----------------------------------------
cd openfoam-off
blockMesh > log.blockMesh 2>&1
decomposePar -force > log.decomposePar 2>&1
mpirun -np 16 foamRun -parallel > log.foamRun 2>&1
T=$(ls -d [0-9]* | sort -g | tail -1)
echo "warm-up finished at $T"

# ---- stage 2: matched pair (same state, same U_in, only Soret differs) ----
cd ~/kt_run/soret
rm -rf pair && mkdir -p pair
for c in off on; do
    mkdir -p pair/$c
    cp -r openfoam-off/constant openfoam-off/system pair/$c/
    cp -r "openfoam-off/$T" pair/$c/0
done
sed -i 's/thermalDiffusion no/thermalDiffusion yes/' pair/on/constant/thermophysicalTransport
for c in off on; do
    sed -i 's/^endTime .*/endTime         0.0006;/; s/^writeInterval .*/writeInterval   250;/' \
        pair/$c/system/controlDict
done

for c in off on; do
    cd ~/kt_run/soret/pair/$c
    decomposePar -force > log.decomposePar 2>&1
    mpirun -np 16 foamRun -parallel > log.foamRun 2>&1
    reconstructPar > log.reconstructPar 2>&1
    touch DONE
done
EOS

scp -q /tmp/run_soret.sh "$HOST:~/kt_run/run_soret.sh"
ssh -o BatchMode=yes "$HOST" \
    "chmod +x ~/kt_run/run_soret.sh && cd ~/kt_run && setsid nohup ./run_soret.sh > log.soret 2>&1 < /dev/null &"
echo "launched on $HOST"
