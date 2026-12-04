#!/usr/bin/env bash
# Ship the two cases + run_anchored.sh to a 16-core host and launch the run.
#
#   ./launch_anchored.sh [host]        (default host: t6)
#
# The remote layout is ~/kt_run/soret/{openfoam-off,openfoam-soret} plus the
# runner; results land in ~/kt_run/soret/anchored/{off,on}.
set -euo pipefail

HOST=${1:-t6}
PACKAGE=$(cd "$(dirname "$0")" && pwd)

tar czf /tmp/soret_cases.tgz -C "$PACKAGE" \
    --exclude="processor*" --exclude="constant/polyMesh" \
    --exclude="run2" --exclude="run_anchored" \
    openfoam-off openfoam-soret

ssh -o BatchMode=yes "$HOST" "mkdir -p ~/kt_run/soret"
scp -q /tmp/soret_cases.tgz "$HOST:~/kt_run/soret/soret_cases.tgz"
scp -q "$PACKAGE/run_anchored.sh" "$HOST:~/kt_run/run_anchored.sh"
ssh -o BatchMode=yes "$HOST" \
    "chmod +x ~/kt_run/run_anchored.sh && cd ~/kt_run && setsid nohup ./run_anchored.sh > log.anchored 2>&1 < /dev/null &"
echo "launched on $HOST"
