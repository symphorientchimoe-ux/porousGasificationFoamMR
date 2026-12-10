#!/bin/bash
# Prépare un cas Pham construit par construire_pham.py : maillage, régions, raffinement du lit (5 mm),
# ensembles, champs initiaux, découpage. À lancer dans le conteneur OpenFOAM 8 (avec le solveur dans PATH).
# Usage : bash preparer.sh DOSSIER_CAS [NP]
set -euo pipefail
CAS="$1"; NP="${2:-2}"
cd "$CAS"
rm -rf constant/polyMesh constant/*/polyMesh 0 processor* log.*
run() { local n=$1; shift; "$@" > "log.$n" 2>&1 || { echo "ÉCHEC $n"; tail -30 "log.$n"; exit 1; }; }
run blockMesh blockMesh
run topoSet topoSet
# zones des deux régions (comme V13 : constant/polyMesh/cellZonesSplit, splitMeshRegions -cellZonesFileOnly)
zone() {  # zone NOM : bloc cellZone à partir de constant/polyMesh/sets/NOM
    echo "$1"; echo "{"; echo "    type cellZone;"; echo "cellLabels List<label>"
    awk 'BEGIN{n=0} /^[0-9]+$/ && !n {n=1; print; next} n' "constant/polyMesh/sets/$1" | sed '/^}/,$d' | sed -n '1,/^)/p'
    echo ";"; echo "}"
}
{ printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class regIOobject;\n    location "constant/polyMesh";\n    object cellZonesSplit;\n}\n\n2\n(\n'
  zone fluidZone; zone solidZone; printf ')\n'; } > constant/polyMesh/cellZonesSplit
run split splitMeshRegions -cellZonesFileOnly cellZonesSplit -overwrite
for r in fluidZone solidZone; do
    run topoRaff_$r topoSet -region $r -dict system/topoSetDict.refineZ
    run refine_$r refineMesh -region $r -dict system/refineMeshDict -overwrite
done
# refineMesh -overwrite peut écrire le maillage raffiné dans 0/<région>/polyMesh : on le ramène dans constant/
for r in fluidZone solidZone; do
    if [ -f 0/$r/polyMesh/points ]; then rm -rf constant/$r/polyMesh; mv 0/$r/polyMesh constant/$r/polyMesh; fi
done
rm -rf 0
run topoFluide topoSet -region fluidZone
run topoGrille topoSet -region fluidZone -dict system/topoSetDict.grate
cp -r 0.orig 0
run setFields setFields -region fluidZone
foamDictionary system/decomposeParDict -entry numberOfSubdomains -set "$NP" > /dev/null
for r in fluidZone solidZone; do foamDictionary system/$r/decomposeParDict -entry numberOfSubdomains -set "$NP" > /dev/null; done
run decompose decomposePar -allRegions
run checkF checkMesh -region fluidZone
grep -E "cells:|Mesh OK|FAILED" log.checkF | head -5
echo "préparé : $(ls -d processor*/0 | tr '\n' ' ')"
