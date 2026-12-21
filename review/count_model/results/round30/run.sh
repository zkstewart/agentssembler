#!/bin/bash
# Round 30. Usage: bash run.sh INPUT_DIRECTORY ASSEMBLY.fa UNITIG_SUBSET.fa READS.fa NEW_DIRECTORY
# Run from the directory that contains the round 30 scripts.
set -euo pipefail
inputs=$1
out=$5
mkdir "$out"
python3 targets.py "$inputs" "$3" "$2" "$out/targets"
python3 controls.py "$out/targets" > "$out/control.fa"
for sample in control actual; do
    queries=$4
    if [ "$sample" = control ]; then queries=$out/control.fa; fi
    if [ "$queries" = "-" ]; then continue; fi
    d=$out/$sample
    mkdir "$d"
    for mode in upstream downstream connector; do
        "${MINIMAP2:-minimap2}" -x lr:hq -c --eqx -t 4 --secondary=yes -N 20 -p 0.3 \
            "$out/targets/$mode.fa" "$queries" > "$d/$mode.paf" 2> "$d/$mode.log"
    done
    python3 score.py "$inputs" "$out/targets" "$d" > "$d/summary.tsv"
    check=()
    if [ "$sample" = control ]; then check=(--control); fi
    python3 verify.py "$inputs" "$out/targets" "$queries" "$d" "${check[@]}"
done
