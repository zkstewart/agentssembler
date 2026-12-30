#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Depth per unitig, for decision D01.
source "$AS_REPO/stages/lib.sh"
mkdir -p 04_copynumber
step 04_copynumber/depth.windows.tsv python3 "$S/unitig_depth.py" 02_ont_map/ont_vs_unitigs.paf.gz 00_inputs/unitigs.fasta.fai 04_copynumber/depth
# settings.raw_depth_early: depth of the raw reads too. Correction loses reads in satellite, where corrected reads cannot count copies (D01, D04, D14). Costs a raw
# mapping; the PAF goes, the table stays with the mappings of stage 02, so that a reset does not make it again. A table made elsewhere can be put there.
if has_raw && [ "${AS_RAW_DEPTH_EARLY:-false}" = "true" ] && [ ! -s 02_ont_map/raw.windows.tsv ]; then
  map_stream 02_ont_map/raw_vs_unitigs.paf.gz 00_inputs/unitigs.fasta -
  python3 "$S/unitig_depth.py" 02_ont_map/raw_vs_unitigs.paf.gz 00_inputs/unitigs.fasta.fai 02_ont_map/raw.part
  mv 02_ont_map/raw.part.unitigs.tsv 02_ont_map/raw.unitigs.tsv; mv 02_ont_map/raw.part.windows.tsv 02_ont_map/raw.windows.tsv; rm -f 02_ont_map/raw_vs_unitigs.paf.gz*
fi
step 04_copynumber/class_depth.tsv python3 "$S/class_depth.py" 04_copynumber/depth.windows.tsv 03_unitig_align/unitigs_self.paf.gz 04_copynumber/class_depth.tsv
