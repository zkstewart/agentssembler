# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Sourced by every stage. The driver exports AS_* from the config and from recorded decisions.
set -euo pipefail
cd "$AS_WORK"
S="$AS_REPO/scripts"
export PATH="$(dirname "$AS_MINIMAP2"):$(dirname "$AS_SAMTOOLS"):$(dirname "$AS_SEQKIT"):$PATH"
# compleasm finds miniprot and hmmsearch on PATH, so its own environment has to be there too.
if [ -n "${AS_COMPLEASM:-}" ]; then export PATH="$PATH:$(dirname "$AS_COMPLEASM")"; fi
log() { echo "[$(date +%H:%M:%S)] $*"; }
need() { for f in "$@"; do [ -s "$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }; done; }
# Stops the stage when free space where the work lives falls below the limit. A full disk can crash a machine.
guard() { local f; f=$(df -B1G "$AS_GUARD_PATH" | awk 'NR==2{print $4}'); [ "$f" -ge "$AS_MIN_FREE_GB" ] || { echo "ERROR: only $f GB free on $AS_GUARD_PATH (limit $AS_MIN_FREE_GB)" >&2; exit 3; }; }
# step OUTPUT command...: skip when OUTPUT exists. Long mappings write to .part and rename, so a partial file never counts.
# To use outputs mapped elsewhere (an HPC, say), put them in place and the step is skipped.
# A failed command's partial output is moved to OUTPUT.failed: left in place, the next run would skip the step and build on it.
step() {
  local o="$1"; shift
  if [ -s "$o" ]; then log "skip, exists: $o"; return 0; fi
  log "run: $o"; local rc=0; "$@" || rc=$?
  if [ "$rc" -ne 0 ]; then [ -e "$o" ] && mv "$o" "$o.failed"; echo "ERROR: step failed with exit $rc: $o" >&2; exit "$rc"; fi
  need "$o"
}
# minimap2 cuts a target over -I bases (8G unless told) into parts and maps to each as if it were alone: a read then has a primary alignment, with
# a good MAPQ, in every part, and nothing is said. So the whole target is always one index, whatever its size (test_minimap2_one_index).
ONE_INDEX=(-I 1000G)
# map_paf OUT.paf.gz minimap2-args...: a guarded mapping that writes OUT only when complete
# A kept mapping (`keep` in stages.py) survives a reset without --remap. OUT.target holds the checksum of the sequence it was mapped to, so
# a kept mapping whose target has since changed stops the stage instead of being reused. Mappings made before this have no OUT.target:
# for those the names and lengths of the targets in the first 200,000 lines of a PAF have to be those of the sequence.
target_sum() { md5sum < "$1" | cut -d' ' -f1; }
check_target() { # OUT TARGET
  [ -s "$1.target" ] && [ -f "$2" ] && [ "$(target_sum "$2")" != "$(cat "$1.target")" ] && {
    echo "ERROR: $1 was mapped to an earlier $2. Reset with --remap so it is made again." >&2; exit 4; }
  case "$1" in *.paf.gz) if [ ! -s "$1.target" ] && [ -s "$1" ] && [ -f "$2" ]; then
    local f="$2" x; if [ -s "$2.fai" ] && [ ! "$2" -nt "$2.fai" ]; then f="$2.fai"; fi
    x=$({ gzip -cd "$1" 2>/dev/null || true; } | awk -F'\t' -v fai="$([ "$f" = "$2" ] || echo 1)" 'NR==FNR {if (fai) L[$1]=$2; else if (/^>/) {split(substr($0,2),a,/[ \t]/); c=a[1]; L[c]=0} else L[c]+=length($0); next}
      FNR>200000 {exit} NF>11 && L[$6]!=$7 {print $6; exit}' "$f" -)
    [ -z "$x" ] || { echo "ERROR: $1 was mapped to an earlier $2: $x is not there, or has another length. Reset with --remap so it is made again." >&2; exit 4; }; fi;; esac
  return 0
}
map_paf() {
  local o="$1"; shift; local t="${@: -2:1}"
  [ -s "$o" ] && { check_target "$o" "$t"; log "skip, exists: $o"; return 0; }
  guard; log "map: $o"
  "$AS_MINIMAP2" "${ONE_INDEX[@]}" "$@" 2> "$o.log" | gzip -1 > "$o.part" &
  local p=$!
  while kill -0 $p 2>/dev/null; do
    local f; f=$(df -B1G "$AS_GUARD_PATH" | awk 'NR==2{print $4}')
    if [ "$f" -lt "$AS_MIN_FREE_GB" ]; then kill $p; pkill -P $$ minimap2 || true; echo "ERROR: disk guard stopped $o" >&2; exit 3; fi
    sleep 30
  done
  wait $p; gzip -t "$o.part"; mv "$o.part" "$o"
  if [ -f "$t" ]; then target_sum "$t" > "$o.target"; fi
}
agp2fa() { python3 "$S/agp_to_fasta.py" "$1" "$2" "$3.part"; mv "$3.part" "$3"; "$AS_SAMTOOLS" faidx "$3"; }
# has_rows FILE: true when an edit file holds more than comments
has_rows() { [ -s "$1" ] && grep -qv '^#' "$1"; }
collapsed() { [ "$AS_COLLAPSED" = "true" ]; }
has_ref() { [ -n "${AS_REFERENCE:-}" ]; }
hic_rescue() { [ "${AS_HIC_RESCUE:-false}" = "true" ]; }
# settings.allele_clip: allele alignments that run into a trimmed overlap are cut to the kept sequence, not dropped (allele_table.py, stages 05 and 06)
CLIP=(); [ "${AS_ALLELE_CLIP:-false}" = "true" ] && CLIP=(--clip)
# compleasm gene copies on the unitigs (stage 01), when compleasm is set: evidence for how many genes a decision gains or loses
GENES="01_genes/${AS_LINEAGE:-none}/full_table_busco_format.tsv"
has_genes() { [ -s "$AS_WORK/$GENES" ]; }
# Unitig-level files as the stages from 06 on read them. When D04 cut unitigs (inside breaks, split_unitigs.py), stage 06 writes
# copies with the pieces in place of each cut unitig to 12_broken/unitigs/, and every later reader takes those; otherwise the originals.
# Stage 06 calls this again after cutting: the originals hold no unitig of the pieces' names.
unitig_files() {
  local d=12_broken/unitigs
  if [ -s 12_broken/unitig_cuts.tsv ]; then
    UFA=$d/unitigs.fasta; UGFA=$d/unitigs.gfa; USELF=$d/unitigs_self.paf.gz; UREF=$d/unitigs_vs_ref.paf.gz
    UCN=$d/copy_number.tsv; UDEPTH=$d/depth.unitigs.tsv; if [ -s "$d/genes.tsv" ]; then GENES=$d/genes.tsv; fi
  else
    UFA=00_inputs/unitigs.fasta; UGFA=00_inputs/unitigs.gfa; USELF=03_unitig_align/unitigs_self.paf.gz; UREF=03_unitig_align/unitigs_vs_ref.paf.gz
    UCN=04_copynumber/copy_number.tsv; UDEPTH=04_copynumber/depth.unitigs.tsv
  fi
  # chain ends that meet at a unitig cut (cut_links.py): one unitig in the graph, joined with no overlap
  CL=""; if [ -s 12_broken/cut_links.tsv ]; then CL="--cutLinks 12_broken/cut_links.tsv"; fi
}
unitig_files
# Hub cores (hub_cores.py) are for ploidy 2 and up; cuts inside a unitig only at ploidy 2 (a shared core is copied to both haplotypes, and
# above 2 hic_group.py's dosage call cannot see the arm-core links; group_joint.py's does, on made-up genomes only). Stage 06 refuses D04
# inside breaks at any other ploidy.
hubs_on() { collapsed && [ "${AS_PLOIDY:-2}" -ge 2 ]; }
NOINSIDE=""; if [ "${AS_PLOIDY:-2}" != 2 ]; then NOINSIDE="--noInside"; fi
has_raw() { [ -n "${AS_RAW_READS:-}" ]; }
# raw_kind FILE: sam for BAM, CRAM or SAM (by extension); otherwise fastq or fasta, from the first character, gzipped or not
raw_kind() {
  case "$1" in
    *.bam|*.cram|*.sam) echo sam ;;
    *) local c; c=$(gzip -cdf -- "$1" 2>/dev/null | head -c1 || true); if [ "$c" = "@" ]; then echo fastq; else echo fasta; fi ;;
  esac
}
# raw_records FILE [IDS]: id, sequence and mean Q per read, tab-separated; only the reads named in IDS when given.
# Q is the qs:f tag of a BAM, the mean error probability of a FASTQ as a Phred score, and NA when unknown.
_raw_pick() { if [ -n "$2" ]; then "$AS_SEQKIT" grep -j 4 -f "$2" "$1"; else "$AS_SEQKIT" seq -j 4 "$1"; fi; }
raw_records() {
  local f="$1" ids="${2:-}"
  case "$(raw_kind "$f")" in
    sam) "$AS_SAMTOOLS" view -@ 2 ${ids:+-N "$ids"} "$f" | awk -F'\t' 'BEGIN{OFS="\t"} {q="NA"; for(i=12;i<=NF;i++) if($i~/^qs:f:/){q=substr($i,6); break}; print $1,$10,q}' ;;
    fastq) _raw_pick "$f" "$ids" | "$AS_SEQKIT" fx2tab -i -Q -q ;;
    fasta) _raw_pick "$f" "$ids" | "$AS_SEQKIT" fx2tab -i -Q | awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$2,"NA"}' ;;
  esac
}
# Raw reads (stages 10 and 13). Reads >= 5 kb are streamed to minimap2: a raw FASTA is never written.
stream() { # stream TAB|- : FASTA of reads >= 5 kb to stdout
  local tab="$1" b RAWS; IFS=: read -r -a RAWS <<< "$AS_RAW_READS"; for b in "${RAWS[@]}"; do raw_records "$b"; done | awk -F'\t' -v tab="$tab" 'BEGIN{OFS="\t"; if(tab!="-") cmd="gzip -1 > " tab}
    {l=length($2); if(tab!="-") print $1,l,$3 | cmd; if(l>=5000) print ">"$1"\n"$2}'
}
map_stream() { # OUT target tab
  local o="$1" t="$2" tab="$3"; [ -s "$o" ] && { check_target "$o" "$t"; log "skip, exists: $o"; return 0; }
  guard; log "stream map: $o"
  stream "$tab" | "$AS_MINIMAP2" "${ONE_INDEX[@]}" -x "$AS_RAW_PRESET" -t "$AS_THREADS" --secondary=no "$t" - 2> "$o.log" | gzip -1 > "$o.part" &
  local p=$! f
  while kill -0 $p 2>/dev/null; do f=$(df -B1G "$AS_GUARD_PATH" | awk 'NR==2{print $4}'); if [ "$f" -lt "$AS_MIN_FREE_GB" ]; then kill $p; pkill -P $$ || true; echo "ERROR: disk guard" >&2; exit 3; fi; sleep 30; done
  wait $p; gzip -t "$o.part"; mv "$o.part" "$o"; target_sum "$t" > "$o.target"
}
# per-haplotype list, from the scaffold names in an AGP
# other_haps H HAPS...: a regex for scaffold names of every haplotype but H (_h2$|_h3$). With no other haplotype (ploidy 1) it is ^$,
# which matches no name: an empty pattern would match every name and drop them all.
other_haps() { local h=$1 o; shift; o=$(printf '%s\n' "$@" | { grep -vx "$h" || true; } | sed 's/^/_/;s/$/$/' | paste -sd'|'); echo "${o:-^\$}"; }
haps_of() { awk -F'\t' '$1!~/^#/{n=split($1,a,"_"); if(a[n]~/^h[0-9]+$/)print a[n]}' "$1" | sort -uV; }
