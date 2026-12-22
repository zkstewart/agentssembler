#!/bin/bash
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Report which tools can be found. Missing required tools stop the run; missing optional ones disable the steps named.
fail=0
for v in AS_MINIMAP2 AS_SAMTOOLS AS_SEQKIT AS_BWA AS_SAMBLASTER; do
  t="${!v:-}"; if command -v "$t" >/dev/null 2>&1; then echo "ok       $v=$t"; else echo "MISSING  $v=$t"; fail=1; fi
done
for v in AS_JUICER_TOOLS AS_COMPLEASM AS_PLOT_PYTHON; do
  t="${!v:-}"; if [ -n "$t" ] && { command -v "$t" >/dev/null 2>&1 || [ -e "$t" ]; }; then echo "ok       $v=$t"; else echo "optional $v not set: the steps using it are skipped"; fi
done
if [ -n "${AS_COMPLEASM:-}" ]; then
  d=$(dirname "$AS_COMPLEASM")
  for t in miniprot hmmsearch; do if PATH="$PATH:$d" command -v "$t" >/dev/null 2>&1; then echo "ok       $t"; else echo "MISSING  $t, needed by compleasm"; fail=1; fi; done
fi
python3 -c "import numpy" || fail=1
# order_count.py (stage 09) compiles its search, so its absence is said now and not hours into the run
if [ "${AS_ORDER_METHOD:-count}" = count ]; then
  t=""; for x in "${CC:-}" gcc cc; do if [ -n "$x" ] && command -v "$x" >/dev/null 2>&1; then t=$x; break; fi; done
  if [ -n "$t" ]; then echo "ok       C compiler $t"; else echo "MISSING  a C compiler (gcc, cc or \$CC), needed by stage 09: environment.yml installs one, or set order_method: search"; fail=1; fi
fi
exit $fail
