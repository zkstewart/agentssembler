#!/usr/bin/env python3
'''
Run a copy of the adopted 14Q044 build to D12, recording each decision the run stops for as the adopted build did.
The adopted build's later decisions (D16, D11, D18) are reason-only (set: null), so each is recorded with no --set.
Stops at D12 without recording it, so that stage 15's outputs can be compared.
Usage: replay.py CLI WORK
'''
import subprocess, sys
cli, work = sys.argv[1], sys.argv[2]
REASON = "Replaying the adopted build's decision unchanged, for the main against count-model default-path comparison (count model round 13). Not a curation decision."
for _ in range(20):
    r = subprocess.run([sys.executable, cli, "run", work], capture_output=True, text=True)
    print(r.stdout, flush=True)
    if r.returncode:
        print(r.stderr, flush=True); sys.exit(1)
    stops = [l for l in r.stdout.splitlines() if l.startswith("STOP: decision needed")]
    if not stops: print("REPLAY: no decision needed; run complete"); break
    ids = stops[-1].split(":")[-1].replace(" ", "").split(",")
    if "D12" in ids or "D13" in ids: print("REPLAY: stopped at", ",".join(ids)); break
    for d in ids:
        x = subprocess.run([sys.executable, cli, "decide", work, d, "--by", "agent", "--reason", REASON], capture_output=True, text=True)
        print(f"REPLAY: recorded {d}\n{x.stdout}{x.stderr}", flush=True)
        if x.returncode: sys.exit(1)
