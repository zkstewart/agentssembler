"""Run the repeat sensitivity stress case with sixteen seeds."""
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[4]/"tests"))
from test_units import CountModel

print("seed", "accepted", "correct", "correct_sensitive", "wrong_sensitive", sep="\t")
for seed in range(1, 17):
    with tempfile.TemporaryDirectory() as d:
        decisions, audit = CountModel().repeat_case(d, seed)
        correct = {c for c, r in decisions.items() if r[3] == decisions["c000"][3]}
        accepted = {c for c, r in decisions.items() if c.startswith("r") and r[4] == "accepted"}
        sensitive = {r[0] for r in audit if r[8] == "1"}
        print(seed, len(accepted), len(correct & accepted), len(correct & sensitive), len(sensitive - correct), sep="\t")
