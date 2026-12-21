"""Create error-free control reads. Each path supplies one oriented molecule of each size class."""
from pathlib import Path
import sys
from score import joins
from targets import orient, fasta


def controls(panel):
    targets = joins(panel)
    for name, seq in fasta(panel/"upstream.fa"):
        j = targets[name]
        for length in (30000, 50000, 70000, 100000, 150000):
            start = (j.outer_start+j.outer_stop-length)//2
            if start < 0 or start+length > len(seq):
                raise ValueError("control outside panel")
            for sign in "+-":
                print(">"+name+"."+str(length)+sign, orient(seq[start:start+length], sign), sep="\n")


if __name__ == "__main__":
    controls(Path(sys.argv[1]))
