"""Extract intact flank windows from the full local chain assembly for singleton lookup."""
import csv
from pathlib import Path
import sys


WIDTH = 110000


def windows(assembly, breaks, width=WIDTH):
    with open(str(assembly)+".fai") as f:
        index = {r[0]: list(map(int, r[1:5])) for r in map(str.split, f)}
    with open(breaks) as f, open(assembly, "rb") as fasta:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["review"] != "check_pair":
                continue
            name = row["#chain"]
            cut = int(row["cut_bp"])
            size, first, bases, stride = index[name]
            a, b = cut-width, cut+width
            if not 0 <= a < b <= size:
                raise ValueError("need complete focus windows")
            fasta.seek(first+(a//bases)*stride+a%bases)
            raw = fasta.read((b-a)//bases*stride+2*stride)
            seq = b"".join(raw.split())[:b-a].decode().upper()
            if len(seq) != b-a or ">" in seq:
                raise ValueError("bad FASTA index")
            yield name, seq


if __name__ == "__main__":
    for name, seq in windows(Path(sys.argv[1]), sys.argv[2]):
        print(">"+name, seq, sep="\n")
