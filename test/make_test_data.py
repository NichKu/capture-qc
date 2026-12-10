#!/usr/bin/env python3
"""Create a tiny synthetic dataset (reference, BEDs, UMI-tagged FASTQ pair)."""
import gzip, random, sys
from pathlib import Path

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
n_pairs = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
rng = random.Random(1)
chrom = "".join(rng.choice("ACGT") for _ in range(200_000))
(out / "ref.fa").write_text(">chr1\n" + "\n".join(chrom[i:i+60] for i in range(0, len(chrom), 60)) + "\n")
targets = [(10_000 + i * 15_000, 10_000 + i * 15_000 + 150) for i in range(10)]
with open(out / "targets.bed", "w") as t, open(out / "probes.bed", "w") as p:
    p.write("track name=probes\n")
    for s, e in targets:
        t.write(f"chr1\t{s}\t{e}\n")
        p.write(f"chr1\t{s-30}\t{s+90}\n")
        p.write(f"chr1\t{s+60}\t{e+30}\n")   # overlapping probes -> merged
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
umi = lambda: "".join(rng.choice("ACGT") for _ in range(7))
with gzip.open(out / "S1_R1.fastq.gz", "wt") as f1, gzip.open(out / "S1_R2.fastq.gz", "wt") as f2:
    mols = []
    for i in range(n_pairs):
        if not mols or rng.random() < 0.3:
            s, _ = rng.choice(targets)
            start = s + rng.randint(-100, 50)
            mols.append((start, rng.randint(200, 300), umi(), umi()))
        start, ins, u1, u2 = rng.choice(mols)
        frag = chrom[start:start + ins]
        a, b = (frag, rc(frag)) if rng.random() < 0.5 else (rc(frag), frag)
        ua, ub = (u1, u2) if a == frag else (u2, u1)
        name = f"@LH00982:113:23N2FYLT3:3:1101:{i}:1045:{ua}+{ub}"
        q = "J" * 150
        f1.write(f"{name} 1:N:0:AAGTGTTAGG+CGGAACTAGC\n{a[:150]}\n+\n{q[:len(a[:150])]}\n")
        f2.write(f"{name} 2:N:0:AAGTGTTAGG+CGGAACTAGC\n{b[:150]}\n+\n{q[:len(b[:150])]}\n")
