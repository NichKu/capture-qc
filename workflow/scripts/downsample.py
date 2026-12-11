#!/usr/bin/env python3
"""Exact, paired, nested downsampling of a FASTQ pair to several depths.

For each depth X the number of read pairs is
    wanted = floor(bait_territory * X / bases_per_pair + 0.5)
(Twist convention, e.g. 44199 * 20000 / 300 = 2,946,600 pairs).

One random draw (fixed seed) selects the pairs for the largest depth; each
smaller depth is a random subset of it. The raw FASTQs are read once for
counting and once for writing (stopping after the last selected record),
and every depth is written in that same pass.
"""
import argparse
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def count_reads(path, threads):
    p1 = subprocess.Popen(["pigz", "-dc", "-p", str(threads), path], stdout=subprocess.PIPE)
    p2 = subprocess.run(["wc", "-l"], stdin=p1.stdout, capture_output=True, check=True)
    p1.stdout.close()
    if p1.wait() != 0:
        sys.exit(f"failed to decompress {path}")
    lines = int(p2.stdout.split()[0])
    if lines % 4:
        sys.exit(f"{path}: line count {lines} is not a multiple of 4")
    return lines // 4


def open_reader(path, threads):
    p = subprocess.Popen(["pigz", "-dc", "-p", str(threads), path], stdout=subprocess.PIPE, bufsize=1 << 20)
    return p, p.stdout


def open_writer(path, threads):
    fh = open(path, "wb")
    p = subprocess.Popen(["pigz", "-c", "-p", str(threads), "-3"], stdin=subprocess.PIPE, stdout=fh, bufsize=1 << 20)
    return p, fh


def name_of(header):
    return header.split()[0].rstrip(b"\n").removesuffix(b"/1").removesuffix(b"/2")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--territory", required=True, help="file containing the bait territory in bp")
    ap.add_argument("--depths", required=True, type=int, nargs="+")
    ap.add_argument("--out-r1", required=True, nargs="+", help="one per depth, same order as --depths")
    ap.add_argument("--out-r2", required=True, nargs="+")
    ap.add_argument("--bases-per-pair", type=int, default=300)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args()
    if not (len(a.depths) == len(a.out_r1) == len(a.out_r2)):
        sys.exit("--depths, --out-r1 and --out-r2 need the same number of values")

    with open(a.territory) as fh:
        territory = int(fh.read().strip())

    t = max(1, a.threads // 2)
    with ThreadPoolExecutor(2) as ex:
        f1, f2 = ex.submit(count_reads, a.r1, t), ex.submit(count_reads, a.r2, t)
        n1, n2 = f1.result(), f2.result()
    if n1 != n2:
        sys.exit(f"R1 ({n1}) and R2 ({n2}) contain different numbers of reads")
    n = n1

    # sort depths descending, remember original output order
    order = sorted(range(len(a.depths)), key=lambda i: -a.depths[i])
    wanted = {i: int(territory * a.depths[i] / a.bases_per_pair + 0.5) for i in order}
    actual = {i: min(wanted[i], n) for i in order}

    rng = random.Random(a.seed)
    k_max = actual[order[0]]
    picked = rng.sample(range(n), k_max)  # random order; prefixes are random subsets
    level = bytearray(n)  # number of depths (largest first) that include read i
    for j, i in enumerate(order):
        for idx in picked[: actual[i]]:
            level[idx] = j + 1
    last = max(picked) if picked else -1
    del picked

    writers = []
    for i in order:
        w1, h1 = open_writer(a.out_r1[i], t)
        w2, h2 = open_writer(a.out_r2[i], t)
        writers.append((w1, h1, w2, h2))

    p1, in1 = open_reader(a.r1, t)
    p2, in2 = open_reader(a.r2, t)
    rl1, rl2 = in1.readline, in2.readline
    skipped = [0] * len(order)  # malformed pairs skipped, per depth (largest first)
    for idx in range(last + 1):
        h1, s1, p1_, q1 = rl1(), rl1(), rl1(), rl1()
        h2, s2, p2_, q2 = rl2(), rl2(), rl2(), rl2()
        lv = level[idx]
        if lv:
            if not (h1.startswith(b"@") and h2.startswith(b"@") and p1_.startswith(b"+") and p2_.startswith(b"+")):
                sys.exit(f"FASTQ out of sync / corrupt at record {idx + 1}: {h1[:80]!r} / {h2[:80]!r}")
            if idx < 1000 and name_of(h1) != name_of(h2):
                sys.exit(f"read names differ between R1 and R2 at record {idx + 1}")
            if len(s1) != len(q1) or len(s2) != len(q2):
                # sequence and quality lengths differ: malformed record, skip the pair
                print(f"WARNING: skipping malformed pair at record {idx + 1}: {h1.split()[0].decode(errors='replace')} "
                      f"(R1 seq/qual {len(s1) - 1}/{len(q1) - 1}, R2 seq/qual {len(s2) - 1}/{len(q2) - 1})",
                      file=sys.stderr)
                for j in range(lv):
                    skipped[j] += 1
                continue
            rec1, rec2 = h1 + s1 + p1_ + q1, h2 + s2 + p2_ + q2
            for j in range(lv):
                writers[j][0].stdin.write(rec1)
                writers[j][2].stdin.write(rec2)
    for p in (p1, p2):
        p.stdout.close()
        p.kill()
        p.wait()
    for w1, h1, w2, h2 in writers:
        for w, h in ((w1, h1), (w2, h2)):
            w.stdin.close()
            if w.wait() != 0:
                sys.exit("pigz failed while writing output")
            h.close()

    cols = ["sample_name", "depth", "bait_territory",
            "r1_reads_raw", "r1_ds_reads_actual", "r1_ds_reads_wanted", "r1_ds_reads_pass",
            "r2_reads_raw", "r2_ds_reads_actual", "r2_ds_reads_wanted", "r2_ds_reads_pass",
            "raw_to_wanted_ratio", "malformed_pairs_skipped"]
    with open(a.tsv, "w") as out:
        out.write("\t".join(cols) + "\n")
        for j, i in enumerate(order):
            ok = str(actual[i] == wanted[i])
            ratio = n / wanted[i] if wanted[i] else float("nan")
            got = actual[i] - skipped[j]
            row = [a.sample, a.depths[i], territory,
                   n, got, wanted[i], ok,
                   n, got, wanted[i], ok, ratio, skipped[j]]
            out.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
