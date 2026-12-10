#!/usr/bin/env python3
"""Build the Twist-style QC workbook from per-sample metric files.

Input is a JSON manifest (written by Snakemake) of the form
{
  "depths": [20000, 150], "consensus_depths": [20000],
  "samples": {
     "S1": {"downsampling": "...tsv",
            "hs": {"150": {"markdup": "...", "consensus": null}, ...},
            "family_sizes": {"20000": "..."}}
  }
}
"""
import argparse
import csv
import json
import math
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

HS_LABEL = {"markdup": "{s}_{d}x.markdup", "consensus": "{s}_{d}x_dx_consensus"}
BOLD = Font(bold=True)

# Column set/order of the Twist QC workbook. The xlsx shows these columns;
# every column Picard writes is kept in report/hs_metrics.tsv.
TWIST_HS_COLUMNS = (
    "BAIT_SET BAIT_TERRITORY BAIT_DESIGN_EFFICIENCY ON_BAIT_BASES NEAR_BAIT_BASES OFF_BAIT_BASES "
    "PCT_SELECTED_BASES PCT_OFF_BAIT ON_BAIT_VS_SELECTED MEAN_BAIT_COVERAGE PCT_USABLE_BASES_ON_BAIT "
    "PCT_USABLE_BASES_ON_TARGET FOLD_ENRICHMENT HS_LIBRARY_SIZE HS_PENALTY_10X HS_PENALTY_20X "
    "HS_PENALTY_30X HS_PENALTY_40X HS_PENALTY_50X HS_PENALTY_100X TARGET_TERRITORY GENOME_SIZE "
    "TOTAL_READS PF_READS PF_BASES PF_UNIQUE_READS PF_UQ_READS_ALIGNED PF_BASES_ALIGNED "
    "PF_UQ_BASES_ALIGNED ON_TARGET_BASES PCT_PF_READS PCT_PF_UQ_READS PCT_PF_UQ_READS_ALIGNED "
    "MEAN_TARGET_COVERAGE MEDIAN_TARGET_COVERAGE MAX_TARGET_COVERAGE MIN_TARGET_COVERAGE "
    "ZERO_CVG_TARGETS_PCT PCT_EXC_DUPE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_BASEQ PCT_EXC_OVERLAP "
    "PCT_EXC_OFF_TARGET FOLD_80_BASE_PENALTY PCT_TARGET_BASES_1X PCT_TARGET_BASES_2X "
    "PCT_TARGET_BASES_10X PCT_TARGET_BASES_20X PCT_TARGET_BASES_30X PCT_TARGET_BASES_40X "
    "PCT_TARGET_BASES_50X PCT_TARGET_BASES_100X AT_DROPOUT GC_DROPOUT HET_SNP_SENSITIVITY "
    "HET_SNP_Q SAMPLE LIBRARY READ_GROUP"
).split()


def num(v):
    if v is None:
        return None
    v = v.strip()
    if v in ("", "?", "NA", "nan", "NaN"):
        return None
    if v in ("True", "False", "true", "false"):
        return v.capitalize()
    try:
        return int(v)
    except ValueError:
        pass
    try:
        f = float(v)
        return None if math.isnan(f) else f
    except ValueError:
        return v


def read_picard(path):
    """Return (header, first data row) of the METRICS section of a Picard file."""
    lines = Path(path).read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t")
            values = lines[i + 2].split("\t")
            values += [""] * (len(header) - len(values))
            return header, [num(v) for v in values]
    raise ValueError(f"no METRICS section in {path}")


def read_tsv(path):
    with open(path) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    return rows[0], [[num(v) for v in r] for r in rows[1:] if r]


def write_row(ws, r, values, bold=False):
    for c, v in enumerate(values, start=1):
        cell = ws.cell(row=r, column=c, value=v)
        if bold:
            cell.font = BOLD


def autosize(ws, max_width=60):
    widths = {}
    for row in ws.iter_rows():
        for cell in row:
            if cell.value is not None:
                widths[cell.column] = max(widths.get(cell.column, 0), len(str(cell.value)))
    for col, w in widths.items():
        ws.column_dimensions[get_column_letter(col)].width = min(max_width, w + 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--xlsx", required=True)
    ap.add_argument("--tsv-dir", required=True)
    a = ap.parse_args()
    m = json.loads(Path(a.manifest).read_text())
    depths = sorted(m["depths"])
    cons_depths = sorted(m["consensus_depths"])
    samples = m["samples"]
    tsv_dir = Path(a.tsv_dir)
    tsv_dir.mkdir(parents=True, exist_ok=True)

    wb = Workbook()
    wb.remove(wb.active)

    # ---- HsMetrics sheets, one per depth -------------------------------
    hs_cache = {}
    all_hs_rows, all_hs_header = [], None
    for d in depths:
        ws = wb.create_sheet(f"{d}x")
        r = 1
        for s, info in samples.items():
            block = []
            for kind in ("markdup", "consensus"):
                path = info["hs"].get(str(d), {}).get(kind)
                if not path:
                    continue
                header, values = read_picard(path)
                rec = dict(zip(header, values))
                hs_cache[(s, d, kind)] = rec
                block.append([HS_LABEL[kind].format(s=s, d=d)] + [rec.get(c) for c in TWIST_HS_COLUMNS])
                if all_hs_header is None:
                    all_hs_header = ["Sample", "sample_id", "depth", "type"] + header
                all_hs_rows.append([HS_LABEL[kind].format(s=s, d=d), s, d, kind] + values)
            if not block:
                continue
            write_row(ws, r, ["Sample"] + TWIST_HS_COLUMNS, bold=True)
            for row in block:
                r += 1
                write_row(ws, r, row)
            r += 2
        ws.freeze_panes = "B2"
        autosize(ws, 40)

    # ---- Downsampling ---------------------------------------------------
    ws = wb.create_sheet("Downsampling")
    r = 1
    ds_rows, ds_header = [], None
    for s, info in samples.items():
        header, rows = read_tsv(info["downsampling"])
        ds_header = header
        write_row(ws, r, header, bold=True)
        for row in sorted(rows, key=lambda x: -x[1]):
            r += 1
            write_row(ws, r, row)
            ds_rows.append(row)
        r += 2
    autosize(ws)

    # ---- Duplex efficiency (approximation, see Notes sheet) --------------
    de_header = ["SAMPLE_NAME", "DEPTH", "UNFILTERED_DUPLEX_EFFICIENCY", "FILTERED_DUPLEX_EFFICIENCY"]
    de_rows = []
    if cons_depths:
        ws = wb.create_sheet("Duplex Efficiency")
        r = 1
        for s in samples:
            for d in cons_depths:
                raw, cons = hs_cache.get((s, d, "markdup")), hs_cache.get((s, d, "consensus"))
                if not raw or not cons or not raw.get("TOTAL_READS"):
                    continue
                unf = 100.0 * cons["TOTAL_READS"] / raw["TOTAL_READS"]
                filt = None
                if raw.get("PCT_SELECTED_BASES") and cons.get("PCT_SELECTED_BASES") is not None:
                    filt = unf * cons["PCT_SELECTED_BASES"] / raw["PCT_SELECTED_BASES"]
                row = [s, d, round(unf, 1), None if filt is None else round(filt, 1)]
                de_rows.append(row)
                write_row(ws, r, de_header, bold=True)
                write_row(ws, r + 1, row)
                r += 3
        autosize(ws)

    # ---- Duplex family sizes (blocks side by side, like the Twist sheet) --
    fam_rows = []
    if cons_depths:
        ws = wb.create_sheet("Family sizes")
        col0 = 1
        fam_header = ["SAMPLE_NAME", "ab_size", "ba_size", "count", "fraction", "single_strand_fraction"]
        for s, info in samples.items():
            for d in cons_depths:
                path = info["family_sizes"].get(str(d))
                if not path:
                    continue
                header, rows = read_tsv(path)
                idx = {h: i for i, h in enumerate(header)}
                recs = [(x[idx["ab_size"]], x[idx["ba_size"]], x[idx["count"]], x[idx["fraction"]]) for x in rows]
                recs.sort(key=lambda t: (t[1], -t[2], t[0]))
                label = s if len(cons_depths) == 1 else f"{s}_{d}x"
                ss = sum(t[3] for t in recs if t[1] == 0)
                for j, h in enumerate(fam_header):
                    ws.cell(row=1, column=col0 + j, value=h).font = BOLD
                for i, t in enumerate(recs, start=2):
                    for j, v in enumerate((label,) + t):
                        ws.cell(row=i, column=col0 + j, value=v)
                    fam_rows.append([label, *t])
                ws.cell(row=2, column=col0 + 5, value=round(ss, 6))
                col0 += len(fam_header) + 1
        autosize(ws, 25)

    # ---- Notes ------------------------------------------------------------
    ws = wb.create_sheet("Notes")
    notes = [
        ["capture-qc report"],
        [],
        ["Sheet", "Content"],
        ["<depth>x", "Picard CollectHsMetrics after downsampling to round(bait_territory * depth / bases_per_pair) read pairs. "
                     "'.markdup' = standard alignment + Picard MarkDuplicates (UMIs ignored); "
                     "'_dx_consensus' = fgbio duplex consensus reads (re-aligned; FilterConsensusReads only if consensus.filter is true)."],
        ["Downsampling", "Raw read counts vs. wanted/actual downsampled read pairs; pass = enough raw reads available."],
        ["Duplex Efficiency", "Approximation (Twist's exact algorithm is not public): "
                              "UNFILTERED = 100 * consensus reads / raw reads at that depth; "
                              "FILTERED = UNFILTERED * PCT_SELECTED_BASES(consensus) / PCT_SELECTED_BASES(raw), "
                              "i.e. the same ratio restricted to on/near-bait bases."],
        ["Family sizes", "fgbio CollectDuplexSeqMetrics duplex family sizes (AB/BA strand read counts per molecule), families overlapping the bait intervals by default. "
                         "single_strand_fraction = fraction of families with ba_size = 0."],
        ["Off target", "Not produced: Twist's specific/non-specific off-target split uses an in-house algorithm."],
    ]
    for i, row in enumerate(notes, start=1):
        write_row(ws, i, row, bold=(i in (1, 3)))
    ws.column_dimensions["A"].width = 20
    ws.column_dimensions["B"].width = 140

    wb.save(a.xlsx)

    # ---- flat TSVs for downstream use --------------------------------------
    def dump(name, header, rows):
        if header is None:
            return
        with open(tsv_dir / name, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for row in rows:
                fh.write("\t".join("" if v is None else str(v) for v in row) + "\n")

    dump("hs_metrics.tsv", all_hs_header, all_hs_rows)
    dump("downsampling.tsv", ds_header, ds_rows)
    dump("duplex_efficiency.tsv", de_header, de_rows)
    dump("duplex_family_sizes.tsv", ["SAMPLE_NAME", "ab_size", "ba_size", "count", "fraction"], fam_rows)


if __name__ == "__main__":
    main()
