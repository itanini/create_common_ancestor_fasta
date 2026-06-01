#!/usr/bin/env python3
"""Build MH/AH common-ancestor and archaic-human genome FASTAs from hg19.

Two whole-genome FASTAs are produced by byte-level SNV patching of hg19:

  1. common_ancestor.fa : hg19 with every modern-human-derived MPRA variant
     reverted from its derived allele (der_central_var, == the hg19 base) to its
     ancestral allele (anc_central_var).
  2. archaic_human.fa   : the common ancestor with every archaic-derived MPRA
     variant changed from ref (== the ancestor base) to alt.

Every substitution is checked against the current base in the sequence being
edited. If the current base does not equal the expected "from" allele (or the
contig is unknown / the target allele is not a single ACGT), the change is NOT
made -- the offending variant is written to a per-pass *.mismatches.tsv report
and left unchanged.

Coordinates are 1-based; all variants are SNVs. Original case (soft-masking) is
preserved. Stdlib only.
"""

import csv
import os
import re
import shutil
import xml.etree.ElementTree as ET
import zipfile

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
HG19_FA = "/home/labs/davidgo/Collaboration/Genomes/Genome_fastas/hg19/hg19.fa"
HG19_FAI = HG19_FA + ".fai"
MH_XLSX = ("/home/labs/davidgo/Collaboration/USEFUL_DATASETS/Expression/MPRAs/"
           "Modern human derived MPRA/VARs_anno.xlsx")
AH_TSV = "/home/labs/davidgo/Collaboration/ArchaicDerivedMPRA/all_AH_MPRA_v4.tsv"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(SCRIPT_DIR, "output")

ANCESTOR_FA = os.path.join(OUT_DIR, "common_ancestor.fa")
AH_FA = os.path.join(OUT_DIR, "archaic_human.fa")

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REPORT_COLS = ["dataset", "chrom", "pos", "expected_from_allele",
               "found_base", "to_allele", "reason"]


# ---------------------------------------------------------------------------
# .fai parsing and byte-offset math
# ---------------------------------------------------------------------------
def load_fai(path):
    """contig -> (offset, linebases, linewidth)."""
    fai = {}
    with open(path) as fh:
        for line in fh:
            name, _length, offset, linebases, linewidth = line.split()
            fai[name] = (int(offset), int(linebases), int(linewidth))
    return fai


def byte_offset(fai_entry, pos1):
    """1-based position -> byte offset in the .fa file."""
    offset, linebases, linewidth = fai_entry
    p = pos1 - 1
    return offset + (p // linebases) * linewidth + (p % linebases)


def resolve_contig(fai, chrom):
    """Map a variant-file chrom (no 'chr' prefix) to a contig name in the .fai."""
    chrom = str(chrom)
    if chrom in fai:
        return chrom
    pref = "chr" + chrom
    if pref in fai:
        return pref
    return None


# ---------------------------------------------------------------------------
# Variant parsing
# ---------------------------------------------------------------------------
def _col_letter_to_idx(ref):
    s = re.match(r"[A-Z]+", ref).group()
    n = 0
    for c in s:
        n = n * 26 + (ord(c) - 64)
    return n - 1


def parse_mh_variants(xlsx_path):
    """Oligos sheet -> list of (chrom, pos, from_allele=der, to_allele=anc)."""
    z = zipfile.ZipFile(xlsx_path)
    shared = [
        "".join(t.text or "" for t in si.iter(NS + "t"))
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(NS + "si")
    ]

    def row_dict(row):
        d = {}
        for c in row.findall(NS + "c"):
            v = c.find(NS + "v")
            if v is None:
                continue
            val = shared[int(v.text)] if c.get("t") == "s" else v.text
            d[_col_letter_to_idx(c.get("r"))] = val
        return d

    sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))  # sheet1 == "Oligos"
    rows = sheet.find(NS + "sheetData").findall(NS + "row")
    header = row_dict(rows[2])  # row 3 holds the machine column names
    name2idx = {v: k for k, v in header.items()}
    ci = name2idx["chromosome"]
    pi = name2idx["pos_hg19"]
    ai = name2idx["anc_central_var"]
    di = name2idx["der_central_var"]

    variants = []
    skipped_nonnumeric = 0
    for row in rows[3:]:
        d = row_dict(row)
        chrom, pos = d.get(ci), d.get(pi)
        anc, der = d.get(ai), d.get(di)
        try:
            p = int(float(pos))
        except (TypeError, ValueError):
            skipped_nonnumeric += 1
            continue
        variants.append((str(chrom), p, str(der), str(anc)))
    print(f"  MH variants parsed: {len(variants)} "
          f"(skipped {skipped_nonnumeric} non-numeric-pos row(s))")
    return variants


def parse_ah_variants(tsv_path):
    """all_AH_MPRA_v4.tsv -> list of (chrom, pos, from_allele=ref, to_allele=alt)."""
    variants = []
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            variants.append((row["chr"], int(row["variant_pos"]),
                             row["ref"], row["alt"]))
    print(f"  AH variants parsed: {len(variants)}")
    return variants


# ---------------------------------------------------------------------------
# Patching
# ---------------------------------------------------------------------------
def patch_fasta(in_path, out_path, variants, fai, report_path, dataset):
    """Copy in_path -> out_path, then apply SNV substitutions in place.

    Each change is verified against the current base; unaligned / invalid
    variants are written to report_path and left unchanged.
    """
    print(f"[{dataset}] copying {in_path} -> {out_path} ...")
    shutil.copyfile(in_path, out_path)

    applied = 0
    mismatches = []  # rows for the report
    with open(out_path, "r+b") as fa, open(report_path, "w", newline="") as rep:
        writer = csv.writer(rep, delimiter="\t")
        writer.writerow(REPORT_COLS)

        for chrom, pos, from_allele, to_allele in variants:
            contig = resolve_contig(fai, chrom)
            if contig is None:
                row = [dataset, chrom, pos, from_allele, "", to_allele,
                       "contig_not_found"]
                writer.writerow(row)
                mismatches.append(row)
                continue

            to_clean = (to_allele or "").upper()
            if len(to_clean) != 1 or to_clean not in "ACGT":
                fa.seek(byte_offset(fai[contig], pos))
                found = fa.read(1).decode("ascii", "replace")
                row = [dataset, chrom, pos, from_allele, found, to_allele,
                       "bad_target_allele"]
                writer.writerow(row)
                mismatches.append(row)
                continue

            off = byte_offset(fai[contig], pos)
            fa.seek(off)
            found_b = fa.read(1).decode("ascii", "replace")

            if found_b.upper() != str(from_allele).upper():
                row = [dataset, chrom, pos, from_allele, found_b, to_allele,
                       "base_mismatch"]
                writer.writerow(row)
                mismatches.append(row)
                continue

            # Preserve soft-masking: lowercase target if original base was lowercase.
            new_base = to_clean.lower() if found_b.islower() else to_clean
            fa.seek(off)
            fa.write(new_base.encode("ascii"))
            applied += 1

    print(f"[{dataset}] applied: {applied} | "
          f"left unchanged (reported): {len(mismatches)} -> {report_path}")
    return applied, len(mismatches)


def write_fai_copy(out_fa):
    """SNV patches don't change file layout, so the .fai equals hg19's."""
    dst = out_fa + ".fai"
    shutil.copyfile(HG19_FAI, dst)
    print(f"  wrote index {dst}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print("Loading .fai ...")
    fai = load_fai(HG19_FAI)

    print("Parsing variants ...")
    mh = parse_mh_variants(MH_XLSX)
    ah = parse_ah_variants(AH_TSV)

    print("\n== Pass 1: common ancestor (hg19, der -> anc) ==")
    patch_fasta(HG19_FA, ANCESTOR_FA, mh, fai,
                os.path.join(OUT_DIR, "common_ancestor.mismatches.tsv"),
                "MH_ancestor")
    write_fai_copy(ANCESTOR_FA)

    print("\n== Pass 2: archaic human (ancestor, ref -> alt) ==")
    patch_fasta(ANCESTOR_FA, AH_FA, ah, fai,
                os.path.join(OUT_DIR, "archaic_human.mismatches.tsv"),
                "AH")
    write_fai_copy(AH_FA)

    print("\nDone.")


if __name__ == "__main__":
    main()
