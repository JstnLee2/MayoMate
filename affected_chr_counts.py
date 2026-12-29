"""
Heterozygous / aneuploid chromosome counts per sample and per genotype, for the samples kept in the analysis
(rtg_list samples removed), plus how many samples each genotype lost as RTG.

Input:  outputs/rtg_risk_report.csv (notebook cell 7: every sequenced sample with its het/aneuploid lists)
Output: outputs/affected_chromosomes/chr_counts_by_sample.csv     one row per kept sample
        outputs/affected_chromosomes/chr_counts_by_genotype.csv   one row per genotype, plus ALL

"Affected" = heterozygous or aneuploid; a chromosome that is both counts once. Nuclear chromosomes only.
All chromosome counts are for kept samples. A genotype with no kept samples has 0 counts and blank percentages.

Usage (from the MayoMate folder, with myenv active):
    python affected_chr_counts.py
"""
import os
import sys

import pandas as pd

from build_master_sample_table import parse_chr_list, to_roman
from mayo.settings import rtg_list

REPORT = "outputs/rtg_risk_report.csv"
OUT_DIR = "outputs/affected_chromosomes"


def sample_table(report: pd.DataFrame) -> pd.DataFrame:
    """One row per sequenced sample, with a 'removed' column for rtg_list samples."""
    rows = []
    for _, r in report.iterrows():
        het = set(parse_chr_list(r["heterozygous_chromosomes"]))
        aneu = set(parse_chr_list(r["aneuploid_chromosomes"]))
        rows.append({
            "sample": r["sample"],
            "genotype": r["genotype"],
            "n_het_chr": len(het),
            "het_chromosomes": to_roman(het),
            "n_aneuploid_chr": len(aneu),
            "aneuploid_chromosomes": to_roman(aneu),
            "n_affected_chr": len(het | aneu),
            "affected_chromosomes": to_roman(het | aneu),
            "removed": r["sample"] in rtg_list,
        })
    return pd.DataFrame(rows)


def summarise(name: str, df: pd.DataFrame) -> dict:
    kept = df[~df["removed"]]
    n, n_kept = len(df), len(kept)
    n_affected_samples = int((kept["n_affected_chr"] > 0).sum())
    return {
        "genotype": name,
        "samples_sequenced": n,
        "samples_removed_rtg": n - n_kept,
        "pct_removed_rtg": round(100 * (n - n_kept) / n, 1),
        "samples_kept": n_kept,
        "n_het_chr": int(kept["n_het_chr"].sum()),
        "n_aneuploid_chr": int(kept["n_aneuploid_chr"].sum()),
        "n_affected_chr": int(kept["n_affected_chr"].sum()),
        "samples_with_het": int((kept["n_het_chr"] > 0).sum()),
        "samples_with_aneuploid": int((kept["n_aneuploid_chr"] > 0).sum()),
        "samples_with_affected": n_affected_samples,
        "pct_samples_affected": round(100 * n_affected_samples / n_kept, 1) if n_kept else None,
        "mean_affected_chr_per_sample": round(kept["n_affected_chr"].mean(), 2) if n_kept else None,
    }


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    report = pd.read_csv(REPORT)
    df = sample_table(report)

    changed = df.loc[df["removed"] != report["in_rtg_list"], "sample"].tolist()
    if changed:
        print(f"Warning: rtg_list changed since {REPORT} was written; using the current rtg_list. "
              f"{len(changed)} sample(s) differ: {', '.join(changed)}")

    by_genotype = pd.DataFrame([summarise("ALL", df)] + [summarise(g, d) for g, d in df.groupby("genotype")])
    by_sample = df[~df["removed"]].drop(columns="removed").sort_values(["genotype", "sample"])

    os.makedirs(OUT_DIR, exist_ok=True)
    for name, table in [("chr_counts_by_sample.csv", by_sample), ("chr_counts_by_genotype.csv", by_genotype)]:
        path = f"{OUT_DIR}/{name}"
        table.to_csv(path, index=False, encoding="utf-8-sig")   # BOM so Excel shows the ∆ characters
        print(f"Saved {path} ({len(table)} rows)")
    print(by_genotype.to_string(index=False))


if __name__ == "__main__":
    main()
