"""
What share of each genotype's clusters and ssDNA sits on heterozygous / aneuploid ("affected") chromosomes,
in samples with 0-7 affected chromosomes?

Input: the per-chromosome master table (one row per sample x nuclear chromosome) and the sample table
(for n_affected_chr), both written by build_master_sample_table.py.

Per genotype (and overall):
    pct_clusters_on_affected   clusters on affected chromosomes / all clusters
        ..._het / ..._aneuploid / ..._both   split by why the chromosome is affected
    pct_ssDNA_on_affected      same for ssDNA kb
    pct_genome_affected        affected Mb / total Mb, summed over the same samples: the share expected if
                               clusters landed on affected chromosomes in proportion to their size
    obs_exp_clusters / obs_exp_ssDNA   observed share / expected share (>1 = more than their size predicts)
Shares are pooled (sum over samples / sum over samples), so samples with more clusters weigh more.
pct_..._affected_samples repeats the cluster and ssDNA shares using only samples that have >= 1 affected chromosome.

Usage (from the MayoMate folder, with myenv active):
    python affected_chr_share_by_genotype.py
    python affected_chr_share_by_genotype.py --dir <master_tables folder> --suffix _incl_RTG --exclude-jl 828 858
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

from mayo.settings.chromosome_lengths import chromosomes as CHROMOSOME_LENGTHS

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

LENGTH_MB = {c: n / 1e6 for c, n in CHROMOSOME_LENGTHS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="outputs/master_tables")
    ap.add_argument("--suffix", default="", help="e.g. _incl_RTG")
    ap.add_argument("--tag", default="JT_0.0001_1snp")
    ap.add_argument("--max-affected", type=int, default=7)
    ap.add_argument("--exclude-jl", nargs=2, type=int, metavar=("FROM", "TO"))
    ap.add_argument("--out", default=None, help="output CSV (default: <dir>/../affected_chromosomes/...)")
    a = ap.parse_args()

    samples = pd.read_csv(os.path.join(a.dir, f"master_sample_table_{a.tag}{a.suffix}.csv"), encoding="utf-8-sig")
    chrom = pd.read_csv(os.path.join(a.dir, f"master_sample_chromosome_table_{a.tag}{a.suffix}.csv"), encoding="utf-8-sig")

    if a.exclude_jl:
        jl = samples["sample"].str.extract(r"^JL0*(\d+)", expand=False).astype(float)
        drop = samples.loc[jl.between(*a.exclude_jl), "sample"]
        print(f"Excluding {len(drop)} samples JL{a.exclude_jl[0]}-JL{a.exclude_jl[1]}")
        samples = samples[~samples["sample"].isin(drop)]
    keep = samples.loc[(samples.n_affected_chr <= a.max_affected) & samples.n_clusters_all.notna(),
                       ["sample", "n_affected_chr"]]
    c = chrom.merge(keep, on="sample", how="inner")
    missing_len = set(c.chromosome_refseq) - set(LENGTH_MB)
    if missing_len:
        raise SystemExit(f"no length for {missing_len}")
    c["Mb"] = c.chromosome_refseq.map(LENGTH_MB)
    c["kind"] = np.select([c.is_heterozygous & c.is_aneuploid, c.is_heterozygous, c.is_aneuploid],
                          ["both", "het", "aneuploid"], "unaffected")

    # cross-check: per-sample affected = all - clean in the sample table
    s = samples.set_index("sample")
    per = c[c.is_affected].groupby("sample")[["n_clusters", "ssDNA_kb"]].sum().reindex(keep["sample"]).fillna(0)
    ok_cl = np.allclose(per.n_clusters, (s.loc[per.index, "n_clusters_all"] - s.loc[per.index, "n_clusters_clean"]))
    ok_kb = np.allclose(per.ssDNA_kb, (s.loc[per.index, "ssDNA_kb_all"] - s.loc[per.index, "ssDNA_kb_clean"]))
    print(f"Cross-check with sample table (all - clean): clusters {'OK' if ok_cl else 'MISMATCH'}, ssDNA {'OK' if ok_kb else 'MISMATCH'}")

    def summarise(g):
        tot_cl, tot_kb, tot_mb = g.n_clusters.sum(), g.ssDNA_kb.sum(), g.Mb.sum()
        aff = g[g.is_affected]
        r = {"n_samples": g["sample"].nunique(),
             "n_samples_with_affected": aff["sample"].nunique(),
             "mean_affected_chr": g.drop_duplicates("sample").n_affected_chr.mean(),
             "clusters_total": int(tot_cl), "clusters_on_affected": int(aff.n_clusters.sum()),
             "pct_clusters_on_affected": 100 * aff.n_clusters.sum() / tot_cl if tot_cl else np.nan,
             "ssDNA_kb_total": tot_kb, "ssDNA_kb_on_affected": aff.ssDNA_kb.sum(),
             "pct_ssDNA_on_affected": 100 * aff.ssDNA_kb.sum() / tot_kb if tot_kb else np.nan,
             "pct_genome_affected": 100 * aff.Mb.sum() / tot_mb}
        for k in ("het", "aneuploid", "both"):
            sub = g[g.kind == k]
            r[f"pct_clusters_{k}"] = 100 * sub.n_clusters.sum() / tot_cl if tot_cl else np.nan
            r[f"pct_ssDNA_{k}"] = 100 * sub.ssDNA_kb.sum() / tot_kb if tot_kb else np.nan
        e = r["pct_genome_affected"]
        r["obs_exp_clusters"] = r["pct_clusters_on_affected"] / e if e else np.nan
        r["obs_exp_ssDNA"] = r["pct_ssDNA_on_affected"] / e if e else np.nan
        ga = g[g["sample"].isin(aff["sample"])]
        r["pct_clusters_on_affected_affected_samples"] = 100 * aff.n_clusters.sum() / ga.n_clusters.sum() if ga.n_clusters.sum() else np.nan
        r["pct_ssDNA_on_affected_affected_samples"] = 100 * aff.ssDNA_kb.sum() / ga.ssDNA_kb.sum() if ga.ssDNA_kb.sum() else np.nan
        r["pct_genome_affected_affected_samples"] = 100 * aff.Mb.sum() / ga.Mb.sum() if len(ga) else np.nan
        return pd.Series(r)

    out = c.groupby("genotype").apply(summarise).reset_index()
    allrow = summarise(c).to_frame().T.assign(genotype="ALL GENOTYPES")
    out = pd.concat([out.sort_values("pct_clusters_on_affected", ascending=False), allrow], ignore_index=True)

    path = a.out or os.path.join(os.path.dirname(os.path.normpath(a.dir)), "affected_chromosomes",
                                 f"share_on_affected_chr_0-{a.max_affected}_by_genotype{a.suffix}.csv")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    out.to_csv(path, index=False)
    print(f"Saved {path}")
    cols = ["genotype", "n_samples", "n_samples_with_affected", "mean_affected_chr", "clusters_on_affected", "clusters_total",
            "pct_clusters_on_affected", "pct_ssDNA_on_affected", "pct_genome_affected", "obs_exp_clusters", "obs_exp_ssDNA",
            "pct_clusters_het", "pct_clusters_aneuploid", "pct_clusters_both",
            "pct_clusters_on_affected_affected_samples", "pct_ssDNA_on_affected_affected_samples", "pct_genome_affected_affected_samples"]
    pd.set_option("display.width", 320, "display.max_columns", 40)
    print(out[cols].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
