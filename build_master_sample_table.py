"""
Master tables: every sample's clusters, cluster association, cluster types, switches, GC/CO,
heterozygous and aneuploid chromosomes, in one place.

Purpose: check whether heterozygous or aneuploid chromosomes drive the cluster / association /
GC-CO results. Each count is given for all chromosomes ("_all") and with the sample's own
heterozygous + aneuploid chromosomes removed ("_clean").

Nothing is recomputed. Inputs are the files the notebook and scripts already saved:
    outputs/rtg_risk_report.csv                                      all sequenced samples (incl. RTG) + het/aneuploid lists
    outputs/partial_pickles/samples_parental_SNPs_JT_<SIG>_<SNP>snp.pkl   analysed samples: switches, GC/CO, association flags
    data/new_clusters/mutation_clusters/mutation_clusters_pval_<SIG>.tsv  cluster list
    data/new_clusters/clustered_mutations/clustered_SNVs_JT_10000_<SIG>.tsv  cluster mutations (for cluster types)
    data/new_clusters/scattered_mutations/scattered_SNVs_JT_10000_<SIG>.tsv  scattered mutations

Outputs (UTF-8 with BOM so Excel shows the ∆ characters):
    outputs/master_tables/master_sample_table_JT_<SIG>_<SNP>snp.csv             one row per sample
    outputs/master_tables/master_sample_chromosome_table_JT_<SIG>_<SNP>snp.csv  one row per sample x chromosome (16 nuclear)
    outputs/master_tables/master_cluster_table_JT_<SIG>_<SNP>snp.csv            one row per cluster
    outputs/logs/build_master_sample_table.log

Definitions
    affected chromosome   a chromosome in the sample's heterozygous or aneuploid list (mito excluded)
    _clean                summed over the sample's non-affected chromosomes only
    associated_any / _GC / _CO / _random
                          cluster within the association window (5 kb in the notebook) of any switch /
                          a GC / a CO / a random switch (Clustered_Proximal, Clustered_GC_Proximal,
                          Clustered_CO_Proximal, Random_Clustered_Proximal in the pickle)
    n_type_<type>         cluster type from cluster_coordination.get_cluster_dict
                          (non_switching_C = C-tract, non_switching_G = G-tract,
                           switching_once_beginning_CG = single C to G-tract, switching_once_end_CG = C-tract to single G,
                           switching_once_middle_CG = C-tract to G-tract, and the same for GC)
    ssDNA_kb              summed cluster length in kb (same as total_ssDNA_kb in the cluster summary)

    _mito                 switches / GC / CO / scattered mutations on the mitochondrial genome (NC_001224). These are
                          NOT in _all or _clean, which cover the 16 nuclear chromosomes only. The pipeline's own totals
                          (sample.total_GC / total_CO, the recombination events file, the cluster summary) include
                          them, so pipeline total = _all + _mito.

Samples not in the analysis pickle (RTG samples) get NaN, not 0, for all switch / GC / CO / cluster columns.

Usage (from the MayoMate folder, with myenv active):
    python build_master_sample_table.py
    python build_master_sample_table.py --sig 0.0001
"""
import argparse
import logging
import os
import pickle

import numpy as np
import pandas as pd

from mayo.settings import S288C_to_roman, rtg_list, rtg_checked_ok
from mayo.settings import genotype_dict as genotype_dict_master
from mayo.settings import config as cfg

# ============================== SETTINGS ==============================
CLUSTER_CALLER, SIG, SNP_NUM = "JT", 0.0001, 1
CLUST_INTER_MUT_MAX = 10000          # the "_10000" in the clustered/scattered SNV file names
MIN_CLUSTER_MUTATIONS = 3            # same cut as create_combined_cluster_table
OUT_DIR = "outputs/master_tables"
LOG_FILE = "outputs/logs/build_master_sample_table.log"
# =====================================================================

MITO = "ref|NC_001224|"
CHROMOSOMES = list(S288C_to_roman)   # 16 nuclear chromosomes, RefSeq names, in order
CLUSTER_TYPES = [
    "non_switching_C", "non_switching_G",
    "switching_once_beginning_CG", "switching_once_beginning_GC",
    "switching_once_end_CG", "switching_once_end_GC",
    "switching_once_middle_CG", "switching_once_middle_GC",
    "multiple_switching", "non_canonical",
]
ASSOCIATION_COLUMNS = {   # pickle df_SNPs column -> output name
    "Clustered_Proximal": "associated_any",
    "Clustered_GC_Proximal": "associated_GC",
    "Clustered_CO_Proximal": "associated_CO",
    "Random_Clustered_Proximal": "associated_random",
}
# per-chromosome count columns; each becomes <name>_all and <name>_clean in the sample table
COUNT_METRICS = (["n_switches", "n_GC", "n_CO", "n_clusters", "n_clustered_mutations",
                  "n_scattered_mutations", "n_total_mutations", "ssDNA_kb"]
                 + [f"n_{c}" for c in ASSOCIATION_COLUMNS.values()]
                 + [f"n_type_{t}" for t in CLUSTER_TYPES])

log = logging.getLogger(__name__)


def parse_chr_list(value) -> list:
    """'ref|NC_001133|, ref|NC_001134|' (rtg_risk_report.csv) or a list -> list of nuclear RefSeq names."""
    if isinstance(value, (list, tuple, set)):
        items = list(value)
    elif isinstance(value, str) and value.strip():
        items = [v.strip() for v in value.split(",")]
    else:
        items = []
    return [c for c in items if c and c != MITO]


def to_roman(chrs: list) -> str:
    return ";".join(S288C_to_roman.get(c, c) for c in sorted(chrs, key=lambda c: CHROMOSOMES.index(c) if c in CHROMOSOMES else 99))


# ------------------------------------------------------------------ loading

def load_sample_info(report_path: str, samples_SNVs: list) -> pd.DataFrame:
    """One row per sequenced sample: identity, QC and het/aneuploid chromosome lists.

    Analysed samples take their lists from the pickle (what the analysis used); RTG samples, which are not
    in the pickle, take them from rtg_risk_report.csv.
    """
    report = pd.read_csv(report_path)
    current = genotype_dict_master[cfg["genotype_dict"]]
    by_name = {s.name: s for s in samples_SNVs}

    missing = sorted(set(by_name) - set(report["sample"]))
    if missing:
        raise SystemExit(f"{len(missing)} analysed sample(s) are not in {report_path}: {missing[:10]} ...")

    rows, mismatches = [], []
    for _, r in report.iterrows():
        name = r["sample"]
        s = by_name.get(name)
        rep_het, rep_aneu = parse_chr_list(r["heterozygous_chromosomes"]), parse_chr_list(r["aneuploid_chromosomes"])
        if s is not None:
            het = parse_chr_list(getattr(s, "heterozygous_chromosomes", None) or [])
            aneu = parse_chr_list(getattr(s, "aneuploid_chromosomes", None) or [])
            if set(het) != set(rep_het) or set(aneu) != set(rep_aneu):
                mismatches.append(name)
        else:
            het, aneu = rep_het, rep_aneu
        affected = sorted(set(het) | set(aneu), key=CHROMOSOMES.index)
        rows.append({
            "sample": name,
            "genotype": current.get(name, r["genotype"]),
            "in_genotype_dict": name in current,
            "in_rtg_list": name in rtg_list,
            "rtg_checked_ok": name in rtg_checked_ok,
            "rtg_at_risk": bool(r["at_risk"]),
            "in_final_analysis": s is not None,
            "percent_parental_SNPs": getattr(s, "percent", np.nan) if s is not None else np.nan,
            "usable": getattr(s, "usable", np.nan) if s is not None else np.nan,
            "is_heterozygous": bool(het),
            "n_het_chr": len(het),
            "het_chromosomes": to_roman(het),
            "is_aneuploid": bool(aneu),
            "n_aneuploid_chr": len(aneu),
            "aneuploid_chromosomes": to_roman(aneu),
            "n_affected_chr": len(affected),
            "affected_chromosomes": to_roman(affected),
            "_het": set(het), "_aneu": set(aneu),
        })
    if mismatches:
        log.warning(f"{len(mismatches)} analysed sample(s) have het/aneuploid lists in the pickle that differ from "
                    f"rtg_risk_report.csv; the pickle's lists are used (they are what the analysis used): {mismatches}")
    not_in_dict = [r["sample"] for r in rows if not r["in_genotype_dict"]]
    if not_in_dict:
        log.warning(f"{len(not_in_dict)} sample(s) are not in the current sample_genotypes.py; genotype taken from "
                    f"rtg_risk_report.csv: {not_in_dict}")
    return pd.DataFrame(rows)


def classify_cluster_types(clustered_snvs_path: str, sig) -> pd.DataFrame:
    """Dataset_Cluster_ID -> cluster_type, using cluster_coordination.get_cluster_dict on every cluster."""
    from cluster_coordination import get_cluster_dict
    df = pd.read_csv(clustered_snvs_path, sep="\t", encoding="utf-16")
    df = df[df["Dataset_Cluster_ID"].notna()].copy()
    df["Dataset_Cluster_ID"] = df["Dataset_Cluster_ID"].astype(int)
    df["Cluster_Pvalue"] = sig
    df = df.rename(columns={"Reference": "Reference_Allele", "Allele": "Tumor_Seq_Allele2",
                            "Sample": "Tumor_Sample_Barcode", "Region": "Start_position"})
    # The type depends only on the cluster's mutations, so classify all clusters in one pass.
    df["genotype"] = "all"
    clusters_df, _ = get_cluster_dict(df, "all", remove_rtg=False)
    types = clusters_df[["dataset_cluster_id", "cluster_type"]].rename(columns={"dataset_cluster_id": "Dataset_Cluster_ID"})
    types["Dataset_Cluster_ID"] = types["Dataset_Cluster_ID"].astype(int)
    owner = df.groupby("Dataset_Cluster_ID")["Tumor_Sample_Barcode"].first().rename("_type_sample")
    return types.merge(owner, left_on="Dataset_Cluster_ID", right_index=True, how="left")


def association_flags(samples_SNVs: list) -> pd.DataFrame:
    """One row per (sample, chromosome, start, end) cluster with the four association flags, on ALL chromosomes."""
    frames = []
    for s in samples_SNVs:
        df = getattr(s, "df_SNPs", None)
        if df is None or df.empty or "Cluster_ID" not in df:
            continue
        df = df.dropna(subset=["Cluster_ID"])
        per = df.groupby(["Chromosome", "Cluster_Start", "Cluster_End"]).agg(
            **{out: (col, lambda x: bool(x.astype(bool).any())) for col, out in ASSOCIATION_COLUMNS.items()},
            _flag_varies=("Clustered_Proximal", lambda x: x.nunique() > 1),
        ).reset_index()
        per["sample"] = s.name
        frames.append(per)
    flags = pd.concat(frames, ignore_index=True)
    if flags["_flag_varies"].any():
        log.warning(f"{int(flags['_flag_varies'].sum())} cluster(s) have mixed Clustered_Proximal values across "
                    f"their mutations; counted as associated if any mutation is.")
    flags = flags.drop(columns="_flag_varies")
    flags["Cluster_Start"] = flags["Cluster_Start"].astype(int)
    flags["Cluster_End"] = flags["Cluster_End"].astype(int)
    return flags.rename(columns={"Chromosome": "chromosome_refseq", "Cluster_Start": "start", "Cluster_End": "end"})


# ------------------------------------------------------------------ tables

def build_cluster_table(info: pd.DataFrame, samples_SNVs: list, paths: dict) -> pd.DataFrame:
    mc = pd.read_csv(paths["mutation_clusters"], sep="\t")
    n_small = int((mc["Mutations"] < MIN_CLUSTER_MUTATIONS).sum())
    mc = mc[mc["Mutations"] >= MIN_CLUSTER_MUTATIONS]
    clusters = mc.rename(columns={"sample": "sample", "Chromosome": "chromosome_refseq", "Start": "start", "End": "end",
                                  "Length": "length", "Mutations": "mutations", "P_value": "p_value"})[
        ["sample", "Dataset_Cluster_ID", "chromosome_refseq", "start", "end", "length", "mutations", "p_value"]].copy()
    clusters["Dataset_Cluster_ID"] = clusters["Dataset_Cluster_ID"].astype(int)
    log.info(f"Clusters: {len(clusters)} with >= {MIN_CLUSTER_MUTATIONS} mutations ({n_small} smaller ones dropped) "
             f"in {clusters['sample'].nunique()} samples")

    flags = association_flags(samples_SNVs)
    clusters = clusters.merge(flags, on=["sample", "chromosome_refseq", "start", "end"], how="left", validate="one_to_one")

    types = classify_cluster_types(paths["clustered_snvs"], paths["sig"])
    clusters = clusters.merge(types, on="Dataset_Cluster_ID", how="left", validate="one_to_one")
    wrong_owner = clusters["_type_sample"].notna() & (clusters["_type_sample"] != clusters["sample"])
    if wrong_owner.any():
        raise SystemExit(f"{int(wrong_owner.sum())} Dataset_Cluster_ID(s) belong to different samples in "
                         f"{paths['mutation_clusters']} and {paths['clustered_snvs']}; the files are out of sync.")
    clusters = clusters.drop(columns="_type_sample")

    het = info.set_index("sample")["_het"]
    aneu = info.set_index("sample")["_aneu"]
    clusters["chromosome"] = clusters["chromosome_refseq"].map(S288C_to_roman)
    clusters["chr_is_heterozygous"] = [c in het.get(s, set()) for s, c in zip(clusters["sample"], clusters["chromosome_refseq"])]
    clusters["chr_is_aneuploid"] = [c in aneu.get(s, set()) for s, c in zip(clusters["sample"], clusters["chromosome_refseq"])]
    clusters["chr_affected"] = clusters["chr_is_heterozygous"] | clusters["chr_is_aneuploid"]
    clusters.insert(1, "genotype", clusters["sample"].map(info.set_index("sample")["genotype"]))
    order = ["sample", "genotype", "Dataset_Cluster_ID", "chromosome", "chromosome_refseq", "start", "end", "length",
             "mutations", "p_value", *ASSOCIATION_COLUMNS.values(), "cluster_type",
             "chr_is_heterozygous", "chr_is_aneuploid", "chr_affected"]
    return clusters[order].sort_values(["sample", "chromosome_refseq", "start"]).reset_index(drop=True)


def build_chromosome_table(info: pd.DataFrame, samples_SNVs: list, clusters: pd.DataFrame, paths: dict) -> pd.DataFrame:
    grid = pd.MultiIndex.from_product([info["sample"], CHROMOSOMES], names=["sample", "chromosome_refseq"])
    counts = pd.DataFrame(index=grid)

    # switches and GC/CO from the pickle (all chromosomes)
    rec = []
    for s in samples_SNVs:
        sw = s.switchesTable
        sw = sw.df if hasattr(sw, "df") else sw
        n_sw = sw["Chromosome"].value_counts() if sw is not None and len(sw) else pd.Series(dtype=int)
        for c in CHROMOSOMES:
            rec.append((s.name, c, int(n_sw.get(c, 0)),
                        len((getattr(s, "GC_dict", None) or {}).get(c, [])),
                        len((getattr(s, "CO_dict", None) or {}).get(c, []))))
    counts = counts.join(pd.DataFrame(rec, columns=["sample", "chromosome_refseq", "n_switches", "n_GC", "n_CO"])
                         .set_index(["sample", "chromosome_refseq"]))

    # clusters
    cl = clusters.assign(n_clusters=1, ssDNA_kb=clusters["length"] / 1000,
                         **{f"n_{c}": clusters[c].astype(float) for c in ASSOCIATION_COLUMNS.values()},
                         **{f"n_type_{t}": (clusters["cluster_type"] == t).astype(int) for t in CLUSTER_TYPES})
    untyped = clusters["cluster_type"].isna() | ~clusters["cluster_type"].isin(CLUSTER_TYPES)
    if untyped.any():
        log.warning(f"{int(untyped.sum())} cluster(s) have no recognised cluster type: "
                    f"{clusters.loc[untyped, 'cluster_type'].value_counts(dropna=False).to_dict()}")
    agg_cols = ["n_clusters", "ssDNA_kb", *[f"n_{c}" for c in ASSOCIATION_COLUMNS.values()],
                *[f"n_type_{t}" for t in CLUSTER_TYPES]]
    per_chr = cl.groupby(["sample", "chromosome_refseq"])[agg_cols].sum()
    per_chr["n_clustered_mutations"] = cl.groupby(["sample", "chromosome_refseq"])["mutations"].sum()
    counts = counts.join(per_chr)

    # scattered mutations
    sc = pd.read_csv(paths["scattered_snvs"], sep="\t", encoding="utf-16")
    counts = counts.join(sc.groupby(["Sample", "Chromosome"]).size().rename("n_scattered_mutations")
                         .rename_axis(["sample", "chromosome_refseq"]))

    # analysed samples: missing = 0; samples not in the analysis stay NaN
    analysed = set(info.loc[info["in_final_analysis"], "sample"])
    in_analysis = counts.index.get_level_values("sample").isin(analysed)
    count_cols = [c for c in COUNT_METRICS if c != "n_total_mutations"]
    counts[count_cols] = counts[count_cols].astype(float)
    counts.loc[in_analysis, count_cols] = counts.loc[in_analysis, count_cols].fillna(0)
    counts.loc[~in_analysis, count_cols] = np.nan
    counts["n_total_mutations"] = counts["n_clustered_mutations"] + counts["n_scattered_mutations"]
    int_cols = [c for c in COUNT_METRICS if c != "ssDNA_kb"]
    counts[int_cols] = counts[int_cols].astype("Int64")
    counts = counts.reset_index()

    meta = info.set_index("sample")
    counts.insert(1, "genotype", counts["sample"].map(meta["genotype"]))
    counts.insert(2, "chromosome", counts["chromosome_refseq"].map(S288C_to_roman))
    counts["is_heterozygous"] = [c in meta.at[s, "_het"] for s, c in zip(counts["sample"], counts["chromosome_refseq"])]
    counts["is_aneuploid"] = [c in meta.at[s, "_aneu"] for s, c in zip(counts["sample"], counts["chromosome_refseq"])]
    counts["is_affected"] = counts["is_heterozygous"] | counts["is_aneuploid"]
    counts["in_rtg_list"] = counts["sample"].map(meta["in_rtg_list"])
    counts["in_final_analysis"] = counts["sample"].map(meta["in_final_analysis"])
    order = ["sample", "genotype", "chromosome", "chromosome_refseq", "is_heterozygous", "is_aneuploid", "is_affected",
             "in_rtg_list", "in_final_analysis", *COUNT_METRICS]
    return counts[order]


MITO_METRICS = ["n_switches", "n_GC", "n_CO", "n_scattered_mutations"]


def mito_counts(info: pd.DataFrame, samples_SNVs: list, clusters: pd.DataFrame, paths: dict) -> pd.DataFrame:
    """Switches / GC / CO / scattered mutations on the mitochondrial genome, per sample.

    They are kept out of _all/_clean (which cover the 16 nuclear chromosomes) but reported, because the
    pipeline's own totals (sample.total_GC/total_CO, the recombination events file, the cluster summary)
    include them.
    """
    on_mito = clusters["chromosome_refseq"] == MITO
    if on_mito.any():
        log.warning(f"{int(on_mito.sum())} cluster(s) are on the mitochondrial genome; they are in the cluster "
                    f"table but not in the sample / chromosome tables.")
    sc = pd.read_csv(paths["scattered_snvs"], sep="\t", encoding="utf-16")
    sc_mito = sc[sc["Chromosome"] == MITO].groupby("Sample").size()
    rows = {}
    for s in samples_SNVs:
        sw = s.switchesTable.df if hasattr(s.switchesTable, "df") else s.switchesTable
        rows[s.name] = {
            "n_switches_mito": int((sw["Chromosome"] == MITO).sum()) if sw is not None and len(sw) else 0,
            "n_GC_mito": len((getattr(s, "GC_dict", None) or {}).get(MITO, [])),
            "n_CO_mito": len((getattr(s, "CO_dict", None) or {}).get(MITO, [])),
            "n_scattered_mutations_mito": int(sc_mito.get(s.name, 0)),
        }
    return pd.DataFrame.from_dict(rows, orient="index").reindex(info["sample"]).astype("Int64")


def build_sample_table(info: pd.DataFrame, chrom: pd.DataFrame, mito: pd.DataFrame) -> pd.DataFrame:
    totals_all = chrom.groupby("sample", sort=False)[COUNT_METRICS].sum(min_count=1)
    totals_clean = chrom[~chrom["is_affected"]].groupby("sample", sort=False)[COUNT_METRICS].sum(min_count=1)
    totals_clean = totals_clean.reindex(totals_all.index)
    # a sample whose every chromosome is affected has 0 clean counts if analysed, NaN otherwise
    analysed = info.set_index("sample")["in_final_analysis"].reindex(totals_all.index)
    all_affected = totals_clean.isna().all(axis=1) & analysed
    totals_clean.loc[all_affected] = 0

    out = info.drop(columns=["_het", "_aneu"]).set_index("sample")
    for m in COUNT_METRICS:
        out[f"{m}_all"] = totals_all[m]
        out[f"{m}_clean"] = totals_clean[m]
    derived = {  # name -> (numerator column, scale, rounding)
        "pct_associated": ("n_associated_any", 100, 2),
        "avg_cluster_mutations": ("n_clustered_mutations", 1, 3),
        "avg_cluster_length": ("ssDNA_kb", 1000, 1),
    }
    for name, (num, scale, digits) in derived.items():
        for v in ("all", "clean"):
            n = out[f"n_clusters_{v}"].astype(float)
            out[f"{name}_{v}"] = (scale * out[f"{num}_{v}"].astype(float) / n).where(n > 0).round(digits)
    for m in COUNT_METRICS:
        if m != "ssDNA_kb":
            for v in ("all", "clean"):
                out[f"{m}_{v}"] = out[f"{m}_{v}"].astype("Int64")
    out = out.join(mito)
    return out.reset_index()


# ------------------------------------------------------------------ checks

def run_checks(sample: pd.DataFrame, chrom: pd.DataFrame, clusters: pd.DataFrame, samples_SNVs: list, paths: dict) -> list:
    """Cross-check the new tables against files the pipeline already produced. Returns a list of failures."""
    failures = []

    def check(name, ok, detail=""):
        log.info(f"[{'PASS' if ok else 'FAIL'}] {name}{(' - ' + detail) if detail and not ok else ''}")
        if not ok:
            failures.append(f"{name}: {detail}")

    def diff(a: pd.Series, b: pd.Series) -> str:
        a, b = a.astype(float), b.astype(float)
        bad = a.index[(a.fillna(-1) != b.fillna(-1))]
        return f"{len(bad)} mismatch(es), e.g. " + ", ".join(f"{i}: {a[i]} vs {b[i]}" for i in bad[:5])

    s = sample.set_index("sample")
    analysed = s[s["in_final_analysis"]].copy()
    # the pipeline's own totals include the mitochondrial genome; compare against nuclear + mito
    for m in MITO_METRICS:
        analysed[f"{m}_all+mito"] = analysed[f"{m}_all"].astype(float) + analysed[f"{m}_mito"].astype(float)
    by_name = {x.name: x for x in samples_SNVs}

    mc = pd.read_csv(paths["mutation_clusters"], sep="\t")
    check("row counts", len(chrom) == len(sample) * 16 and len(clusters) == int((mc["Mutations"] >= MIN_CLUSTER_MUTATIONS).sum()),
          f"sample={len(sample)}, chromosome={len(chrom)}, cluster={len(clusters)}")
    check("every cluster has association flags", clusters["associated_any"].notna().all(),
          f"{int(clusters['associated_any'].isna().sum())} missing")
    check("every cluster has a type", clusters["cluster_type"].isin(CLUSTER_TYPES).all(),
          f"{int((~clusters['cluster_type'].isin(CLUSTER_TYPES)).sum())} without")

    # sums of the chromosome table == sample table
    sums = chrom.groupby("sample")["n_clusters"].sum(min_count=1)
    check("chromosome table sums to sample table (all)", diff(sums.reindex(s.index), s["n_clusters_all"]).startswith("0 "),
          diff(sums.reindex(s.index), s["n_clusters_all"]))

    # existing per-sample cluster summary
    summ = pd.read_csv(paths["summary"]).set_index("Sample")
    common = analysed.index.intersection(summ.index)
    check(f"n_clusters_all == cluster summary 'clusters' ({len(common)} samples)",
          diff(analysed.loc[common, "n_clusters_all"], summ.loc[common, "clusters"]).startswith("0 "),
          diff(analysed.loc[common, "n_clusters_all"], summ.loc[common, "clusters"]))
    check("n_scattered_mutations_all + _mito == cluster summary 'scattered_mutations'",
          diff(analysed.loc[common, "n_scattered_mutations_all+mito"], summ.loc[common, "scattered_mutations"]).startswith("0 "),
          diff(analysed.loc[common, "n_scattered_mutations_all+mito"], summ.loc[common, "scattered_mutations"]))
    check("ssDNA_kb_all == cluster summary 'total_ssDNA_kb'",
          np.allclose(analysed.loc[common, "ssDNA_kb_all"].astype(float), summ.loc[common, "total_ssDNA_kb"].astype(float)),
          "values differ")

    # association CSV (het/aneuploid chromosomes already removed there)
    if os.path.exists(paths["association"]):
        assoc = pd.read_csv(paths["association"])
        g = assoc.groupby("Sample_Name")
        ref = pd.DataFrame({"n": g.size(), "any": g["Clustered_Proximal_"].sum(),
                            "GC": g["GC_Proximal_"].sum(), "CO": g["CO_Proximal_"].sum()}).reindex(analysed.index).fillna(0)
        for col, mine in [("n", "n_clusters_clean"), ("any", "n_associated_any_clean"),
                          ("GC", "n_associated_GC_clean"), ("CO", "n_associated_CO_clean")]:
            check(f"{mine} == association CSV", diff(analysed[mine], ref[col]).startswith("0 "), diff(analysed[mine], ref[col]))
    else:
        log.info(f"Association CSV not found, check skipped: {paths['association']}")

    # cluster_association_chi2.count_associated_clusters (default: het/aneuploid excluded)
    from cluster_association_chi2 import count_associated_clusters
    ca = count_associated_clusters(samples_SNVs, "Clustered_Proximal").set_index("sample").reindex(analysed.index).fillna(0)
    check("n_associated_any_clean == cluster_association_chi2 'associated'",
          diff(analysed["n_associated_any_clean"], ca["associated"]).startswith("0 "), diff(analysed["n_associated_any_clean"], ca["associated"]))
    not_assoc = analysed["n_clusters_clean"].astype(float) - analysed["n_associated_any_clean"].astype(float)
    check("clean not-associated == cluster_association_chi2 'not_associated'",
          diff(not_assoc, ca["not_associated"]).startswith("0 "), diff(not_assoc, ca["not_associated"]))

    # GC / CO totals on the sample objects
    tgc = pd.Series({n: getattr(x, "total_GC", np.nan) for n, x in by_name.items()})
    tco = pd.Series({n: getattr(x, "total_CO", np.nan) for n, x in by_name.items()})
    check("n_GC_all + _mito == sample.total_GC", diff(analysed["n_GC_all+mito"], tgc.reindex(analysed.index)).startswith("0 "),
          diff(analysed["n_GC_all+mito"], tgc.reindex(analysed.index)))
    check("n_CO_all + _mito == sample.total_CO", diff(analysed["n_CO_all+mito"], tco.reindex(analysed.index)).startswith("0 "),
          diff(analysed["n_CO_all+mito"], tco.reindex(analysed.index)))
    n_sw = pd.Series({n: len(x.switchesTable) for n, x in by_name.items()})
    check("n_switches_all + _mito == switches on the sample", diff(analysed["n_switches_all+mito"], n_sw.reindex(analysed.index)).startswith("0 "),
          diff(analysed["n_switches_all+mito"], n_sw.reindex(analysed.index)))

    # recombination events file (het/aneuploid chromosomes removed there)
    if os.path.exists(paths["rec_events"]):
        ev = pd.read_csv(paths["rec_events"], sep="\t", encoding="utf-16")
        ev = ev[ev["Chromosome"] != MITO]   # the file includes mito events; _clean is nuclear only
        ev_counts = ev.groupby(["Sample", "Event"]).size().unstack(fill_value=0)
        in_file = analysed.index.intersection(ev_counts.index)
        for e in ("GC", "CO"):
            if e in ev_counts:
                check(f"n_{e}_clean == recombination events file ({len(in_file)} samples)",
                      diff(analysed.loc[in_file, f"n_{e}_clean"], ev_counts.loc[in_file, e]).startswith("0 "),
                      diff(analysed.loc[in_file, f"n_{e}_clean"], ev_counts.loc[in_file, e]))
    else:
        log.info(f"Recombination events file not found, check skipped: {paths['rec_events']}")

    # unaffected samples: clean == all
    clean_samples = analysed[analysed["n_affected_chr"] == 0]
    same = all((clean_samples[f"{m}_all"].astype(float).fillna(-1) == clean_samples[f"{m}_clean"].astype(float).fillna(-1)).all()
               for m in COUNT_METRICS)
    check(f"samples with no affected chromosomes: _clean == _all ({len(clean_samples)} samples)", same, "differences found")
    return failures


# ------------------------------------------------------------------ main

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sig", type=float, default=SIG, help=f"cluster p-value threshold (default {SIG})")
    p.add_argument("--log", default=LOG_FILE)
    args = p.parse_args()
    sig = args.sig

    os.makedirs(os.path.dirname(args.log), exist_ok=True)
    os.makedirs(OUT_DIR, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s:%(levelname)s: %(message)s",
                        handlers=[logging.FileHandler(args.log, mode="w", encoding="utf-8"), logging.StreamHandler()],
                        force=True)

    paths = {
        "sig": sig,
        "report": "outputs/rtg_risk_report.csv",
        "pickle": f"outputs/partial_pickles/samples_parental_SNPs_{CLUSTER_CALLER}_{sig}_{SNP_NUM}snp.pkl",
        "mutation_clusters": f"data/new_clusters/mutation_clusters/mutation_clusters_pval_{sig}.tsv",
        "clustered_snvs": f"data/new_clusters/clustered_mutations/clustered_SNVs_JT_{CLUST_INTER_MUT_MAX}_{sig}.tsv",
        "scattered_snvs": f"data/new_clusters/scattered_mutations/scattered_SNVs_JT_{CLUST_INTER_MUT_MAX}_{sig}.tsv",
        "summary": f"outputs/clusters/JT/{SNP_NUM}snp/all_JT_cluster_data_pooled_master_{SNP_NUM}snp_{sig}_both_summary.csv",
        "association": f"outputs/associations/JT/{SNP_NUM}snp/master_clusters_association_{sig}_{SNP_NUM}snp_{CLUST_INTER_MUT_MAX}.csv",
        "rec_events": f"outputs/all_recombination_events_haploid_chromosomes_{SNP_NUM}snp.csv",
    }
    for key in ("report", "pickle", "mutation_clusters", "clustered_snvs", "scattered_snvs", "summary"):
        if not os.path.exists(paths[key]):
            raise SystemExit(f"Missing input ({key}): {paths[key]}")
    log.info("Inputs:\n" + "\n".join(f"  {k}: {v}" for k, v in paths.items() if k != "sig"))

    with open(paths["pickle"], "rb") as fh:
        samples_SNVs, _switches_list, _chromosomes = pickle.load(fh)
    log.info(f"Analysed samples in pickle: {len(samples_SNVs)}")

    info = load_sample_info(paths["report"], samples_SNVs)
    clusters = build_cluster_table(info, samples_SNVs, paths)
    chrom = build_chromosome_table(info, samples_SNVs, clusters, paths)
    sample = build_sample_table(info, chrom, mito_counts(info, samples_SNVs, clusters, paths))

    tag = f"{CLUSTER_CALLER}_{sig}_{SNP_NUM}snp"
    outputs = {
        f"{OUT_DIR}/master_sample_table_{tag}.csv": sample,
        f"{OUT_DIR}/master_sample_chromosome_table_{tag}.csv": chrom,
        f"{OUT_DIR}/master_cluster_table_{tag}.csv": clusters,
    }
    for path, df in outputs.items():
        try:
            df.to_csv(path, index=False, encoding="utf-8-sig")
        except PermissionError:  # file is open in Excel (Windows locks it): save next to it instead
            locked = path
            path = path.replace(".csv", f"_{pd.Timestamp.now():%Y%m%d_%H%M}.csv")
            df.to_csv(path, index=False, encoding="utf-8-sig")
            log.warning(f"{locked} is open in another program (Excel?), so this table was saved as {path}")
        log.info(f"Saved: {path} ({len(df)} rows x {df.shape[1]} columns)")

    # summary
    a = sample[sample["in_final_analysis"]]
    log.info(f"Samples: {len(sample)} total, {len(a)} analysed, {int((~sample['in_final_analysis']).sum())} not analysed "
             f"({int(sample.loc[~sample['in_final_analysis'], 'in_rtg_list'].sum())} of them in rtg_list)")
    log.info(f"Analysed samples: {int((a['is_heterozygous'] & ~a['is_aneuploid']).sum())} heterozygous only, "
             f"{int((a['is_aneuploid'] & ~a['is_heterozygous']).sum())} aneuploid only, "
             f"{int((a['is_heterozygous'] & a['is_aneuploid']).sum())} both, "
             f"{int((a['n_affected_chr'] == 0).sum())} with no affected chromosome")
    for m in ("n_clusters", "n_associated_any", "n_GC", "n_CO", "n_switches"):
        tot, cln = a[f"{m}_all"].sum(), a[f"{m}_clean"].sum()
        log.info(f"{m}: {tot} total, {tot - cln} on affected chromosomes ({100 * (tot - cln) / tot:.1f}%)" if tot else f"{m}: 0")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        per_g = a.groupby("genotype").agg(samples=("sample", "size"), with_affected_chr=("n_affected_chr", lambda x: int((x > 0).sum())),
                                          clusters_all=("n_clusters_all", "sum"), clusters_clean=("n_clusters_clean", "sum"))
        log.info("Per genotype (analysed samples):\n" + per_g.to_string())

    failures = run_checks(sample, chrom, clusters, samples_SNVs, paths)
    if failures:
        log.error(f"{len(failures)} check(s) failed:\n  " + "\n  ".join(failures))
        raise SystemExit(1)
    log.info("All checks passed.")


if __name__ == "__main__":
    main()
