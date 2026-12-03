"""
How much do heterozygous / aneuploid ("affected") chromosomes contribute to the cluster, association,
switch and GC/CO results, and do they change the genotype comparisons?

Input: the master tables written by build_master_sample_table.py (run that first):
    outputs/master_tables/master_sample_table_JT_<SIG>_<SNP>snp.csv
    outputs/master_tables/master_sample_chromosome_table_JT_<SIG>_<SNP>snp.csv
    outputs/master_tables/master_cluster_table_JT_<SIG>_<SNP>snp.csv
Only analysed samples (in_final_analysis, i.e. not RTG) are used. Mitochondrial events are not included.

Analyses (one CSV each, in outputs/affected_chromosomes/):
    1_prevalence_by_genotype.csv     samples with het-only / aneuploid-only / both; share of genome affected
    1_prevalence_by_chromosome.csv   how often each chromosome is heterozygous / aneuploid
    2_share_on_affected.csv          % of clusters, mutations, associated clusters, switches, GC, CO on affected
                                     chromosomes, next to the % of the genome those chromosomes make up
                                     (overall, by chromosome category, and by genotype)
    3_observed_vs_expected.csv       chromosome-matched test: counts on affected chromosomes vs what the SAME
                                     chromosome carries in samples of the same genotype where it is unaffected
                                     (O/E > 1 = more than expected). Controls for chromosome size and genotype.
    4_cluster_properties.csv         clusters on affected vs unaffected chromosomes: association rates (real and
                                     random), length, mutations per cluster
    4_cluster_types.csv              cluster-type distribution on affected vs unaffected chromosomes
    5_genotype_tests.csv             each genotype vs the reference (Mann-Whitney, per-Mb rates) in three settings:
                                       all      = all samples, all chromosomes (what the pipeline does for clusters)
                                       clean    = all samples, affected chromosomes removed (rate per remaining Mb)
                                       unaffected_samples = only samples with no affected chromosome
                                     with a flag where p < 0.05 changes between settings
    5_association_tests.csv          association chi2/Fisher per genotype vs reference in the same three settings
    outputs/logs/affected_chromosome_impact.log

Usage (from the MayoMate folder, with myenv active):
    python affected_chromosome_impact.py
    python affected_chromosome_impact.py --reference ung1∆SNPless
"""
import argparse
import logging
import os

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact, mannwhitneyu, poisson

from mayo.settings.chromosome_lengths import chromosomes as CHROMOSOME_LENGTHS, S288C_to_roman
from mayo.settings.genotype_colors import REFERENCE_GENOTYPE as DEFAULT_REFERENCE, genotype_order

# ============================== SETTINGS ==============================
CLUSTER_CALLER, SIG, SNP_NUM = "JT", 0.0001, 1
REFERENCE_GENOTYPE = DEFAULT_REFERENCE
ALPHA = 0.05
OUT_DIR = "outputs/affected_chromosomes"
LOG_FILE = "outputs/logs/affected_chromosome_impact.log"
# =====================================================================

LENGTH_MB = {c: n / 1e6 for c, n in CHROMOSOME_LENGTHS}
GENOME_MB = sum(LENGTH_MB.values())
METRICS = ["n_clusters", "n_clustered_mutations", "n_scattered_mutations", "n_total_mutations", "ssDNA_kb",
           "n_associated_any", "n_associated_GC", "n_associated_CO", "n_associated_random",
           "n_switches", "n_GC", "n_CO"]
RATE_METRICS = ["n_clusters", "ssDNA_kb", "n_clustered_mutations", "n_scattered_mutations", "n_switches", "n_GC", "n_CO"]
CATEGORIES = ["unaffected", "het_only", "aneuploid_only", "het+aneuploid"]

log = logging.getLogger(__name__)


def chromosome_category(row) -> str:
    if row["is_heterozygous"] and row["is_aneuploid"]:
        return "het+aneuploid"
    if row["is_heterozygous"]:
        return "het_only"
    if row["is_aneuploid"]:
        return "aneuploid_only"
    return "unaffected"


def load(sig) -> tuple:
    tag = f"{CLUSTER_CALLER}_{sig}_{SNP_NUM}snp"
    paths = [f"outputs/master_tables/master_{t}_table_{tag}.csv" for t in ("sample", "sample_chromosome", "cluster")]
    for p in paths:
        if not os.path.exists(p):
            raise SystemExit(f"Missing {p}. Run build_master_sample_table.py first.")
    sample, chrom, clusters = (pd.read_csv(p, encoding="utf-8-sig") for p in paths)
    sample = sample[sample["in_final_analysis"]].copy()
    chrom = chrom[chrom["in_final_analysis"]].copy()
    clusters = clusters[clusters["sample"].isin(sample["sample"])].copy()
    chrom["length_Mb"] = chrom["chromosome_refseq"].map(LENGTH_MB)
    chrom["category"] = chrom.apply(chromosome_category, axis=1)
    clusters["is_affected"] = clusters["chr_affected"]
    clusters["category"] = [chromosome_category({"is_heterozygous": h, "is_aneuploid": a})
                            for h, a in zip(clusters["chr_is_heterozygous"], clusters["chr_is_aneuploid"])]
    return sample, chrom, clusters


# ------------------------------------------------------------------ 1. prevalence

def prevalence(sample: pd.DataFrame, chrom: pd.DataFrame, genotypes: list) -> tuple:
    rows = []
    for g in ["ALL"] + genotypes:
        s = sample if g == "ALL" else sample[sample["genotype"] == g]
        c = chrom if g == "ALL" else chrom[chrom["genotype"] == g]
        aff = s["n_affected_chr"] > 0
        rows.append({
            "genotype": g, "samples": len(s),
            "het_only": int((s["is_heterozygous"] & ~s["is_aneuploid"]).sum()),
            "aneuploid_only": int((s["is_aneuploid"] & ~s["is_heterozygous"]).sum()),
            "het_and_aneuploid": int((s["is_heterozygous"] & s["is_aneuploid"]).sum()),
            "any_affected": int(aff.sum()),
            "pct_samples_affected": round(100 * aff.mean(), 1) if len(s) else np.nan,
            "mean_affected_chr_per_affected_sample": round(s.loc[aff, "n_affected_chr"].mean(), 2) if aff.any() else 0,
            "pct_genome_affected": round(100 * c.loc[c["is_affected"], "length_Mb"].sum() / c["length_Mb"].sum(), 2) if len(c) else np.nan,
        })
    by_genotype = pd.DataFrame(rows)

    n = chrom["sample"].nunique()
    by_chr = chrom.groupby(["chromosome_refseq", "chromosome"], sort=False).agg(
        length_Mb=("length_Mb", "first"),
        heterozygous=("is_heterozygous", "sum"), aneuploid=("is_aneuploid", "sum"), affected=("is_affected", "sum"),
    ).reset_index()
    for col in ("heterozygous", "aneuploid", "affected"):
        by_chr[f"pct_samples_{col}"] = (100 * by_chr[col] / n).round(1)
    top = (chrom[chrom["is_affected"]].groupby(["chromosome", "genotype"]).size()
           .groupby(level=0, group_keys=False).nlargest(3))
    by_chr["top_genotypes"] = by_chr["chromosome"].map(
        lambda ch: "; ".join(f"{g} ({n})" for (_, g), n in top[top.index.get_level_values(0) == ch].items()))
    return by_genotype, by_chr.drop(columns="chromosome_refseq")


# ------------------------------------------------------------------ 2. share on affected chromosomes

def share_on_affected(chrom: pd.DataFrame, genotypes: list) -> pd.DataFrame:
    rows = []

    def add(scope, subset_label, df, mask):
        genome_pct = 100 * df.loc[mask, "length_Mb"].sum() / df["length_Mb"].sum() if len(df) else np.nan
        for m in METRICS:
            total, on = df[m].sum(), df.loc[mask, m].sum()
            pct = 100 * on / total if total else np.nan
            rows.append({"scope": scope, "chromosomes": subset_label, "metric": m, "total": round(total, 3),
                         "on_these_chromosomes": round(on, 3), "pct_on_these": round(pct, 2),
                         "pct_of_genome": round(genome_pct, 2),
                         "share_vs_genome": round(pct / genome_pct, 2) if genome_pct else np.nan})

    add("ALL", "affected (any)", chrom, chrom["is_affected"])
    for cat in CATEGORIES[1:]:
        add("ALL", cat, chrom, chrom["category"] == cat)
    for g in genotypes:
        c = chrom[chrom["genotype"] == g]
        if c["is_affected"].any():
            add(g, "affected (any)", c, c["is_affected"])
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ 3. chromosome-matched observed vs expected

def observed_vs_expected(chrom: pd.DataFrame) -> pd.DataFrame:
    """For every affected chromosome instance, the expected count is the mean count of the same chromosome in
    samples of the same genotype where it is unaffected (falling back to all genotypes when a genotype has no
    unaffected instance of that chromosome). O/E pooled over instances; Poisson two-sided p for O given E."""
    rows = []
    unaff = chrom[~chrom["is_affected"]]
    for m in METRICS:
        mean_gc = unaff.groupby(["genotype", "chromosome_refseq"])[m].mean()
        mean_c = unaff.groupby("chromosome_refseq")[m].mean()
        aff = chrom[chrom["is_affected"]].copy()
        exp = [mean_gc.get((g, c), np.nan) for g, c in zip(aff["genotype"], aff["chromosome_refseq"])]
        aff["expected"] = [e if pd.notna(e) else mean_c.get(c, np.nan) for e, c in zip(exp, aff["chromosome_refseq"])]
        aff["fallback"] = pd.isna(exp)
        for label, sub in [("affected (any)", aff)] + [(cat, aff[aff["category"] == cat]) for cat in CATEGORIES[1:]]:
            o, e = sub[m].sum(), sub["expected"].sum()
            if m == "ssDNA_kb" or e == 0:
                p = np.nan  # not a count
            else:
                p = min(1.0, 2 * min(poisson.cdf(o, e), poisson.sf(o - 1, e)))
            rows.append({"metric": m, "chromosomes": label, "instances": len(sub),
                         "observed": round(o, 2), "expected": round(e, 2),
                         "O_over_E": round(o / e, 2) if e else np.nan, "poisson_p": p,
                         "instances_using_all_genotype_baseline": int(sub["fallback"].sum())})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ 4. cluster properties

def cluster_properties(clusters: pd.DataFrame) -> tuple:
    rows = []
    groups = [("unaffected", ~clusters["is_affected"]), ("affected (any)", clusters["is_affected"])] + \
             [(cat, clusters["category"] == cat) for cat in CATEGORIES[1:]]
    base = clusters[~clusters["is_affected"]]
    for label, mask in groups:
        sub = clusters[mask]
        r = {"chromosomes": label, "clusters": len(sub),
             "median_length_bp": sub["length"].median(), "median_mutations": sub["mutations"].median(),
             "mean_mutations": round(sub["mutations"].mean(), 2) if len(sub) else np.nan}
        if label != "unaffected" and len(sub):
            r["length_mannwhitney_p"] = mannwhitneyu(sub["length"], base["length"]).pvalue
            r["mutations_mannwhitney_p"] = mannwhitneyu(sub["mutations"], base["mutations"]).pvalue
        for f in ("associated_any", "associated_GC", "associated_CO", "associated_random"):
            k = int(sub[f].sum())
            r[f"pct_{f}"] = round(100 * k / len(sub), 1) if len(sub) else np.nan
            if label != "unaffected" and len(sub):
                kb = int(base[f].sum())
                r[f"{f}_fisher_p"] = fisher_exact([[k, len(sub) - k], [kb, len(base) - kb]])[1]
        r["pct_any_minus_random"] = round(r["pct_associated_any"] - r["pct_associated_random"], 1) if len(sub) else np.nan
        rows.append(r)
    props = pd.DataFrame(rows)

    types = pd.crosstab(clusters["cluster_type"], clusters["is_affected"].map({False: "unaffected", True: "affected"}))
    types = types.reindex(columns=["unaffected", "affected"], fill_value=0)
    chi2, p, dof, _ = chi2_contingency(types.values)
    pct = (100 * types / types.sum()).round(1).add_prefix("pct_")
    types = pd.concat([types, pct], axis=1).reset_index()
    types.attrs["chi2_p"] = p
    log.info(f"Cluster types affected vs unaffected: chi2 = {chi2:.2f}, dof = {dof}, p = {p:.3g}")
    return props, types


# ------------------------------------------------------------------ 5. genotype conclusions

def settings_frames(sample: pd.DataFrame, chrom: pd.DataFrame) -> dict:
    """Per-sample rates per Mb (and % associated) in the three settings."""
    clean_mb = chrom[~chrom["is_affected"]].groupby("sample")["length_Mb"].sum().reindex(sample["sample"]).fillna(0).values
    out = {}
    for setting in ("all", "clean", "unaffected_samples"):
        s = sample if setting != "unaffected_samples" else sample[sample["n_affected_chr"] == 0]
        suffix = "clean" if setting == "clean" else "all"
        mb = clean_mb if setting == "clean" else np.full(len(sample), GENOME_MB)
        mb = pd.Series(mb, index=sample["sample"]).reindex(s["sample"]).values
        df = pd.DataFrame({"sample": s["sample"].values, "genotype": s["genotype"].values})
        for m in RATE_METRICS:
            df[f"{m}_per_Mb"] = s[f"{m}_{suffix}"].values / np.where(mb > 0, mb, np.nan)
        n = s[f"n_clusters_{suffix}"].values
        df["pct_associated"] = np.where(n > 0, 100 * s[f"n_associated_any_{suffix}"].values / np.where(n > 0, n, 1), np.nan)
        df["_assoc"] = s[f"n_associated_any_{suffix}"].values
        df["_clusters"] = n
        out[setting] = df
    return out


def genotype_tests(frames: dict, reference: str, genotypes: list) -> tuple:
    rows, assoc_rows = [], []
    value_cols = [f"{m}_per_Mb" for m in RATE_METRICS] + ["pct_associated"]
    for setting, df in frames.items():
        ref = df[df["genotype"] == reference]
        for g in genotypes:
            if g == reference:
                continue
            gdf = df[df["genotype"] == g]
            for col in value_cols:
                a, b = gdf[col].dropna(), ref[col].dropna()
                p = mannwhitneyu(a, b, alternative="two-sided").pvalue if len(a) and len(b) else np.nan
                rows.append({"genotype": g, "metric": col, "setting": setting, "n_genotype": len(a), "n_reference": len(b),
                             "median_genotype": a.median() if len(a) else np.nan, "median_reference": b.median() if len(b) else np.nan,
                             "p_mannwhitney": p})
            ka, na = gdf["_assoc"].sum(), gdf["_clusters"].sum()
            kb, nb = ref["_assoc"].sum(), ref["_clusters"].sum()
            r = {"genotype": g, "setting": setting, "samples": len(gdf), "clusters": int(na), "associated": int(ka),
                 "pct_associated": round(100 * ka / na, 2) if na else np.nan,
                 "reference_pct_associated": round(100 * kb / nb, 2) if nb else np.nan}
            if na and nb:
                table = [[nb - kb, kb], [na - ka, ka]]
                try:
                    r["chi2_p"] = chi2_contingency(table)[1]
                except ValueError:
                    r["chi2_p"] = np.nan
                r["fisher_p"] = fisher_exact(table)[1]
            assoc_rows.append(r)
    tests = pd.DataFrame(rows)
    wide = tests.pivot_table(index=["genotype", "metric"], columns="setting", values="p_mannwhitney", aggfunc="first")
    tests = tests.merge(_flag_changes(wide).reset_index(), on=["genotype", "metric"], how="left")
    assoc = pd.DataFrame(assoc_rows)
    awide = assoc.pivot_table(index="genotype", columns="setting", values="fisher_p", aggfunc="first")
    assoc = assoc.merge(_flag_changes(awide).reset_index(), on="genotype", how="left")
    return tests, assoc


def _flag_changes(wide: pd.DataFrame) -> pd.DataFrame:
    sig = wide < ALPHA
    out = pd.DataFrame(index=wide.index)
    for other in ("clean", "unaffected_samples"):
        if other in wide and "all" in wide:
            both = wide["all"].notna() & wide[other].notna()
            out[f"significance_changes_{other}"] = np.where(both, sig["all"] != sig[other], np.nan)
    return out


# ------------------------------------------------------------------ main

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference", default=REFERENCE_GENOTYPE)
    p.add_argument("--sig", type=float, default=SIG)
    p.add_argument("--log", default=LOG_FILE)
    args = p.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(args.log), exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s:%(levelname)s: %(message)s",
                        handlers=[logging.FileHandler(args.log, mode="w", encoding="utf-8"), logging.StreamHandler()],
                        force=True)

    sample, chrom, clusters = load(args.sig)
    genotypes = genotype_order(sorted(sample["genotype"].unique()))
    log.info(f"{len(sample)} analysed samples, {len(genotypes)} genotypes, {len(clusters)} clusters; reference {args.reference}")
    if args.reference not in genotypes:
        raise SystemExit(f"Reference {args.reference} not among genotypes: {genotypes}")

    out = {}
    out["1_prevalence_by_genotype"], out["1_prevalence_by_chromosome"] = prevalence(sample, chrom, genotypes)
    out["2_share_on_affected"] = share_on_affected(chrom, genotypes)
    out["3_observed_vs_expected"] = observed_vs_expected(chrom)
    out["4_cluster_properties"], out["4_cluster_types"] = cluster_properties(clusters)
    out["5_genotype_tests"], out["5_association_tests"] = genotype_tests(settings_frames(sample, chrom), args.reference, genotypes)

    ref_tag = args.reference
    for name, df in out.items():
        path = f"{OUT_DIR}/{name}{'_vs_' + ref_tag if name.startswith('5_') else ''}.csv"
        df.to_csv(path, index=False, encoding="utf-8-sig")
        log.info(f"Saved: {path} ({len(df)} rows)")

    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_rows", 500):
        for name, df in out.items():
            log.info(f"\n===== {name} =====\n{df.to_string(index=False)}")


if __name__ == "__main__":
    main()
