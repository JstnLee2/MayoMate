"""
Do heterozygous / aneuploid ("affected") chromosomes change the number of clusters and the amount of ssDNA
per sample?  Sample-level analysis that uses ONLY these columns of the master sample table:
    sample, genotype, n_affected_chr, n_clusters_all, n_clusters_clean, ssDNA_kb_all, ssDNA_kb_clean
(_all = all 16 nuclear chromosomes; _clean = affected chromosomes removed)

Samples without cluster data (not in the final analysis, mostly RTG samples) are dropped and counted in the log.

Analyses (CSV files in outputs/affected_chromosomes/sample_level/):
    A_overall.csv             all samples pooled: Spearman(n_affected, metric); Mann-Whitney 0 vs >=1 affected;
                              genotype-stratified permutation test (n_affected shuffled WITHIN genotype, so the
                              genotype differences cannot drive the result); genotype-adjusted regression
                              (negative binomial for cluster counts, OLS on log(1+kb) for ssDNA), effect per
                              extra affected chromosome
    B_by_genotype.csv         per genotype: Spearman and Mann-Whitney 0 vs >=1 affected (BH-FDR within metric)
    C_group_summary.csv       the three groups (High 15-16, Mid 8-14, Low 0-7): n, medians, genotype makeup
    C_within_group.csv        independent test inside each group: Spearman(n_affected, metric), the
                              stratified permutation version, plus High 15 vs 16 and Low 0 vs 1-7
    C_between_groups.csv      Kruskal-Wallis across groups and pairwise Mann-Whitney (Holm), pooled and
                              genotype-matched (only genotypes present in both groups, permutation within genotype)
    D_adjusted_subsets.csv    genotype-adjusted effect per affected chromosome for all samples, without the
                              High group (0-14) and for the Low group only (0-7)

    E_strategy_bias.csv       two ways of handling affected chromosomes (S1: remove them, keep all samples;
                              S2: keep them, use only samples with < 8 affected; S0/S3 for context): how much
                              each measure still depends on n_affected within genotype under each strategy
    E_strategy_genotypes.csv  each genotype vs the reference under each strategy (Mann-Whitney, BH)
    E_strategy_agreement.csv  S1 vs S2 per genotype: medians, q-values, whether the significance call agrees
    F_strategy_by_genotype.csv every genotype (reference included) under all four strategies: samples kept,
                              median, fold vs reference, q, whether the call changes vs doing nothing, and
                              Spearman of n_affected vs the measure inside the genotype under S1 and S2
    E/F cover four measures: n_clusters, ssDNA_kb and their per-Mb versions (n_clusters_perMb, ssDNA_kb_perMb),
    divided by the nuclear genome counted: all 16 chromosomes (12.07 Mb) for _all, the unaffected chromosomes
    only for _clean (lengths summed from master_sample_chromosome_table_*.csv next to the input table).
    Per-Mb changes nothing for S0/S2 (same divisor for every sample); it matters for S1/S3, where samples lose
    different amounts of genome.

Usage (from the MayoMate folder):
    python affected_chr_sample_level_tests.py
    python affected_chr_sample_level_tests.py --in <master_sample_table.csv> --out <folder> --reference ung1∆
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import kruskal, mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests

IN_FILE = "outputs/master_tables/master_sample_table_JT_0.0001_1snp.csv"
OUT_DIR = "outputs/affected_chromosomes/sample_level"
EXCLUDE_JL = None   # (from, to) JL sample numbers to drop, set by --exclude-jl
N_PERM = 20000
RNG = np.random.default_rng(1)
METRICS = ["n_clusters_all", "n_clusters_clean", "ssDNA_kb_all", "ssDNA_kb_clean"]
GROUPS = [("High (15-16)", 15, 16), ("Mid (8-14)", 8, 14), ("Low (0-7)", 0, 7)]
# nuclear chromosome lengths (bp), same values as mayo/settings/chromosome_lengths.py; copied so this script
# runs without importing the mayo package
CHR_LENGTH_BP = {
    "ref|NC_001133|": 230218, "ref|NC_001134|": 813184, "ref|NC_001135|": 319343, "ref|NC_001136|": 1531933,
    "ref|NC_001137|": 576070, "ref|NC_001138|": 270161, "ref|NC_001139|": 1090940, "ref|NC_001140|": 562643,
    "ref|NC_001141|": 439888, "ref|NC_001142|": 745751, "ref|NC_001143|": 666816, "ref|NC_001144|": 1078177,
    "ref|NC_001145|": 924431, "ref|NC_001146|": 784333, "ref|NC_001147|": 1091291, "ref|NC_001148|": 948066}
GENOME_MB = sum(CHR_LENGTH_BP.values()) / 1e6

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
warnings.filterwarnings("ignore")


def load():
    d = pd.read_csv(IN_FILE, encoding="utf-8-sig")
    d = d[["sample", "genotype", "n_affected_chr", *METRICS]]
    if EXCLUDE_JL:
        lo, hi = EXCLUDE_JL
        jl = d["sample"].str.extract(r"^JL0*(\d+)", expand=False).astype(float)
        drop = jl.between(lo, hi)
        print(f"Excluding {int(drop.sum())} samples JL{lo}-JL{hi} (genotype unknown): {sorted(d.loc[drop, 'sample'])}")
        d = d[~drop]
    missing = d[METRICS].isna().any(axis=1)
    print(f"{len(d)} samples in table; {missing.sum()} have no cluster data and are dropped "
          f"(n_affected of dropped: {d.loc[missing, 'n_affected_chr'].value_counts().sort_index().to_dict()})")
    d = d[~missing].copy()
    add_per_mb(d)
    d["group"] = None
    for name, lo, hi in GROUPS:
        d.loc[d.n_affected_chr.between(lo, hi), "group"] = name
    d["affected_any"] = d.n_affected_chr > 0
    return d


def add_per_mb(d):
    """Mb_all / Mb_clean = nuclear genome size counted (all 16 chromosomes / unaffected ones only), read from
    the per-chromosome master table next to IN_FILE; then <measure>_perMb_<all|clean> = measure / Mb.
    Samples with all 16 affected get Mb_clean 0 and NaN per-Mb clean values (no genome left)."""
    chrom_file = os.path.join(os.path.dirname(IN_FILE),
                              os.path.basename(IN_FILE).replace("master_sample_table", "master_sample_chromosome_table"))
    c = pd.read_csv(chrom_file, encoding="utf-8-sig", usecols=["sample", "chromosome_refseq", "is_affected"])
    unknown = set(c.chromosome_refseq) - set(CHR_LENGTH_BP)
    if unknown:
        raise SystemExit(f"{chrom_file}: no length for {unknown}")
    c["Mb"] = c.chromosome_refseq.map(CHR_LENGTH_BP) / 1e6
    affected_mb = c[c.is_affected].groupby("sample").Mb.sum()
    n_chr = c.groupby("sample").size()
    bad = d["sample"][n_chr.reindex(d["sample"]).fillna(0).to_numpy() != 16]
    if len(bad):
        raise SystemExit(f"{chrom_file}: not 16 chromosome rows for {list(bad)[:10]}")
    d["Mb_all"] = GENOME_MB
    d["Mb_clean"] = GENOME_MB - d["sample"].map(affected_mb).fillna(0).to_numpy()
    for base in ["n_clusters", "ssDNA_kb"]:
        for ver in ["all", "clean"]:
            mb = d[f"Mb_{ver}"].where(d[f"Mb_{ver}"] > 1e-9)
            d[f"{base}_perMb_{ver}"] = d[f"{base}_{ver}"] / mb
    print(f"Per-Mb: genome {GENOME_MB:.3f} Mb; Mb_clean median {d.Mb_clean.median():.2f}, min {d.Mb_clean.min():.2f}")


def spearman(x, y):
    if len(x) < 4 or x.nunique() < 2 or y.nunique() < 2:
        return np.nan, np.nan
    r = spearmanr(x, y)
    return r.statistic, r.pvalue


def mwu(a, b):
    if len(a) < 2 or len(b) < 2:
        return np.nan
    return mannwhitneyu(a, b, alternative="two-sided").pvalue


def stratified_perm(df, x, y, n_perm=N_PERM):
    """Weighted mean of within-genotype Spearman rho; p from shuffling x within each genotype."""
    parts = []
    for _, g in df.groupby("genotype"):
        if len(g) >= 3 and g[x].nunique() > 1 and g[y].nunique() > 1:
            parts.append((g[x].rank().to_numpy(), g[y].rank().to_numpy()))
    if not parts:
        return np.nan, np.nan, 0

    def stat(pairs):
        num = den = 0.0
        for rx, ry in pairs:
            rho = np.corrcoef(rx, ry)[0, 1]
            num += rho * len(rx)
            den += len(rx)
        return num / den

    obs = stat(parts)
    null = np.empty(n_perm)
    for i in range(n_perm):
        null[i] = stat([(RNG.permutation(rx), ry) for rx, ry in parts])
    p = (np.sum(np.abs(null) >= abs(obs) - 1e-12) + 1) / (n_perm + 1)
    return obs, p, sum(len(rx) for rx, _ in parts)


def adjusted_model(df, metric):
    """Effect of one extra affected chromosome, genotype held fixed."""
    d = df.copy()
    if metric.startswith("n_clusters"):
        # per-Mb clusters: model the count with log(Mb) as offset, so the rate ratio is per Mb
        count, offset, label = metric, None, "NB rate ratio / chr"
        if "_perMb_" in metric:
            ver = metric.rsplit("_", 1)[1]
            count, label = f"n_clusters_{ver}", "NB rate ratio (per Mb) / chr"
            d = d[d[f"Mb_{ver}"] > 1e-9]
            offset = np.log(d[f"Mb_{ver}"]).to_numpy()
        # estimate the NB dispersion, then fit the GLM with it
        nb = smf.negativebinomial(f"{count} ~ n_affected_chr + C(genotype)", d, offset=offset).fit(disp=0, maxiter=200)
        m = smf.glm(f"{count} ~ n_affected_chr + C(genotype)", d, offset=offset,
                    family=sm.families.NegativeBinomial(alpha=nb.params["alpha"])).fit()
        b, lo, hi = m.params["n_affected_chr"], *m.conf_int().loc["n_affected_chr"]
        return label, np.exp(b), np.exp(lo), np.exp(hi), m.pvalues["n_affected_chr"]
    d = d[d[metric].notna()]
    d["y"] = np.log1p(d[metric])
    m = smf.ols("y ~ n_affected_chr + C(genotype)", d).fit(cov_type="HC3")
    b, lo, hi = m.params["n_affected_chr"], *m.conf_int().loc["n_affected_chr"]
    return "fold change in (1+kb) / chr", np.exp(b), np.exp(lo), np.exp(hi), m.pvalues["n_affected_chr"]


def overall(d):
    rows = []
    for m in METRICS:
        rho, p = spearman(d.n_affected_chr, d[m])
        srho, sp, sn = stratified_perm(d, "n_affected_chr", m)
        model, est, lo, hi, mp = adjusted_model(d, m)
        rows.append(dict(metric=m, n=len(d),
                         median_0_affected=d.loc[~d.affected_any, m].median(),
                         median_ge1_affected=d.loc[d.affected_any, m].median(),
                         mwu_p_0_vs_ge1=mwu(d.loc[~d.affected_any, m], d.loc[d.affected_any, m]),
                         spearman_rho_pooled=rho, spearman_p_pooled=p,
                         within_genotype_rho=srho, within_genotype_perm_p=sp, n_in_perm=sn,
                         adj_model=model, adj_effect=est, adj_ci_low=lo, adj_ci_high=hi, adj_p=mp))
    return pd.DataFrame(rows)


def by_genotype(d):
    rows = []
    for gt, g in d.groupby("genotype"):
        n0, n1 = (~g.affected_any).sum(), g.affected_any.sum()
        for m in METRICS:
            rho, p = spearman(g.n_affected_chr, g[m])
            rows.append(dict(genotype=gt, metric=m, n=len(g), n_0_affected=n0, n_ge1_affected=n1,
                             max_affected=g.n_affected_chr.max(),
                             median_0=g.loc[~g.affected_any, m].median(), median_ge1=g.loc[g.affected_any, m].median(),
                             mwu_p=mwu(g.loc[~g.affected_any, m], g.loc[g.affected_any, m]) if min(n0, n1) >= 3 else np.nan,
                             spearman_rho=rho, spearman_p=p))
    out = pd.DataFrame(rows)
    for col in ["mwu_p", "spearman_p"]:
        out[col.replace("_p", "_q")] = np.nan
        for m in METRICS:
            sel = (out.metric == m) & out[col].notna()
            if sel.any():
                out.loc[sel, col.replace("_p", "_q")] = multipletests(out.loc[sel, col], method="fdr_bh")[1]
    return out


def groups(d):
    summ, within = [], []
    for name, lo, hi in GROUPS:
        g = d[d.group == name]
        comp = "; ".join(f"{k} {v}" for k, v in g.genotype.value_counts().items())
        row = dict(group=name, n=len(g), n_genotypes=g.genotype.nunique(), genotypes=comp)
        for m in METRICS:
            row[f"median_{m}"] = g[m].median()
            row[f"mean_{m}"] = round(g[m].mean(), 2)
        summ.append(row)
        for m in METRICS:
            rho, p = spearman(g.n_affected_chr, g[m])
            srho, sp, sn = stratified_perm(g, "n_affected_chr", m)
            r = dict(group=name, metric=m, n=len(g), spearman_rho=rho, spearman_p=p,
                     within_genotype_rho=srho, within_genotype_perm_p=sp, n_in_perm=sn)
            if name.startswith("High"):
                a, b = g.loc[g.n_affected_chr == 15, m], g.loc[g.n_affected_chr == 16, m]
                r.update(sub_test="15 vs 16", sub_n=f"{len(a)} vs {len(b)}",
                         sub_median=f"{a.median()} vs {b.median()}", sub_mwu_p=mwu(a, b))
            if name.startswith("Low"):
                a, b = g.loc[g.n_affected_chr == 0, m], g.loc[g.n_affected_chr > 0, m]
                r.update(sub_test="0 vs 1-7", sub_n=f"{len(a)} vs {len(b)}",
                         sub_median=f"{a.median()} vs {b.median():.1f}", sub_mwu_p=mwu(a, b))
            within.append(r)
    return pd.DataFrame(summ), pd.DataFrame(within)


def between(d):
    rows = []
    names = [n for n, _, _ in GROUPS]
    pairs = [(names[i], names[j]) for i in range(3) for j in range(i + 1, 3)]
    for m in METRICS:
        kw = kruskal(*[d.loc[d.group == n, m] for n in names]).pvalue
        raw = [mwu(d.loc[d.group == a, m], d.loc[d.group == b, m]) for a, b in pairs]
        holm = multipletests(raw, method="holm")[1]
        for (a, b), p, q in zip(pairs, raw, holm):
            # genotype-matched: only genotypes with samples in both groups; shuffle group label within genotype
            sub = d[d.group.isin([a, b])]
            shared = [gt for gt, g in sub.groupby("genotype") if g.group.nunique() == 2]
            sub = sub[sub.genotype.isin(shared)].assign(is_a=lambda x: (x.group == a).astype(int))
            srho, sp, sn = stratified_perm(sub, "is_a", m) if shared else (np.nan, np.nan, 0)
            rows.append(dict(metric=m, kruskal_p_all_groups=kw, comparison=f"{a} vs {b}",
                             median_a=d.loc[d.group == a, m].median(), median_b=d.loc[d.group == b, m].median(),
                             mwu_p=p, mwu_p_holm=q, matched_genotypes="; ".join(shared), matched_n=sn,
                             matched_rho_a_higher=srho, matched_perm_p=sp))
    return pd.DataFrame(rows)


def subsets(d):
    """Genotype-adjusted effect per affected chromosome, dropping the high-affected samples step by step."""
    rows = []
    for label, sub in [("All samples (0-16)", d), ("Without High (0-14)", d[d.n_affected_chr <= 14]),
                       ("Low only (0-7)", d[d.n_affected_chr <= 7])]:
        for m in METRICS:
            model, est, lo, hi, p = adjusted_model(sub, m)
            rows.append(dict(subset=label, metric=m, n=len(sub), adj_model=model,
                             adj_effect=est, adj_ci_low=lo, adj_ci_high=hi, adj_p=p))
    return pd.DataFrame(rows)


STRATEGIES = [   # (name, which samples, which columns)
    ("S0 all samples, nothing removed", lambda d: d, "all"),
    ("S1 all samples, affected chr removed", lambda d: d[d.n_affected_chr < 16], "clean"),
    ("S2 low samples (0-7), nothing removed", lambda d: d[d.n_affected_chr <= 7], "all"),
    ("S3 low samples (0-7), affected chr removed", lambda d: d[d.n_affected_chr <= 7], "clean"),
]
BASE_METRICS = ["n_clusters", "ssDNA_kb", "n_clusters_perMb", "ssDNA_kb_perMb"]   # perMb = per Mb of genome counted


def strategies(d, reference):
    """Two ways of handling affected chromosomes, plus the do-nothing and do-both versions:
    S1 removes them from every sample (samples with all 16 affected have no genome left and are dropped);
    S2 keeps them but uses only samples with < 8 affected.
    bias:      is the measure still tied to n_affected within genotype under that strategy?
    genotypes: each genotype vs the reference (Mann-Whitney, BH within strategy x measure)
    agreement: S1 vs S2 side by side per genotype"""
    bias, gts = [], []
    for name, pick, ver in STRATEGIES:
        sub = pick(d)
        for base in BASE_METRICS:
            m = f"{base}_{ver}"
            srho, sp, sn = stratified_perm(sub, "n_affected_chr", m)
            _, est, lo, hi, p = adjusted_model(sub, m)
            bias.append(dict(strategy=name, measure=base, column=m, n_samples=len(sub),
                             n_dropped=len(d) - len(sub), n_with_affected=int((sub.n_affected_chr > 0).sum()),
                             within_genotype_rho=srho, within_genotype_perm_p=sp,
                             adj_pct_per_chr=(est - 1) * 100, adj_ci_low=(lo - 1) * 100, adj_ci_high=(hi - 1) * 100, adj_p=p))
            ref = sub.loc[sub.genotype == reference, m]
            rows = []
            for gt, g in sub.groupby("genotype"):
                if gt == reference:
                    continue
                rows.append(dict(strategy=name, measure=base, genotype=gt, n=len(g), n_reference=len(ref),
                                 median=g[m].median(), median_reference=ref.median(),
                                 ratio_to_reference=g[m].median() / ref.median() if ref.median() else np.nan,
                                 mwu_p=mwu(g[m], ref) if len(g) >= 3 else np.nan))
            r = pd.DataFrame(rows)
            ok = r.mwu_p.notna()
            r["mwu_q"] = np.nan
            r.loc[ok, "mwu_q"] = multipletests(r.loc[ok, "mwu_p"], method="fdr_bh")[1]
            gts.append(r)
    gts = pd.concat(gts, ignore_index=True)

    s1, s2 = STRATEGIES[1][0], STRATEGIES[2][0]
    a = gts[gts.strategy == s1].set_index(["measure", "genotype"])
    b = gts[gts.strategy == s2].set_index(["measure", "genotype"])
    agree = a[["n", "median", "ratio_to_reference", "mwu_q"]].add_suffix("_S1_removed").join(
        b[["n", "median", "ratio_to_reference", "mwu_q"]].add_suffix("_S2_low_only"), how="outer").reset_index()
    agree["sig_S1"] = agree.mwu_q_S1_removed < 0.05
    agree["sig_S2"] = agree.mwu_q_S2_low_only < 0.05
    agree["same_call"] = agree.sig_S1 == agree.sig_S2
    agree["samples_lost_S2"] = agree.n_S1_removed - agree.n_S2_low_only
    return pd.DataFrame(bias), gts, agree


def strategy_wide(d, gts, reference):
    """One row per genotype x measure, every strategy side by side (reference genotype included), plus how
    much of the genotype each strategy touches and whether the measure still tracks n_affected inside it."""
    tags = {name: name.split()[0] for name, _, _ in STRATEGIES}
    rows = []
    for gt, g in d.groupby("genotype"):
        for base in BASE_METRICS:
            r = dict(genotype=gt, measure=base, is_reference=gt == reference, n_total=len(g),
                     n_affected_1_7=int(g.n_affected_chr.between(1, 7).sum()),
                     n_affected_8_15=int(g.n_affected_chr.between(8, 15).sum()),
                     n_affected_16=int((g.n_affected_chr == 16).sum()))
            r["profile"] = ("no affected samples" if r["n_affected_1_7"] + r["n_affected_8_15"] + r["n_affected_16"] == 0
                            else "only 1-7 affected" if r["n_affected_8_15"] + r["n_affected_16"] == 0 else "has 8+ affected")
            for name, pick, ver in STRATEGIES:
                t, sub = tags[name], pick(g)
                m = f"{base}_{ver}"
                r[f"n_{t}"] = len(sub)
                r[f"median_{t}"] = sub[m].median() if len(sub) else np.nan
                hit = gts[(gts.strategy == name) & (gts.measure == base) & (gts.genotype == gt)]
                r[f"ratio_{t}"] = hit.ratio_to_reference.iloc[0] if len(hit) else (1.0 if gt == reference else np.nan)
                r[f"q_{t}"] = hit.mwu_q.iloc[0] if len(hit) else np.nan
                if t in ("S1", "S2"):
                    rho, p = spearman(sub.n_affected_chr, sub[m]) if len(sub) >= 4 else (np.nan, np.nan)
                    r[f"rho_affected_{t}"], r[f"p_affected_{t}"] = rho, p
            for t in ("S1", "S2"):
                q0, q = r["q_S0"], r[f"q_{t}"]
                r[f"call_{t}_vs_S0"] = ("" if pd.isna(q) or pd.isna(q0) else
                                        "same" if (q < 0.05) == (q0 < 0.05) else ("gained" if q < 0.05 else "lost"))
            rows.append(r)
    return pd.DataFrame(rows)


def main():
    global IN_FILE, OUT_DIR, EXCLUDE_JL
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_file", default=IN_FILE)
    ap.add_argument("--out", dest="out_dir", default=OUT_DIR)
    ap.add_argument("--reference", default="ung1∆", help="control genotype for the genotype comparisons (default ung1∆)")
    ap.add_argument("--exclude-jl", nargs=2, type=int, metavar=("FROM", "TO"),
                    help="drop samples JL<FROM> to JL<TO> inclusive, e.g. 828 858")
    args = ap.parse_args()
    IN_FILE, OUT_DIR, EXCLUDE_JL = args.in_file, args.out_dir, args.exclude_jl
    print(f"Control genotype for genotype comparisons: {args.reference}")
    os.makedirs(OUT_DIR, exist_ok=True)
    d = load()
    print(f"{len(d)} samples analysed; groups: {d.group.value_counts().to_dict()}")
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 80)
    res = {
        "A_overall": overall(d),
        "B_by_genotype": by_genotype(d),
    }
    res["C_group_summary"], res["C_within_group"] = groups(d)
    res["C_between_groups"] = between(d)
    res["D_adjusted_subsets"] = subsets(d)
    res["E_strategy_bias"], res["E_strategy_genotypes"], res["E_strategy_agreement"] = strategies(d, args.reference)
    res["F_strategy_by_genotype"] = strategy_wide(d, res["E_strategy_genotypes"], args.reference)
    for k, v in res.items():
        v.to_csv(os.path.join(OUT_DIR, f"{k}.csv"), index=False)
        print(f"\n===== {k} =====")
        print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
