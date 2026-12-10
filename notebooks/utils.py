"""Data loading, processing and statistics for the DNA fiber assay notebooks.

Two levels of statistics are available:

* `u_test`          : Mann-Whitney U on individual fibers of ONE experiment, with
                      correction for multiple comparisons. Every fiber counts as
                      an independent observation, so use it as a description of
                      that experiment.
* `replicate_test`  : test on the MEANS OF REPLICATES (n = independent
                      experiments). This is the one to base conclusions on
                      (Lord et al., J Cell Biol 2020, "SuperPlots").
"""

import os
import re

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


# =====================================================
# 1. LOADING
# =====================================================

def load_data(dir, pixel_size=1):
    """Read every ImageJ/Fiji measurement CSV below `dir` into one table.

    `pixel_size` (µm per pixel) converts Length from pixels to µm.
    `Sample_name` is left empty: fill it with `name_samples`.
    """
    dfs = []

    for root, dirs, files in os.walk(dir):
        dirs.sort()
        for filename in sorted(files):
            if not filename.lower().endswith(".csv"):
                continue

            path = os.path.join(root, filename)
            df = pd.read_csv(path)

            # If everything ended up in one column, try semicolon
            if df.shape[1] == 1:
                df = pd.read_csv(path, sep=";")

            df["File"] = os.path.splitext(filename)[0].replace(" ", "_")
            df["Path"] = path
            dfs.append(df)

    if not dfs:
        raise FileNotFoundError(f"No CSV files found in {dir!r}. Check the path.")

    data = pd.concat(dfs, ignore_index=True)
    data["Length"] = data["Length"] * pixel_size
    data["ROI"] = data["Label"].str.split(":").str[1]
    data["Sample_name"] = None

    return data[["Sample_name", "File", "Measurement_type", "Length", "ROI", "Path"]]


def name_samples(data, rules):
    """Fill `Sample_name` from the file name.

    `rules` is an ordered list of (regular expression, sample name); the FIRST
    match wins, so put the specific rules first. The sample name may use regex
    groups, e.g. (r"(MGS\\d)", r"\\1"). Raises an error if a file matches no rule.
    """
    def parse(filename):
        for pattern, name in rules:
            match = re.search(pattern, filename)
            if match:
                return match.expand(name)
        return None

    data = data.copy()
    data["Sample_name"] = data["File"].map(parse)
    unknown = data.loc[data["Sample_name"].isna(), "File"].unique()
    if len(unknown):
        raise ValueError(f"No sample name rule matches these files: {list(unknown)}")
    return data


def data_subset(df, measurement_type):
    """Rows of one measurement type: "Fiber_length" or "Interorigin_distance"."""
    return df[df["Measurement_type"] == measurement_type].copy()


# =====================================================
# 2. PROCESSING
# =====================================================

def speed_processing(df, conversion_factor, time):
    """Replication speed (kb/min) of each fiber.

    Consecutive rows of one CSV are the two labelled tracks of one fiber; their
    lengths are summed: speed = (track 1 + track 2) * conversion_factor / time.
    `time` must therefore be the labelling time that corresponds to BOTH tracks.

    CSV files with an odd number of tracks cannot be paired and are left out.
    Tracks are paired within a file PATH: the same file name can exist in several
    imaging folders, and pairing by name would join tracks of different images.
    """
    counts = df.groupby("Path").size()
    odd_files = counts[counts % 2 != 0].index.tolist()

    if odd_files:
        print("These files contain an odd number of tracks and are left out:")
        print(*odd_files, sep="\n")
        df = df[~df["Path"].isin(odd_files)]
    else:
        print("All files contain an even number of tracks.")

    df = df.copy()
    df["Index"] = df.groupby("Path").cumcount() // 2

    fibers = df.groupby(["Path", "Index"], as_index=False).agg(
        Total_Length=("Length", "sum"),
        ROI=("ROI", list),
        File=("File", "first"),
        Sample_name=("Sample_name", "first"),
    )
    fibers["Speed_kb_min"] = fibers["Total_Length"] * conversion_factor / time
    return fibers[["Sample_name", "File", "Speed_kb_min", "ROI", "Path"]]


def iod_processing(df, conversion_factor):
    """Inter-origin distance in kb."""
    df = df.copy()
    df["IOD_kb"] = df["Length"] * conversion_factor
    return df[["Sample_name", "File", "IOD_kb", "ROI", "Path"]]


def load_replicates(experiments, rules, pixel_size, conversion_factor, time, samples=None):
    """Load several independent experiments; returns (speed, iod).

    `experiments` is a list of dicts with the keys
        "replicate" : name of the experiment, the same for all its samples
        "path"      : folder with the CSV files (or a list of folders)
    `rules` : see `name_samples`.  `samples` : keep only these samples.
    Both tables get a `Replicate` column.
    """
    speeds, iods = [], []
    for exp in experiments:
        paths = exp["path"] if isinstance(exp["path"], (list, tuple)) else [exp["path"]]
        print(f"--- {exp['replicate']}")
        data = pd.concat([load_data(p, pixel_size) for p in paths], ignore_index=True)
        data = name_samples(data, rules)
        if samples is not None:
            data = data[data["Sample_name"].isin(samples)]
        speed = speed_processing(data_subset(data, "Fiber_length"), conversion_factor, time)
        iod = iod_processing(data_subset(data, "Interorigin_distance"), conversion_factor)
        for table, collected in ((speed, speeds), (iod, iods)):
            table.insert(1, "Replicate", exp["replicate"])
            collected.append(table)
    return pd.concat(speeds, ignore_index=True), pd.concat(iods, ignore_index=True)


def outliers(df, col, q1=0.25, q2=0.75, by="Sample_name"):
    """Rows outside the Tukey fences (Q1 - 1.5 IQR, Q3 + 1.5 IQR).

    The fences are computed within each `by` group (a column or list of columns).
    Fences over the pooled data (by=None) mostly remove values from the samples
    that really differ from the rest, which hides true effects.
    """
    if by is None:
        low, high = df[col].quantile(q1), df[col].quantile(q2)
    else:
        groups = df.groupby(by)[col]
        low = groups.transform(lambda s: s.quantile(q1))
        high = groups.transform(lambda s: s.quantile(q2))
    iqr = high - low
    return df[(df[col] < low - 1.5 * iqr) | (df[col] > high + 1.5 * iqr)]


def description_stats(df, col, by="Sample_name"):
    """Count, mean, median, SD and quartiles per sample."""
    return df.groupby(by)[col].agg(
        Count="count",
        Mean="mean",
        Median="median",
        SD="std",
        Q1=lambda s: s.quantile(0.25),
        Q3=lambda s: s.quantile(0.75),
    )


# =====================================================
# 3. STATISTICS
# =====================================================

CORRECTION_NAMES = {
    "dunnett": "Dunnett", "holm": "Holm", "bonferroni": "Bonferroni",
    "fdr_bh": "Benjamini–Hochberg", None: "uncorrected",
}


def adjust_p(p, correction="holm"):
    """Correct p-values for multiple comparisons; NaN stays NaN.

    correction : "holm", "bonferroni", "fdr_bh", ... (statsmodels) or None.
    """
    p = pd.Series(p, dtype=float)
    if correction is None:
        return p
    adjusted = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    if ok.any():
        adjusted[ok] = multipletests(p[ok], method=correction)[1]
    return adjusted


def u_test(df, col, control_sample, sample_order=None, correction="holm"):
    """Two-sided Mann-Whitney U: every sample against the control, on fibers.

    p-value       : raw
    p_adj         : corrected over all comparisons of this table -> use this one
    Cliffs_delta  : effect size, P(sample > control) - P(sample < control), from
                    -1 to 1; |delta| ~ 0.15 small, 0.33 medium, 0.47 large
    """
    samples = list(sample_order) if sample_order is not None else sorted(df["Sample_name"].unique())
    if control_sample not in samples:
        raise ValueError(f"Control {control_sample!r} is not one of {samples}")
    control = df.loc[df["Sample_name"] == control_sample, col].dropna()

    results = []
    for sample in samples:
        if sample == control_sample:
            continue
        values = df.loc[df["Sample_name"] == sample, col].dropna()
        if values.empty or control.empty:
            raise ValueError(f"No {col} values for {sample!r} or {control_sample!r}")
        u, p = stats.mannwhitneyu(values, control, alternative="two-sided")
        results.append({
            "Group_1": control_sample,
            "Group_2": sample,
            "Group_1_n": len(control),
            "Group_2_n": len(values),
            "Median_1": control.median(),
            "Median_2": values.median(),
            "U": u,
            "Cliffs_delta": 2 * u / (len(values) * len(control)) - 1,
            "p-value": p,
        })

    final = pd.DataFrame(results)
    final["p_adj"] = adjust_p(final["p-value"], correction)
    final["Correction"] = (CORRECTION_NAMES.get(correction, correction) if len(final) > 1
                           else "none needed (one comparison)")
    return final


def u_test_by_replicate(df, col, control_sample, sample_order=None, correction="holm"):
    """`u_test` in every experiment separately: is the effect seen each time?"""
    tables = []
    for replicate, sub in df.groupby("Replicate", sort=False):
        present = [s for s in (sample_order or sorted(sub["Sample_name"].unique()))
                   if (sub["Sample_name"] == s).any()]
        if control_sample not in present or len(present) < 2:
            continue
        table = u_test(sub, col, control_sample, present, correction)
        table.insert(0, "Replicate", replicate)
        tables.append(table)
    return pd.concat(tables, ignore_index=True)


def replicate_means(df, col, stat="mean"):
    """One value per sample and experiment: the mean (or median) of its fibers."""
    return (df.groupby(["Sample_name", "Replicate"], sort=False)[col]
              .agg(**{col: stat, "n_fibers": "count"}).reset_index())


def replicate_test(df, col, control_sample, sample_order=None, stat="mean",
                   correction="dunnett", alpha=0.05, seed=0):
    """Compare samples with the control on the means of replicates.

    Model: log(replicate mean) = sample + experiment (randomised block design).
    The experiment term removes day-to-day shifts that affect all samples alike;
    the log makes effects relative (fold change vs control). With two samples this
    is exactly the paired t-test on log means. Samples may be missing in some
    experiments, but only experiments that contain the control and a sample say
    anything about that sample.

    stat       : "mean" or "median" of the fibers of each replicate
    correction : "dunnett" (many samples vs one control, the default), or
                 "holm", "bonferroni", "fdr_bh", None applied to the t-test p-values

    Columns: Fold = ratio to control (geometric mean over experiments),
    CI_low/CI_high = confidence interval of Fold (simultaneous for "dunnett",
    per comparison otherwise), p-value = raw, p_adj = corrected.
    `.attrs["omnibus"]` holds the F-test "is there any difference among samples".
    """
    if sample_order is not None:
        df = df[df["Sample_name"].isin(sample_order)]
    means = replicate_means(df.dropna(subset=[col]), col, stat)
    samples = [s for s in (sample_order or sorted(means["Sample_name"].unique()))
               if (means["Sample_name"] == s).any()]
    if control_sample not in samples:
        raise ValueError(f"Control {control_sample!r} is not one of {samples}")
    replicates = list(means["Replicate"].unique())
    others = [s for s in samples if s != control_sample]
    if (means[col] <= 0).any():
        raise ValueError(f"{col} must be positive for the log-scale test")

    # Design matrix: intercept, experiments (blocks), samples vs control
    y = np.log(means[col].to_numpy(float))
    block = np.column_stack([np.ones(len(means))] +
                            [(means["Replicate"] == r).to_numpy(float) for r in replicates[1:]])
    effect = np.column_stack([(means["Sample_name"] == s).to_numpy(float) for s in others])
    X = np.hstack([block, effect])
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError("Some samples never share an experiment with the control (directly or "
                         "through other samples), so they cannot be compared.")
    dof = len(y) - X.shape[1]

    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    k = len(others)
    table = pd.DataFrame({
        "Group_1": control_sample,
        "Group_2": others,
        "n_replicates_1": int((means["Sample_name"] == control_sample).sum()),
        "n_replicates_2": [int((means["Sample_name"] == s).sum()) for s in others],
        "n_fibers_1": int(means.loc[means["Sample_name"] == control_sample, "n_fibers"].sum()),
        "n_fibers_2": [int(means.loc[means["Sample_name"] == s, "n_fibers"].sum()) for s in others],
        "Fold": np.exp(beta[-k:]),
    })
    new = ["CI_low", "CI_high", "t", "df", "p-value", "p_adj"]
    table["Correction"] = (CORRECTION_NAMES.get(correction, correction) if k > 1
                           else "none needed (one comparison)")
    table.attrs["omnibus"] = None
    if dof < 1:
        print("WARNING: only one replicate: the replicate-level test is impossible.")
        table[new] = np.nan
        return table

    rss = float(np.sum((y - X @ beta) ** 2))
    cov = np.linalg.inv(X.T @ X)[-k:, -k:]
    se = np.sqrt(rss / dof * np.diag(cov))
    t = beta[-k:] / se
    p = 2 * stats.t.sf(np.abs(t), dof)

    # Omnibus F-test: model with samples vs model with experiments only
    beta0, *_ = np.linalg.lstsq(block, y, rcond=None)
    rss0 = float(np.sum((y - block @ beta0) ** 2))
    F = (rss0 - rss) / k / (rss / dof)
    table.attrs["omnibus"] = {"F": F, "df1": k, "df2": dof, "p": float(stats.f.sf(F, k, dof))}

    crit = stats.t.ppf(1 - alpha / 2, dof)
    if correction == "dunnett" and k > 1:
        # max |t| over the comparisons, which are correlated through the control
        corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
        mvt = stats.multivariate_t(shape=corr, df=dof, seed=seed)
        p_adj = np.array([
            1 - mvt.cdf(np.full(k, abs(v)), lower_limit=np.full(k, -abs(v)),
                        maxpts=200_000, random_state=np.random.default_rng(seed))
            for v in t])
        p_adj = np.clip(p_adj, p, 1)
        crit = np.quantile(np.abs(mvt.rvs(400_000, random_state=seed)).max(axis=1), 1 - alpha)
    elif correction == "dunnett":
        p_adj = p
    else:
        p_adj = adjust_p(p, correction).to_numpy()

    table["CI_low"] = np.exp(beta[-k:] - crit * se)
    table["CI_high"] = np.exp(beta[-k:] + crit * se)
    table["t"], table["df"], table["p-value"], table["p_adj"] = t, dof, p, p_adj
    return table[[c for c in table if c != "Correction"] + ["Correction"]]


def kruskal_test(df, col, sample_order=None, stat="mean"):
    """Kruskal-Wallis test: does ANY sample differ? Run it before the pairwise tests.

    The first row uses the replicate means (n = experiments), like the SuperPlot.
    The other rows use the fibers inside each experiment (descriptive, like
    `u_test_by_replicate`; they are not corrected for the number of experiments).

    H, df, p-value : the test, corrected for ties
    Method         : how the p-value was obtained. The usual chi-square approximation
                     is wrong for very small groups (with 3 vs 3 replicates it gives
                     0.0495 where the exact p is 0.10), so samples with fewer than 5
                     values get a permutation p-value instead.
    Epsilon2       : effect size H / (n - 1), from 0 (no difference) to 1
    """
    samples = list(sample_order) if sample_order is not None else sorted(df["Sample_name"].unique())
    df = df[df["Sample_name"].isin(samples)].dropna(subset=[col])

    def test(table, level, unit):
        groups = [g[col].to_numpy(float) for _, g in table.groupby("Sample_name")]
        n = sum(map(len, groups))
        row = {"Test": "Kruskal–Wallis", "Level": level, "Unit": unit, "n_samples": len(groups), "n_values": n,
               "H": np.nan, "df": len(groups) - 1, "p-value": np.nan, "Epsilon2": np.nan,
               "Method": ""}
        if len(groups) >= 2 and n > len(groups):     # one value per sample: no test possible
            row["H"], row["p-value"] = stats.kruskal(*groups)
            row["Epsilon2"] = row["H"] / (n - 1)
            row["Method"] = "chi-square"
            if min(map(len, groups)) < 5:
                row["p-value"] = stats.permutation_test(
                    groups, lambda *g, axis: stats.kruskal(*g, axis=axis).statistic,
                    permutation_type="independent", alternative="greater", vectorized=True,
                    n_resamples=19_999, batch=2_000, rng=np.random.default_rng(0)).pvalue
                row["Method"] = "permutation"
        return row

    rows = [test(replicate_means(df, col, stat), "Means of replicates", "experiment")]
    rows += [test(sub, replicate, "fiber") for replicate, sub in df.groupby("Replicate", sort=False)]
    return pd.DataFrame(rows)


def friedman_test(df, col, sample_order=None, stat="mean", n_resamples=99_999, seed=0):
    """Friedman test on the means of replicates: does ANY sample differ?

    The version of Kruskal-Wallis for matched experiments: the samples are ranked
    inside each experiment, so shifts of a whole experiment don't matter. Only
    experiments that contain every sample can be used; the others are left out.

    Chi2, df, p-value : the test; the p-value comes from permuting the samples
                        inside the experiments (valid for few experiments)
    Kendall_W         : effect size, agreement of the ranking between experiments,
                        from 0 (none) to 1 (same order in every experiment)
    """
    samples = list(sample_order) if sample_order is not None else sorted(df["Sample_name"].unique())
    means = replicate_means(df[df["Sample_name"].isin(samples)].dropna(subset=[col]), col, stat)
    wide = means.pivot(index="Replicate", columns="Sample_name", values=col).reindex(columns=samples)
    incomplete = list(wide.index[wide.isna().any(axis=1)])
    if incomplete:
        print(f"Friedman test: {incomplete} left out, not all samples were measured there.")
        wide = wide.drop(index=incomplete)

    n, k = wide.shape
    row = {"Test": "Friedman", "Level": "Means of replicates", "n_samples": k,
           "n_experiments": n, "Chi2": np.nan, "df": k - 1, "p-value": np.nan,
           "Kendall_W": np.nan, "Method": ""}
    if n >= 2 and k >= 2:
        ranks = stats.rankdata(wide.to_numpy(float), axis=1)
        centre = n * (k + 1) / 2
        # With fixed ranks inside the experiments, the statistic only depends on this sum
        spread = np.sum((ranks.sum(axis=0) - centre) ** 2)
        largest = n * np.sum((ranks - (k + 1) / 2) ** 2)      # spread if all experiments agree
        rng = np.random.default_rng(seed)
        sums = sum(rng.permuted(np.tile(r, (n_resamples, 1)), axis=1) for r in ranks)
        extreme = np.sum(np.sum((sums - centre) ** 2, axis=1) >= spread - 1e-9)
        row["Kendall_W"] = spread / largest
        row["Chi2"] = n * (k - 1) * row["Kendall_W"]
        row["p-value"] = (extreme + 1) / (n_resamples + 1)
        row["Method"] = "permutation"
    return pd.DataFrame([row])


def check_design(df, control_sample=None, min_replicates=3):
    """Fibers per sample x experiment, with warnings about the design."""
    table = df.pivot_table(index="Sample_name", columns="Replicate", values="File",
                           aggfunc="count", fill_value=0, sort=False)
    n_rep = (table > 0).sum(axis=1)
    few = n_rep[n_rep < min_replicates]
    if len(few):
        print(f"WARNING: fewer than {min_replicates} replicates: {', '.join(few.index)}. "
              "The replicate-level test has very little power for them.")
    if control_sample is not None:
        missing = [r for r in table if table.loc[control_sample, r] == 0]
        if missing:
            print(f"WARNING: no {control_sample} in {missing}: not a valid comparison there.")
    small = table[(table > 0) & (table < 20)].stack().dropna()
    if len(small):
        print("Note: fewer than 20 measurements in",
              ", ".join(f"{s} / {r} ({int(n)})" for (s, r), n in small.items()))
    table["n_replicates"] = n_rep
    table["n_total"] = table.drop(columns="n_replicates").sum(axis=1)
    return table


# =====================================================
# 4. EXPORT
# =====================================================

def table_export(df, dir, filename, index=False):
    """Write a table to Excel. Use index=True when the index holds sample names."""
    os.makedirs(dir, exist_ok=True)
    df.to_excel(os.path.join(dir, filename), index=index)
