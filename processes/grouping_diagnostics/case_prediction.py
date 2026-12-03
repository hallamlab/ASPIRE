"""Exploratory participant-level case resemblance from pre-correction microbial counts."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import cdist, pdist, squareform
from sklearn.metrics import silhouette_score


CLASSES = ["non-cancer", "cancer"]
K = 5


def profiles(metadata, counts, relative=True):
    meta = pd.read_csv(metadata, sep="\t", dtype=str, keep_default_na=False)
    meta = meta.loc[meta.sample_class.eq("biological")].copy()
    meta["Case"] = meta.Case.str.strip().str.lower()
    if not meta.Case.isin([*CLASSES, "unknown"]).all():
        raise ValueError("Case prediction requires cancer, non-cancer or unknown for biological libraries")
    meta = meta.set_index("sample_id", verify_integrity=True)
    if (meta[["Participant_ID", "type_group", "batch"]] == "").any().any():
        raise ValueError("Case prediction requires participant, type and batch for biological libraries")
    if meta.groupby("Participant_ID").Case.nunique().gt(1).any():
        raise ValueError("Conflicting Case labels within a participant")
    table = pd.read_csv(counts, sep="\t", index_col=0)
    ids = meta.index.intersection(table.columns)
    x = table[ids].T
    if not np.isfinite(x).all().all() or x.lt(0).any().any():
        raise ValueError("Expected finite nonnegative pre-correction counts")
    x = x.loc[x.sum(axis=1).gt(0)]
    if relative:
        x = x.div(x.sum(axis=1), axis=0)
    return meta, x


def evaluate(meta, x, block_batch):
    # Each participant contributes one relative-abundance profile per site.
    keys = ["Participant_ID", "type_group"]
    centroid = x.groupby([meta.loc[x.index, key] for key in keys]).mean()
    participant = meta.groupby("Participant_ID").agg(
        observed=("Case", "first"), batches=("batch", lambda s: frozenset(s)))
    evidence = []
    for site, group in centroid.groupby(level="type_group"):
        group = group.droplevel("type_group")
        distance = pd.DataFrame(cdist(group, group, "braycurtis"), index=group.index, columns=group.index)
        for pid, row in distance.iterrows():
            ref = participant.loc[row.index.drop(pid)]
            if block_batch:
                ref = ref.loc[ref.batches.map(participant.at[pid, "batches"].isdisjoint)]
            distances = [row.loc[ref.index[ref.observed.eq(label)]].nsmallest(K) for label in CLASSES]
            if all(len(v) == K for v in distances):
                evidence.append((pid, site, *(v.mean() for v in distances)))
    cols = ["Participant_ID", "type_group", "distance_non_cancer", "distance_cancer"]
    sites = pd.DataFrame(evidence, columns=cols)
    scores = participant.join(sites.groupby("Participant_ID")[cols[2:]].mean())
    scores["sites_scored"] = sites.groupby("Participant_ID").size().reindex(scores.index, fill_value=0)
    scores["batches"] = scores.batches.map(lambda s: ",".join(sorted(s)))
    scores["nearest_class"] = "indeterminate"
    scores.loc[scores.distance_non_cancer.lt(scores.distance_cancer), "nearest_class"] = CLASSES[0]
    scores.loc[scores.distance_cancer.lt(scores.distance_non_cancer), "nearest_class"] = CLASSES[1]
    return scores, sites


def figure(scores, out):
    fig, ax = plt.subplots(figsize=(5.6, 5.1), layout="constrained")
    plotted = scores.dropna(subset=["distance_non_cancer", "distance_cancer"])
    for label, marker, color in [("non-cancer", "o", "white"), ("cancer", "o", "#D62728"),
                                 ("unknown", "D", "#777777")]:
        part = plotted.loc[plotted.observed.eq(label)]
        ax.scatter(part.distance_non_cancer, part.distance_cancer, marker=marker, facecolor=color,
                   edgecolor="#252525", linewidth=.7, s=40 if label == "unknown" else 22,
                   alpha=1 if label == "unknown" else .7, label=f"{label} ({len(part)})")
    lim = (.0, 1.)
    if len(plotted):
        values = plotted[["distance_non_cancer", "distance_cancer"]].to_numpy()
        lim = (max(0, values.min()-.025), min(1, values.max()+.025))
    ax.plot(lim, lim, color=".6", lw=.8, ls="--", zorder=0)
    ax.set(xlim=lim, ylim=lim, aspect="equal", xlabel="Mean distance to non-cancer neighbors",
           ylabel="Mean distance to cancer neighbors")
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(1,1), frameon=False, fontsize=9)
    for suffix in ("svg", "pdf"):
        fig.savefig(out / f"case_prediction_space.{suffix}")
    plt.close(fig)


def principal_coordinates(distances):
    # Principal coordinates from double-centered squared dissimilarities.
    squared = distances ** 2
    gram = -.5 * (squared - squared.mean(axis=0) - squared.mean(axis=1)[:, None] + squared.mean())
    eig, vectors = np.linalg.eigh(gram)
    keep = np.flatnonzero(eig > max(eig.max() * 1e-10, 1e-14))[::-1]
    xy = np.zeros((len(distances), 2))
    shown = keep[:2]
    xy[:, :len(shown)] = vectors[:, shown] * np.sqrt(eig[shown])
    percent = np.zeros(2)
    if len(shown):
        percent[:len(shown)] = 100 * eig[shown] / eig[keep].sum()
    return xy, percent


def pooled_similarity(meta, x, tables, plots):
    if x.empty:
        return
    pairs = pdist(x, "braycurtis")
    distance = squareform(pairs)
    order = leaves_list(linkage(pairs, method="average")) if len(pairs) else [0]
    similarity = pd.DataFrame(1 - distance, index=x.index, columns=x.index).iloc[order, order]
    similarity.to_csv(tables / "pooled_sample_similarity.tsv.gz", sep="\t", index_label="sample_id")
    fig, ax = plt.subplots(figsize=(5.4, 4.7), layout="constrained")
    im = ax.imshow(similarity, cmap="Greys", vmin=0, vmax=1, interpolation="nearest")
    fig.colorbar(im, ax=ax, label="Bray–Curtis similarity")
    ax.set(xlabel="Biological libraries (cluster order)", ylabel="Biological libraries (same order)",
           xticks=[], yticks=[])
    for ext in ("svg", "pdf"):
        fig.savefig(plots / f"pooled_sample_similarity.{ext}", dpi=300)
    plt.close(fig)


def cluster_ordination(meta, x, tables, plots):
    """Ordinate and cluster participant profiles independently within each specimen type."""
    sites = sorted(meta.loc[x.index, "type_group"].unique())
    if not sites:
        return
    fig, axes = plt.subplots(len(sites), 2, figsize=(8, 3.1 * len(sites) + 1.3),
                             squeeze=False, layout="constrained")
    cluster_styles = [("o", "#eeeeee"), ("s", "#aaaaaa"), ("^", "#666666"), ("P", "#333333")]
    case_styles = [("non-cancer", "o", "white"), ("cancer", "o", "#D62728"), ("unknown", "D", "#777777")]
    coordinates = []
    diagnostics = []
    for site, (left, right) in zip(sites, axes):
        site_meta = meta.loc[x.index].loc[lambda m: m.type_group.eq(site)]
        group = x.loc[site_meta.index].groupby(site_meta.Participant_ID).mean()
        pairs = pdist(group, "braycurtis")
        distances = squareform(pairs)
        xy, _ = principal_coordinates(distances)
        labels = np.zeros(len(group), dtype=int)
        best = None
        if len(group) >= 6 and np.any(pairs > 0):
            tree = linkage(pairs, method="average")
            for k in range(2, min(4, len(group) // 3) + 1):
                candidate = fcluster(tree, k, criterion="maxclust")
                sizes = np.unique(candidate, return_counts=True)[1]
                if len(sizes) != k or sizes.min() < 3:
                    continue
                score = silhouette_score(distances, candidate, metric="precomputed")
                if best is None or score > best:
                    best = score
                    if score >= .25:
                        labels = candidate
        data = pd.DataFrame(xy, index=group.index, columns=["PCo1", "PCo2"])
        data["type_group"] = site
        data["Case"] = site_meta.groupby("Participant_ID").Case.first()
        data["batch"] = site_meta.groupby("Participant_ID").batch.agg(lambda v: ",".join(sorted(set(v))))
        data["cluster"] = labels
        coordinates.append(data)
        diagnostics.append(dict(type_group=site, participants=len(group), clusters=int(labels.max()),
                                best_silhouette=best))
        for label in np.unique(labels):
            marker, shade = cluster_styles[label - 1] if label else ("o", "#cccccc")
            part = data.loc[data.cluster.eq(label)]
            left.scatter(part.PCo1, part.PCo2, marker=marker, c=shade, edgecolors=".2", linewidths=.7,
                         s=30, label=f"Cluster {label}" if label else "No supported split")
        for case, marker, shade in case_styles:
            part = data.loc[data.Case.eq(case)]
            if len(part):
                right.scatter(part.PCo1, part.PCo2, marker=marker, c=shade, edgecolors=".2",
                              linewidths=.7, s=40 if case == "unknown" else 26, label=case)
        right.sharex(left)
        right.sharey(left)
        center = (xy.max(axis=0) + xy.min(axis=0)) / 2
        radius = max(np.ptp(xy, axis=0).max() * .56, .01)
        left.set(xlim=(center[0] - radius, center[0] + radius),
                 ylim=(center[1] - radius, center[1] + radius))
        for ax in (left, right):
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlabel("PCo1")
            ax.set_ylabel("PCo2")
            ax.spines[["right", "top"]].set_visible(False)
            ax.legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=8)
        left.set_ylabel(f"{site}  ·  PCo2")
    pd.concat(coordinates).to_csv(tables / "case_ordination_coordinates.tsv", sep="\t")
    pd.DataFrame(diagnostics).to_csv(tables / "case_ordination_clusters.tsv", sep="\t", index=False)
    for extension in ("pdf", "svg"):
        fig.savefig(plots / f"case_cluster_ordination.{extension}")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("metadata", "counts", "outdir"):
        p.add_argument("--"+key, type=Path, required=True)
    a = p.parse_args()
    tables, plots = a.outdir/"tables", a.outdir/"plots"
    for folder in (tables, plots):
        folder.mkdir(parents=True, exist_ok=True)
    meta, x = profiles(a.metadata, a.counts)
    validation = []
    for scheme, blocked in [("participant", False), ("participant_and_batch", True)]:
        scores, sites = evaluate(meta, x, blocked)
        for label in CLASSES:
            group = scores.loc[scores.observed.eq(label)]
            validation.append(dict(scheme=scheme, observed=label, participants=len(group),
                                   scored=int(group.sites_scored.gt(0).sum()),
                                   recall=group.nearest_class.eq(label).mean()))
        scores.to_csv(tables/f"case_prediction_{scheme}.tsv", sep="\t")
        if not blocked:
            primary = scores.copy()
            sites.to_csv(tables/"case_prediction_by_site.tsv", index=False, sep="\t")
    metrics = pd.DataFrame(validation)
    metrics.to_csv(tables/"case_prediction_validation.tsv", index=False, sep="\t")
    # Exploratory reporting gate. Unscored and tied participants count as misses.
    passed = (metrics.participants.ge(K) & metrics.recall.ge(.60)).all()
    unknown = primary.loc[primary.observed.eq("unknown")].copy()
    unknown["interpretation"] = "indeterminate"
    if passed:
        agree = unknown.nearest_class.eq(scores.nearest_class.reindex(unknown.index))
        unknown.loc[agree, "interpretation"] = unknown.loc[agree, "nearest_class"].map(
            {"cancer":"cancer-like", "non-cancer":"non-cancer-like", "indeterminate":"indeterminate"})
    unknown["validation_passed"] = passed
    unknown.to_csv(tables/"case_prediction_unknowns.tsv", sep="\t")
    figure(primary, plots)
    cluster_ordination(meta, x, tables, plots)
    pooled_similarity(meta, x, tables, plots)


if __name__ == "__main__":
    main()
