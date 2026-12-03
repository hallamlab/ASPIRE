"""Compare cluster-based and direct CLR participant case models on common validation splits."""
import argparse
from itertools import combinations
from scipy.stats import rankdata
from pathlib import Path

import hdbscan
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, pairwise_distances, roc_auc_score, silhouette_score
from sklearn.model_selection import StratifiedKFold
from umap import UMAP

from case_prediction import profiles


def pam(d, k):
    """PAM BUILD followed by best single SWAP until loss cannot decrease."""
    medoids = [int(d.sum(axis=0).argmin())]
    best = d[:, medoids[0]]
    while len(medoids) < k:
        gain = np.maximum(best[:, None] - d, 0).sum(axis=0)
        gain[medoids] = -np.inf
        medoids.append(int(gain.argmax()))
        best = np.minimum(best, d[:, medoids[-1]])
    while True:
        current = d[:, medoids]
        nearest = current.min(axis=1)
        loss = nearest.sum()
        swap = None
        for j in range(k):
            remaining = np.delete(current, j, axis=1).min(axis=1)
            losses = np.minimum(remaining[:, None], d).sum(axis=0)
            losses[medoids] = np.inf
            idx = int(losses.argmin())
            if losses[idx] < loss - 1e-10:
                loss, swap = losses[idx], (j, idx)
        if swap is None:
            return medoids
        medoids[swap[0]] = swap[1]


def participant_features(values, ids, meta):
    frame = pd.DataFrame(values, index=ids)
    keys = [meta.loc[ids, col] for col in ("Participant_ID", "type_group")]
    return frame.groupby(keys).mean().groupby(level=0).mean()


def fold_clr(raw, train_rows):
    # A validation-only ASV must not change the CLR center of the training profiles.
    z = np.log1p(raw.loc[:, raw.iloc[train_rows].gt(0).any()].to_numpy())
    z -= z.mean(axis=1, keepdims=True)
    z = z[:, z[train_rows].std(axis=0) > 0]
    return z


def fit_fold(counts, meta, train, test, args, final=False):
    chosen = meta.Participant_ID.isin(train) | meta.Participant_ID.isin(test)
    ids = meta.index[chosen]
    train_rows = meta.loc[ids, "Participant_ID"].isin(train).to_numpy()
    z = fold_clr(counts.loc[ids], train_rows)
    y = meta.groupby("Participant_ID").Case.first().eq("cancer").astype(int)
    prior = y.loc[train].mean()
    methods = {}
    labels = pd.DataFrame(index=ids)
    if z.shape[1]:
        methods["direct_CLR"] = z
        d = pairwise_distances(z[train_rows], metric="cosine").clip(0, 2)
        np.fill_diagonal(d, 0)
        best_score = -np.inf
        for k in range(2, min(4, len(d)-1)+1):
            med = pam(d, k)
            assigned = d[:, med].argmin(axis=1)
            if len(np.unique(assigned)) != k:
                continue
            score = silhouette_score(d, assigned, metric="precomputed")
            if score > best_score:
                best_score = score
                best_med = med
        if best_score > -np.inf:
            med_ids = ids[train_rows][best_med]
            dist = pairwise_distances(z, z[train_rows][best_med], metric="cosine")
            labels["PAM"] = dist.argmin(axis=1)+1
            labels["PAM_medoid_sample"] = med_ids[dist.argmin(axis=1)]
            methods["PAM"] = pd.get_dummies(labels.PAM).to_numpy(dtype=float)
        if train_rows.sum() >= max(5, args.min_cluster_size, args.min_samples+1):
            reducer = UMAP(n_neighbors=min(args.neighbors, train_rows.sum()-1),
                           metric="cosine", min_dist=args.min_dist, random_state=args.seed,
                           transform_seed=args.seed, n_jobs=1)
            xy = np.empty((len(ids), 2))
            xy[train_rows] = reducer.fit_transform(z[train_rows])
            if (~train_rows).any():
                xy[~train_rows] = reducer.transform(z[~train_rows])
            model = hdbscan.HDBSCAN(min_cluster_size=args.min_cluster_size, min_samples=args.min_samples,
                                    metric="euclidean", prediction_data=True).fit(xy[train_rows])
            h = np.full(len(ids), -1)
            h[train_rows] = model.labels_
            if (~train_rows).any() and (model.labels_ >= 0).any():
                h[~train_rows] = hdbscan.approximate_predict(model, xy[~train_rows])[0]
            labels[["UMAP1", "UMAP2"]] = xy
            labels["HDBSCAN"] = h
            classes = np.unique(model.labels_)
            methods["UMAP_HDBSCAN"] = (h[:, None] == classes).astype(float)
    result = []
    for name in ("direct_CLR", "PAM", "UMAP_HDBSCAN"):
        probabilities = np.full(len(test), prior)
        status = "training_prevalence_only"
        if name in methods and len(np.unique(y.loc[train])) == 2:
            features = participant_features(methods[name], ids, meta)
            if features.loc[train].nunique().gt(1).any():
                classifier = LogisticRegression(C=1, max_iter=2000).fit(features.loc[train], y.loc[train])
                if len(test):
                    probabilities = classifier.predict_proba(features.loc[test])[:, 1]
                status = "fitted"
        for pid, prob in zip(test, probabilities):
            result.append((pid, name, prob, prior, status))
    if final:
        labels = meta.loc[ids, ["Participant_ID", "type_group", "batch", "Case"]].join(labels)
    return result, labels


def plot_clusters(labels, plots):
    if "UMAP1" not in labels:
        return
    panels = [v for v in ("HDBSCAN", "PAM", "Case") if v in labels]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.7*len(panels), 4), layout="constrained",
                             sharex=True, sharey=True, squeeze=False)
    for ax, field in zip(axes.flat, panels):
        for i, (label, group) in enumerate(labels.groupby(field)):
            color = {"non-cancer":"white", "cancer":"#D62728", "unknown":"#888888",
                     -1:"#cccccc"}.get(label, plt.get_cmap("tab20")(i % 20))
            ax.scatter(group.UMAP1, group.UMAP2, s=29 if label=="unknown" else 18,
                       c=[color], marker="D" if label=="unknown" else "o", edgecolors=".25",
                       linewidths=.45, label="noise" if label==-1 else str(label))
        ax.set_xlabel("UMAP1")
        ax.legend(title=field, loc="center left", bbox_to_anchor=(1,.5), frameon=False, fontsize=8)
        ax.spines[["top","right"]].set_visible(False)
    axes.flat[0].set_ylabel("UMAP2")
    for ext in ("svg","pdf"):
        fig.savefig(plots / f"participant_case_clusters.{ext}")
    plt.close(fig)


MODEL_LABELS = {"direct_CLR": "Direct CLR", "PAM": "PAM", "UMAP_HDBSCAN": "UMAP / HDBSCAN"}
VALIDATION_LABELS = {"participant": "Held-out participants", "new_batch": "Held-out batches"}


def export_figure(fig, plots, name):
    for ext in ("svg", "pdf"):
        fig.savefig(plots / f"{name}.{ext}")
    plt.close(fig)


def plot_validation(metrics, calibration, plots):
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.3), sharey=True, layout="constrained")
    for ax, (scheme, label) in zip(axes, VALIDATION_LABELS.items()):
        rows = metrics.loc[metrics.scheme.eq(scheme)].set_index("model")
        ax.axvline(.5, color=".65", linestyle="--", linewidth=1)
        for i, model in enumerate(MODEL_LABELS):
            row = rows.loc[model]
            if np.isfinite(row.auc):
                ax.hlines(i, row.auc_low, row.auc_high, color=".35")
                ax.scatter(row.auc, i, color=".15", s=28)
        ax.set(xlim=(0, 1), ylim=(2.6, -.6), xlabel=f"{label} · ROC AUC")
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].set_yticks(range(3), list(MODEL_LABELS.values()))
    export_figure(fig, plots, "cluster_case_validation")

    fig, axes = plt.subplots(1, 3, figsize=(10, 3.6), sharex=True, sharey=True, layout="constrained")
    for ax, (model, name) in zip(axes, MODEL_LABELS.items()):
        ax.plot([0, 1], [0, 1], color=".7", lw=.8, ls="--")
        for scheme, marker, shade in [("participant", "o", "white"), ("new_batch", "D", ".35")]:
            bins = calibration.loc[calibration.scheme.eq(scheme) & calibration.model.eq(model)]
            ax.scatter(bins.mean_prediction, bins.observed_fraction, s=32, marker=marker,
                       facecolor=shade, edgecolor=".2", label=VALIDATION_LABELS[scheme])
        ax.set(aspect="equal", xlim=(-.03, 1.03), ylim=(-.03, 1.03), xlabel=f"{name} · mean estimate")
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].set_ylabel("Observed cancer fraction")
    axes[-1].legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=8)
    export_figure(fig, plots, "cluster_case_calibration")


def summarize_unknowns(predictions, labels, tables, plots):
    patients = labels.loc[labels.Case.eq("unknown")].groupby("Participant_ID")
    summary = patients.agg(libraries=("Case", "size"),
                           sites=("type_group", lambda s: ", ".join(sorted(set(s)))),
                           batches=("batch", lambda s: ", ".join(sorted(set(s)))))
    for model in MODEL_LABELS:
        rows = predictions.loc[predictions.model.eq(model)].set_index("Participant_ID")
        summary[f"{model}_p_cancer"] = rows.p_cancer
        summary[f"{model}_status"] = rows.status
    summary = summary.sort_values("direct_CLR_p_cancer", ascending=False)
    summary.to_csv(tables / "cluster_case_participant_summary.tsv", sep="\t")
    if summary.empty:
        return
    fig, ax = plt.subplots(figsize=(6, max(3, 1 + .36 * len(summary))), layout="constrained")
    y = np.arange(len(summary))
    for model, marker, shade, offset in [("direct_CLR", "o", ".1", -.18), ("PAM", "s", "white", 0),
                                         ("UMAP_HDBSCAN", "^", ".65", .18)]:
        ax.scatter(summary[f"{model}_p_cancer"], y + offset, marker=marker, s=28, edgecolor=".2",
                   facecolor=shade, label=MODEL_LABELS[model])
    ax.set_yticks(y, summary.index)
    ax.invert_yaxis()
    ax.set(xlim=(-.025, 1.025), xlabel="Model-estimated probability of cancer", ylabel="Unknown participant")
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=8)
    export_figure(fig, plots, "cluster_case_unknowns")


def site_scores(raw, meta, train, test, outcome):
    """One CLR logistic model, with equal weight per participant within this site."""
    mask = meta.Participant_ID.isin(train).to_numpy()
    if outcome.loc[train].nunique() != 2:
        return np.full(len(test), np.nan)
    z = fold_clr(raw, mask)
    profiles = pd.DataFrame(z, index=meta.index).groupby(meta.Participant_ID).mean()
    if not profiles.loc[train].nunique().gt(1).any():
        return np.full(len(test), outcome.loc[train].mean())
    model = LogisticRegression(C=1, max_iter=2000).fit(profiles.loc[train], outcome.loc[train])
    return model.predict_proba(profiles.loc[test])[:, 1]


def site_auc(y, prob):
    n_pos = y.sum()
    return (rankdata(prob)[y].sum() - n_pos*(n_pos+1)/2) / (n_pos*(len(y)-n_pos))


def site_comparison(counts, meta, known, seed, tables, plots):
    groups = {site: group for site, group in meta.groupby("type_group")}
    summary, predictions = [], []
    cohorts = [(site,) for site in groups] + list(combinations(groups, 2))
    for sites in cohorts:
        people = known.index
        for site in sites:
            people = people.intersection(groups[site].Participant_ID.unique())
        cohort = known.loc[people]
        y = cohort.case.eq("cancer")
        valid = y.nunique() == 2 and y.value_counts().min() >= 2
        splits = validation_splits(cohort, seed) if valid else []
        for scheme in VALIDATION_LABELS:
            pred = pd.DataFrame(index=people, columns=sites, dtype=float)
            for mode, fold, train, test in splits:
                if scheme != mode:
                    continue
                for site in sites:
                    m = groups[site].loc[groups[site].Participant_ID.isin(people)]
                    probs = site_scores(counts.loc[m.index], m, train, test, y)
                    pred.loc[test, site] = probs
                    for pid, prob in zip(test, probs):
                        predictions.append(("+".join(sites), site, scheme, fold, pid, y[pid], prob))
            both = pred.dropna()
            obs = y.loc[both.index].to_numpy()
            row = dict(site_a=sites[0], site_b=sites[1] if len(sites)==2 else "",
                       validation=scheme, eligible=len(y), cancer=int(y.sum()), scored=len(obs),
                       scored_cancer=int(obs.sum()), status="insufficient scorable classes")
            if len(set(obs)) == 2:
                scores = both.to_numpy()
                aucs = [site_auc(obs, col) for col in scores.T]
                briers = np.mean((obs[:,None]-scores)**2, axis=0)
                row.update(status="ok" if len(obs)==len(y) else "partial coverage",
                           auc_a=aucs[0], brier_a=briers[0])
                if len(sites)==2:
                    row.update(auc_b=aucs[1], brier_b=briers[1], delta_auc=aucs[0]-aucs[1],
                               delta_brier=briers[0]-briers[1])
                    # Resample the same case and non-case participants for both sites.
                    rng = np.random.default_rng(seed)
                    strata = [np.flatnonzero(obs), np.flatnonzero(~obs)]
                    bootstrap = []
                    for _ in range(1000):
                        idx = np.concatenate([rng.choice(g,len(g),replace=True) for g in strata])
                        bootstrap.append(site_auc(obs[idx],scores[idx,0])-site_auc(obs[idx],scores[idx,1]))
                    row["delta_low"],row["delta_high"] = np.quantile(bootstrap,[.025,.975])
            summary.append(row)
    result = pd.DataFrame(summary)
    result.to_csv(tables/"case_prediction_site_comparison.tsv", sep="\t", index=False)
    pd.DataFrame(predictions, columns=["cohort_sites","model_site","validation","fold","Participant_ID",
                                       "cancer","p_cancer"]).to_csv(
        tables/"case_prediction_site_held_out.tsv", sep="\t", index=False)
    matched = result.loc[result.site_b.ne("")]
    if matched.empty:
        return
    fig, axes = plt.subplots(1,2,figsize=(9, max(3, .55*len(matched)/2+1)), layout="constrained")
    for ax,(scheme,label) in zip(axes,VALIDATION_LABELS.items()):
        rows = matched.loc[matched.validation.eq(scheme)]
        names = []
        ax.axvline(0, color=".65", ls="--", lw=1)
        for i,r in enumerate(rows.itertuples()):
            names.append(f"{r.site_a} − {r.site_b}  (n={r.scored})")
            if hasattr(r,"delta_auc") and pd.notna(r.delta_auc):
                ax.hlines(i,r.delta_low,r.delta_high,color=".35")
                ax.scatter(r.delta_auc,i,color=".1",s=25)
            else:
                ax.text(.04,i,"Unavailable",va="center",fontsize=8)
        ax.set_yticks(range(len(names)),names,fontsize=8)
        ax.set(xlim=(-1.02,1.02),ylim=(len(names)-.5,-.5),xlabel=f"{label} · AUC difference")
        ax.spines[["top","right"]].set_visible(False)
    export_figure(fig,plots,"case_prediction_site_comparison")


def validation_splits(known, seed):
    splits = []
    cv = StratifiedKFold(n_splits=min(5, int(known.case.value_counts().min())), shuffle=True, random_state=seed)
    for i,(tr,te) in enumerate(cv.split(known,known.case)):
        splits.append(("participant", str(i+1), known.index[tr], known.index[te]))
    for batches in known.batch.unique():
        test = known.index[known.batch.eq(batches)]
        train = known.index[known.batch.map(batches.isdisjoint)]
        splits.append(("new_batch", ",".join(sorted(batches)), train, test))
    return splits


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("metadata","counts","outdir"):
        p.add_argument("--"+key, type=Path, required=True)
    for key, val in [("neighbors",12),("min-dist",.05),("min-cluster-size",8),("min-samples",4),("seed",42)]:
        p.add_argument("--"+key, type=type(val), default=val)
    args = p.parse_args()
    tables, plots = args.outdir/"tables", args.outdir/"plots"
    for folder in (tables, plots):
        folder.mkdir(parents=True, exist_ok=True)
    meta, counts = profiles(args.metadata, args.counts, relative=False)
    meta = meta.loc[counts.index]
    patients = meta.groupby("Participant_ID").agg(case=("Case","first"), batch=("batch",frozenset))
    known = patients.loc[patients.case.ne("unknown")]
    unknown = patients.index[patients.case.eq("unknown")]
    if len(known.case.unique()) != 2 or known.case.value_counts().min() < 2:
        pd.DataFrame({"status":["insufficient known participants for validation"]}).to_csv(
            tables/"cluster_case_performance.tsv", sep="\t",index=False)
        return
    site_comparison(counts, meta, known, args.seed, tables, plots)
    splits = validation_splits(known, args.seed)
    cols = ["Participant_ID","model","p_cancer","training_prevalence","status"]
    predictions = []
    for scheme, fold, train, test in splits:
        if len(train):
            rows,_ = fit_fold(counts,meta,train,test,args)
        else:
            rows = [(pid,name,np.nan,np.nan,"no_disjoint_training_batch") for pid in test
                    for name in ("direct_CLR","PAM","UMAP_HDBSCAN")]
        predictions.append(pd.DataFrame(rows,columns=cols).assign(scheme=scheme, fold=fold))
    validation = pd.concat(predictions,ignore_index=True)
    validation["cancer"] = validation.Participant_ID.map(known.case).eq("cancer").astype(int)
    validation.to_csv(tables/"cluster_case_held_out.tsv",sep="\t",index=False)
    metrics, calibration = [], []
    for (scheme,model), rows in validation.groupby(["scheme","model"]):
        scored = rows.dropna(subset=["p_cancer"])
        y, prob = scored.cancer.to_numpy(), scored.p_cancer.to_numpy()
        auc = roc_auc_score(y,prob) if len(set(y))==2 else np.nan
        rng = np.random.default_rng(args.seed)
        boot = []
        if np.isfinite(auc):
            for _ in range(400):
                idx = rng.integers(len(y),size=len(y))
                if len(set(y[idx]))==2:
                    boot.append(roc_auc_score(y[idx],prob[idx]))
        low,high = np.quantile(boot,[.025,.975]) if boot else (np.nan,np.nan)
        metrics.append(dict(scheme=scheme,model=model,eligible=len(rows),scored=len(y),
                            auc=auc,auc_low=low,auc_high=high,
                            brier=brier_score_loss(y,prob) if len(y) else np.nan,
                            prevalence_brier=brier_score_loss(y,scored.training_prevalence) if len(y) else np.nan))
        for band, part in scored.groupby(pd.cut(scored.p_cancer,[0,.2,.4,.6,.8,1],include_lowest=True),observed=True):
            calibration.append((scheme,model,str(band),len(part),part.p_cancer.mean(),part.cancer.mean()))
    metrics = pd.DataFrame(metrics)
    metrics.to_csv(tables/"cluster_case_performance.tsv", sep="\t",index=False)
    calibration = pd.DataFrame(calibration,columns=["scheme","model","bin","n","mean_prediction","observed_fraction"])
    calibration.to_csv(
        tables/"cluster_case_calibration.tsv",sep="\t",index=False)
    rows, labels = fit_fold(counts,meta,known.index,unknown,args,final=True)
    predictions = pd.DataFrame(rows,columns=cols)
    predictions.to_csv(tables/"cluster_case_unknowns.tsv", sep="\t",index=False)
    labels.to_csv(tables/"cluster_case_libraries.tsv", sep="\t",index_label="sample_id")
    plot_clusters(labels,plots)
    plot_validation(metrics, calibration, plots)
    summarize_unknowns(predictions, labels, tables, plots)


if __name__=="__main__":
    main()
