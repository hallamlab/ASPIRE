"""Participant-held-out comparison of technical metadata and added ASV information."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, brier_score_loss
from case_prediction import profiles


def folds(patients, seed, k):
    # Distribute participants of each batch and case round-robin across folds.
    rng = np.random.default_rng(seed)
    assignment = pd.Series(index=patients.index, dtype=int)
    cursor = 0
    for _, group in patients.groupby(["batch", "Case"], sort=True):
        shuffled = rng.permutation(group.index)
        assignment.loc[shuffled] = (np.arange(len(shuffled)) + cursor) % k
        cursor += len(group)
    return [(assignment.index[assignment.ne(i)], assignment.index[assignment.eq(i)]) for i in range(k)]


def design(counts, meta, train, test):
    ids = train.append(test)
    m = meta.loc[meta.Participant_ID.isin(ids)]
    ref = m.Participant_ID.isin(train)
    raw = counts.loc[m.index]
    raw = raw.loc[:,raw.loc[ref].gt(0).any()]
    z = np.log1p(raw)
    z = z.sub(z.mean(axis=1), axis=0)
    # One feature vector per person and site. Center absent sites on the training mean.
    primary = []
    microbes = []
    for site in sorted(m.loc[ref,"type_group"].unique()):
        subset = m.type_group.eq(site)
        site_z = z.loc[subset].groupby(m.loc[subset,"Participant_ID"]).mean()
        observed = train.intersection(site_z.index)
        primary.append(ids.isin(site_z.index).astype(float))
        centered = site_z - site_z.loc[observed].mean()
        microbes.append(centered.reindex(ids).fillna(0).to_numpy())
    for batch in sorted(m.loc[ref,"batch"].unique()):
        primary.append(ids.isin(m.loc[m.batch.eq(batch),"Participant_ID"]).astype(float))
    base = np.column_stack(primary)
    return base, np.column_stack([base,*microbes])


def raw_predictions(counts, meta, patients, train, test, strengths):
    matrices = design(counts, meta, train, test)
    y = patients.loc[train,"Case"].eq("cancer")
    result = []
    for X in matrices:
        model_scores = []
        for c in strengths:
            model = LogisticRegression(C=c,max_iter=1500).fit(X[:len(train)], y)
            model_scores.append(model.decision_function(X[len(train):]))
        result.append(np.column_stack(model_scores))
    return result


def calibrated_fold(counts, meta, patients, train, test, seed):
    strengths = (.01,.1,1.,10.)
    y = patients.loc[train,"Case"].eq("cancer")
    inner = [pd.DataFrame(index=train,columns=strengths,dtype=float) for _ in range(2)]
    for tr, te in folds(patients.loc[train],seed,4):
        for frame, scores in zip(inner, raw_predictions(counts,meta,patients,tr,te,strengths)):
            frame.loc[te] = scores
    outer = raw_predictions(counts,meta,patients,train,test,strengths)
    predictions = []
    for frame, scores in zip(inner,outer):
        losses = [np.mean(np.logaddexp(0, v) - y.to_numpy()*v) for v in frame.to_numpy().T]
        col = int(np.argmin(losses))
        calibrator = LogisticRegression(C=1e4,max_iter=1000).fit(frame.iloc[:,[col]].to_numpy(),y)
        predictions.append(calibrator.predict_proba(scores[:,[col]])[:,1])
    return pd.DataFrame(dict(baseline=predictions[0],microbiome=predictions[1]),index=test)


def metrics(g):
    y = g.Case.eq("cancer").to_numpy()
    out = dict(n=len(y), cancer=int(y.sum()), observed=y.mean())
    for method in ["baseline","microbiome"]:
        p = g[method]
        out[method+"_mean"] = p.mean()
        out[method+"_brier"] = brier_score_loss(y,p)
        out[method+"_auc"] = roc_auc_score(y,p) if len(set(y))==2 else np.nan
    return out


def plot_scores(known, unknown, outdir):
    batches = sorted(set(known.batch)|set(unknown.batch))
    fig, axes = plt.subplots(len(batches),1,figsize=(8,2.35*len(batches)),sharex=True,
                             squeeze=False,layout="constrained")
    rng = np.random.default_rng(42)
    for ax,batch in zip(axes.flat,batches):
        for i,(label,shade,mark) in enumerate([("non-cancer","white","o"),("cancer","#D62728","o"),
                                              ("unknown","#777777","D")]):
            group = (unknown if label=="unknown" else known)
            group = group.loc[group.batch.eq(batch)&group.Case.eq(label)]
            ax.scatter(group.microbiome,i+rng.uniform(-.12,.12,len(group)),marker=mark,s=30,
                       c=shade,edgecolors=".2",linewidth=.7)
        ax.set_yticks(range(3),["Non-cancer","Cancer","Unknown"])
        ax.set_ylabel("Batch "+str(batch))
        ax.set(xlim=(-.02,1.02),ylim=(-.45,2.45))
        ax.spines[["top","right"]].set_visible(False)
    axes[-1,0].set_xlabel("Estimated cancer probability · batch, specimen availability and ASVs")
    for ext in ("svg","pdf"):
        fig.savefig(outdir/f"incremental_case_scores.{ext}")
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("metadata","counts","outdir"):
        parser.add_argument("--"+key,required=True,type=Path)
    args=parser.parse_args()
    meta, counts=profiles(args.metadata,args.counts,relative=False)
    meta=meta.loc[counts.index]
    patients=meta.groupby("Participant_ID").agg(Case=("Case","first"),
        batch=("batch",lambda a:",".join(sorted(set(a)))),sites=("type_group",lambda a:",".join(sorted(set(a)))))
    known=patients.loc[patients.Case.ne("unknown")].copy()
    unknown=patients.loc[patients.Case.eq("unknown")].copy()
    tables,plots=args.outdir/"tables",args.outdir/"plots"
    for folder in (tables,plots): folder.mkdir(parents=True,exist_ok=True)
    if known.Case.value_counts().reindex(["cancer","non-cancer"],fill_value=0).min()<5:
        pd.DataFrame({"status":["too few known participants for nested validation"]}).to_csv(
            tables/"incremental_case_performance.tsv",sep="\t",index=False)
        return
    pieces=[]
    for i,(tr,te) in enumerate(folds(known,42,5)):
        pieces.append(calibrated_fold(counts,meta,patients,tr,te,100+i).assign(fold=i+1))
    known=known.join(pd.concat(pieces))
    if len(unknown):
        unknown=unknown.join(calibrated_fold(counts,meta,patients,known.index,unknown.index,42))
    else:
        unknown=unknown.assign(baseline=np.nan,microbiome=np.nan)
    unknown["change_points"]=(unknown.microbiome-unknown.baseline)*100
    performance=[]
    rng=np.random.default_rng(42)
    for label,g in [("All",known),*known.groupby("batch")]:
        row=metrics(g)
        gain=(g.baseline-g.Case.eq("cancer").astype(int))**2-(g.microbiome-g.Case.eq("cancer").astype(int))**2
        # Conditional interval for paired participant losses, preserving batch and case composition.
        strata=[a.index for _,a in g.groupby(["batch","Case"])]
        draws=np.column_stack([rng.choice(gain.loc[idx],(2000,len(idx)),replace=True) for idx in strata])
        row["brier_gain"]=gain.mean()
        row["gain_low"],row["gain_high"]=np.quantile(draws.mean(axis=1),[.025,.975])
        performance.append(dict(batch=label,**row))
    calibration=[]
    for (batch,bin_id),grp in known.groupby(["batch",pd.cut(known.microbiome,[0,.2,.4,.6,.8,1],
                                                                 include_lowest=True)],observed=True):
        calibration.append(dict(batch=batch,probability_bin=str(bin_id),n=len(grp),
                                mean_estimate=grp.microbiome.mean(),observed=grp.Case.eq("cancer").mean()))
    pd.DataFrame(calibration).to_csv(tables/"incremental_case_calibration.tsv",sep="\t",index=False)
    pd.DataFrame(performance).to_csv(tables/"incremental_case_performance.tsv",sep="\t",index=False)
    for name,data in [("held_out",known),("unknowns",unknown)]:
        data.to_csv(tables/f"incremental_case_{name}.tsv",sep="\t",index_label="Participant_ID")
    plot_scores(known,unknown,plots)


if __name__=="__main__":
    main()
