"""What does the atlas add to one study's DESeq2 analysis? For every condition of scripts/conditions.py, each study
with a within-study contrast is held out in turn as the new study; everything that predicts it is made without it.

A. genes: the held-out study's own DESeq2 fold changes (per unit of the condition; its strong genes: padj < 0.05 and
   |log2 FC| >= 1) predicted by
     single        another study's DESeq2 fold changes (one value per other study)
     meta          the mean of the other studies' fold changes, every study counting once
     pooled        the atlas samples of the other studies compared without regard to study
     atlas model   the decoder: the held-out pair's low samples moved along the direction of the embedding fitted
                   within the other studies (their mean change of the embedding per unit)
B. samples: AUROC of the study's high against low samples (a matched control), and without a control: its samples
   against the other studies' samples of the other class (temperature: against the others' 37 C samples), for
     a signature of another study (the 100 genes with the largest and the 100 with the smallest DESeq2 statistic),
     the same from the meta-analysis, the atlas's own score for the condition, and an axis fitted within the other
     studies (ridge regression of the study-centred value on the study-centred embedding).
C. specificity: among the baseline samples of the atlas, |r| of every score with two things it should not follow.

The embedding was trained with every training-pool study (for the phase call also with their labels): only TEST and
projected studies (`split` 3 and 0) are new to it.

    python scripts/compare.py --data ../../atlas_data --models ../../outputs/models --features FEATURES --axes ..
writes atlas/tables_<condition>_{genes,samples,specificity}.tsv and atlas/tables_<condition>_summary.txt"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conditions as cn
from ecoli_atlas.cli import _figure_context, build_parser

N_SIGNATURE = 100          # genes on each side of a signature
RIDGE = 0.1                # of the within-study axis, relative to the mean variance of the embedding columns

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True); ap.add_argument("--models", required=True); ap.add_argument("--features", required=True)
ap.add_argument("--axes", required=True); ap.add_argument("--deseq", default="atlas"); ap.add_argument("--out", default="atlas")
ap.add_argument("--threads", default="16"); ap.add_argument("conditions", nargs="*", default=list(cn.CONDITIONS))
a = ap.parse_args()
D, MODELS, AXES, OUT = Path(a.data), Path(a.models), Path(a.axes), Path(a.out)
OUT.mkdir(parents=True, exist_ok=True)
ctx, _, _ = _figure_context(build_parser().parse_args(
    ["figures", "--counts", f"{D}/atlas_v2_counts.tsv", "--antisense", f"{D}/atlas_v2_antisense_counts.tsv", "--metadata",
     f"{D}/metadata_v2.tsv", "--qc", f"{D}/sample_qc.tsv", "--features", a.features, "--models", str(MODELS), "--out", "/dev/null",
     "--threads", a.threads]))
data, model = ctx.data, ctx.bundle.model
ids = pd.Index([str(i) for i in data.ids]); row = {s: i for i, s in enumerate(ids)}
feat = pd.Index([str(f) for f in data.fs.ids])
logx = np.asarray(ctx.logx, dtype=np.float64)                    # log2 normalised expression (GC bias off)
Z = np.asarray(ctx.z, dtype=np.float64)
Zs = (Z - Z.mean(0)) / Z.std(0)
meta = cn.load_meta(D, MODELS).reindex(ids)
gse = meta["GSE"].to_numpy()
p_df = pd.read_csv(MODELS / "predictions.tsv", sep="\t", index_col=0).reindex(ids)
OTHER = {"phase call": p_df["phase_logit"].to_numpy(), "medium call": p_df["p_minimal"].to_numpy(),
         "temperature axis": cn.axis_score(AXES, "temperature", ids).to_numpy()}


def auc(pos, neg):
    pos, neg = pos[~np.isnan(pos)], neg[~np.isnan(neg)]
    return np.nan if min(len(pos), len(neg)) < 2 else roc_auc_score(np.r_[np.ones(len(pos)), np.zeros(len(neg))], np.r_[pos, neg])


def signature(stat, n=N_SIGNATURE):
    s = stat.dropna()
    return logx[:, feat.get_indexer(s.nlargest(n).index)].mean(1) - logx[:, feat.get_indexer(s.nsmallest(n).index)].mean(1)


@torch.no_grad()
def decoded_change(rows, dz):
    """log2 change of the decoder's rate when the samples ``rows`` move by ``dz`` in the embedding; mean over them"""
    p = next(model.parameters())
    z0 = torch.as_tensor(Z[rows], dtype=p.dtype, device=p.device)
    c = data.C[torch.as_tensor(rows)].to(p.device)
    d = model.decode(z0 + torch.as_tensor(dz, dtype=p.dtype, device=p.device), c) - model.decode(z0, c)
    return (d.mean(0).cpu().numpy() / np.log(2.0)).astype(np.float64)


def run(name: str) -> None:
    c = cn.CONDITIONS[name](meta, MODELS, AXES)
    value = c["value"].reindex(ids).to_numpy(dtype=float)
    used = np.isfinite(value)
    unit = c["unit"]
    pairs = pd.read_csv(Path(a.deseq) / f"deseq_{name}" / "pairs.tsv", sep="\t")
    studies = list(dict.fromkeys(pairs.gse))
    study_of = dict(zip(pairs.pair, pairs.gse))
    out = open(OUT / f"tables_{name}_summary.txt", "w")
    def say(*x):
        print(*x, flush=True); print(*x, file=out)
    say(f"===== {c['title']}: {c['low']} -> {c['high']}; {len(pairs)} within-study pairs in {len(studies)} studies; "
        f"{int(used.sum())} atlas samples with a value, {int(c['baseline'].reindex(ids).to_numpy().sum())} of them baseline")
    res = {}
    for p in pairs.itertuples():
        r = pd.read_csv(Path(a.deseq) / f"deseq_{name}" / f"{p.pair}.deseq.tsv", sep="\t").set_index("feature").reindex(feat)
        res[p.pair] = pd.DataFrame({"lfc": r["log2FoldChange"], "per_unit": r["log2FoldChange"] * unit / (p.high - p.low),
                                    "stat": r["stat"], "padj": r["padj"], "base": r["baseMean"]})
    LFC = pd.DataFrame({k: v["per_unit"] for k, v in res.items()}); STAT = pd.DataFrame({k: v["stat"] for k, v in res.items()})
    de = [int((v.padj < 0.05).sum()) for v in res.values()]
    say(f"genes at padj < 0.05 in a single study's DESeq2: {min(de)} to {max(de)} (median {int(np.median(de))})")

    def study_mean(frame, without):                     # every other study once; a study's pairs averaged first
        cols = [k for k in frame.columns if study_of[k] != without]
        return frame[cols].T.groupby([study_of[k] for k in cols]).mean().mean(axis=0)

    in_fit = used & np.isin(gse, studies)

    def embedding_slope(without):                       # mean over the other studies of their change of z per unit of value
        d = []
        for g in studies:
            if g == without:
                continue
            r = np.where(in_fit & (gse == g))[0]
            t = value[r] - value[r].mean()
            d.append((Z[r] - Z[r].mean(0)).T @ t / (t @ t))
        return np.mean(d, axis=0)

    def within_axis(without):                           # ridge direction from study-centred embedding and value
        r = np.where(in_fit & (gse != without))[0]
        s = pd.Series(gse[r])
        zc = Zs[r] - pd.DataFrame(Zs[r]).groupby(s.values).transform("mean").to_numpy()
        tc = value[r] - pd.Series(value[r]).groupby(s.values).transform("mean").to_numpy()
        w = (1.0 / s.map(s.value_counts())).to_numpy()
        A = zc.T @ (zc * w[:, None])
        return Zs @ np.linalg.solve(A + RIDGE * np.trace(A) / A.shape[0] * np.eye(A.shape[0]), zc.T @ (w * tc))

    def pooled(without):                                # slope of expression on the value, the other studies' samples, studies ignored
        r = used & (gse != without)
        t = value[r] - value[r].mean()
        return ((logx[r] - logx[r].mean(0)).T @ t) / (t @ t) * unit

    # ---- A. genes
    rows = []
    for p in pairs.itertuples():
        target = res[p.pair]
        ok = (target.base >= 10) & target.per_unit.notna()
        strong = ok & (target.padj < 0.05) & (target.lfc.abs() >= 1)
        y = target.per_unit[ok]
        low_rows = np.where(in_fit & (gse == p.gse) & (value == p.low))[0]
        arms = {"meta": study_mean(LFC, p.gse), "pooled": pd.Series(pooled(p.gse), index=feat),
                "atlas model": pd.Series(decoded_change(low_rows, embedding_slope(p.gse) * (p.high - p.low)) * unit / (p.high - p.low), index=feat)}
        def score(pred, arm, oth=""):
            x = pred.reindex(y.index); m = x.notna(); s = strong & pred.notna()
            rows.append({"held_out": p.pair, "gse": p.gse, "split": p.split, "arm": arm, "other": oth,
                         "r": float(np.corrcoef(x[m], y[m])[0, 1]),
                         "direction_on_strong_genes": float((np.sign(pred[s]) == np.sign(target.lfc[s])).mean()) if s.sum() else np.nan,
                         "n_strong": int(s.sum())})
        for k, v in arms.items():
            score(v, k)
        for q in pairs.itertuples():
            if q.gse != p.gse:
                score(LFC[q.pair], "single", q.pair)
    G = pd.DataFrame(rows); G.to_csv(OUT / f"tables_{name}_genes.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 250)
    for col, title in (("r", "correlation with the held-out study's fold changes"),
                       ("direction_on_strong_genes", "share of the held-out study's strong genes with the direction predicted")):
        one = G[G.arm == "single"].groupby("held_out")[col].agg(["mean", "max"])
        t = G[G.arm != "single"].pivot(index="held_out", columns="arm", values=col)
        t.insert(0, "single (mean)", one["mean"]); t.insert(1, "single (best)", one["max"])
        t["split"] = G.groupby("held_out").split.first(); t["n strong"] = G.groupby("held_out").n_strong.first()
        say(f"\nA. genes: {title}"); say(t.round(2).to_string())
        say("mean over the held-out pairs: " + ", ".join(f"{k} {t[k].mean():.2f}" for k in t.columns[:5]))
        new = t[t.split != 1]
        if len(new):
            say(f"   the {len(new)} pairs of studies new to the model (TEST or projected): " + ", ".join(f"{k} {new[k].mean():.2f}" for k in t.columns[:5]))

    # ---- B. samples and C. specificity
    atlas = c["atlas_score"].reindex(ids).to_numpy(dtype=float)
    base = c["baseline"].reindex(ids).to_numpy(dtype=bool)
    rows, spec = [], []
    for g in studies:
        r_h = np.where(in_fit & (gse == g))[0]
        v_h = value[r_h]
        notg = gse != g
        arms = {c["atlas_name"]: atlas, "atlas axis, within-study fit": within_axis(g), "meta signature": signature(study_mean(STAT, g))}
        for q in pairs.itertuples():
            if q.gse != g:
                arms[f"single|{q.pair}"] = signature(STAT[q.pair])
        for nm, sc in arms.items():
            arm, oth = (nm.split("|") + [""])[:2] if nm.startswith("single") else (nm, "")
            rec = {"held_out": g, "split": int(meta["split"].to_numpy()[r_h[0]]), "arm": arm, "other": oth,
                   "auroc_within_study": auc(sc[r_h[v_h == v_h.max()]], sc[r_h[v_h == v_h.min()]])}
            if c["kind"] == "levels":                       # against the other studies' samples at the reference value
                refs = base & notg
                rec["auroc_below_vs_other_reference"] = auc(sc[refs], sc[r_h[v_h < c["reference"]]])
                rec["auroc_above_vs_other_reference"] = auc(sc[r_h[v_h > c["reference"]]], sc[refs])
            else:
                rec["auroc_high_vs_other_low"] = auc(sc[r_h[v_h == 1]], sc[used & notg & (value == 0)])
                rec["auroc_low_vs_other_high"] = auc(sc[used & notg & (value == 1)], sc[r_h[v_h == 0]])
            rows.append(rec)
            rec = {"arm": arm, "held_out": g, "other": oth}
            for k in c["specificity"]:
                m = base & ~np.isnan(sc) & ~np.isnan(OTHER[k])
                rec[f"r_{k}"] = float(np.corrcoef(sc[m], OTHER[k][m])[0, 1])
            spec.append(rec)
    S = pd.DataFrame(rows); S.to_csv(OUT / f"tables_{name}_samples.tsv", sep="\t", index=False, float_format="%.4f")
    SP = pd.DataFrame(spec); SP.to_csv(OUT / f"tables_{name}_specificity.tsv", sep="\t", index=False, float_format="%.4f")
    cols = [k for k in S.columns if k.startswith("auroc_")]
    per = S.groupby(["arm", "held_out"])[cols].mean()
    say("\nB. samples: AUROC, mean and minimum over the held-out studies (single-study signatures: first the mean over the other studies)")
    say(per.groupby("arm").agg(["mean", "min"]).round(2).to_string())
    k1, k2 = c["specificity"]
    say(f"\nC. specificity among the {int(base.sum())} baseline samples: |r| of the score with the {k1}, with the {k2} (mean, maximum over the fits)")
    say(SP.assign(x=SP[f"r_{k1}"].abs(), y=SP[f"r_{k2}"].abs()).groupby("arm")[["x", "y"]].agg(["mean", "max"]).round(2).to_string())
    out.close()


for n in a.conditions:
    run(n)
