"""
SR_LAW / sr_ceiling.py -- the grammar-independent ceiling of the feature set.

The SR search is a search over a stated grammar.  A no-go over that grammar is only interesting
if a *more* flexible function of the same features also fails; otherwise the answer is "the
grammar was too small".  This script therefore fits flexible classifiers (logistic, gradient
boosting, random forest, RBF-SVM, k-NN) to the label "is a 105 HUD" against SPARC's faint
quartile (and against SPARC all), with repeated stratified cross-validation, and reports the
best cross-validated AUC any function of these features reaches.

No target of the law is used here: the label is the sample identity.  This is a bound on what a
perfect key built from these features could do, not a candidate law.

Run:  python3 -B sr_ceiling.py     -> ceiling.json, printed table
"""
import os, sys, json
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.svm import SVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score
from sklearn.base import clone

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S


def cv_auc(model, X, y, n_splits=5, n_repeats=20, seed=0):
    rskf = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
    aucs = []
    for tr, te in rskf.split(X, y):
        if len(np.unique(y[te])) < 2:
            continue
        m = clone(model)
        with np.errstate(all="ignore"):
            m.fit(X[tr], y[tr])
            p = m.predict_proba(X[te])[:, 1]
        aucs.append(roc_auc_score(y[te], p))
    return float(np.mean(aucs)), float(np.std(aucs)), len(aucs)


def main():
    HUD, SP = S.load_table()
    faint = S.sub(SP, "faint")
    out = {}
    MODELS = {
        "logistic": make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)),
        "logistic C=0.1": make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000)),
        "gradient boosting": GradientBoostingClassifier(n_estimators=200, max_depth=2,
                                                        learning_rate=0.05, random_state=0),
        "random forest": RandomForestClassifier(n_estimators=400, min_samples_leaf=2, random_state=0),
        "RBF-SVM": make_pipeline(StandardScaler(), SVC(C=1.0, gamma="scale", probability=True,
                                                       random_state=0)),
        "k-NN (k=7)": make_pipeline(StandardScaler(), KNeighborsClassifier(n_neighbors=7)),
    }
    for feats, tag in ((list(S.FEATS), "6 brief features"),
                       (list(S.FEATS) + ["lv"], "6 + V_rot")):
        Xh = np.array([[x[f] for f in feats] for x in HUD], float)
        for name, sub in (("faint", faint), ("all", SP)):
            Xs = np.array([[x[f] for f in feats] for x in sub], float)
            X = np.vstack([Xh, Xs])
            y = np.r_[np.ones(len(Xh)), np.zeros(len(Xs))]
            row = {}
            for mn, m in MODELS.items():
                mu, sd, k = cv_auc(m, X, y)
                row[mn] = dict(auc=mu, sd=sd, folds=k)
            # single-feature ceiling
            single = {}
            for j, f in enumerate(feats):
                a, b = Xh[:, j], Xs[:, j]
                gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
                auc = float(gt / (len(a) * len(b)))
                single[f] = dict(auc=auc, auc_folded=max(auc, 1 - auc))
            out["%s|vs_%s" % (tag, name)] = dict(models=row, single=single,
                                                 n_pos=len(Xh), n_neg=len(Xs),
                                                 features=feats)
    json.dump(out, open(os.path.join(HERE, "ceiling.json"), "w"), indent=1)

    for k, v in out.items():
        print("=" * 96)
        print("%s   n_pos %d  n_neg %d" % (k, v["n_pos"], v["n_neg"]))
        for mn, r in v["models"].items():
            print("   %-18s CV AUC %.3f +- %.3f  (%d folds)" % (mn, r["auc"], r["sd"], r["folds"]))
        print("   single feature (raw | folded): " + "  ".join(
            "%s %.3f|%.3f" % (f, d["auc"], d["auc_folded"]) for f, d in v["single"].items()))


if __name__ == "__main__":
    main()
