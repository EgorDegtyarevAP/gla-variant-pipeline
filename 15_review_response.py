"""Stage 8. Computations added in response to peer review.

IN:  processed/variants_master, features_structural, features_conservation,
     features_substitution; raw/Human_GLA_orthologues.fa; raw/NM_000169.3.gb.
OUT: results/tables/stats_I_multicollinearity.csv   (VIF + correlation matrix)
     results/tables/stats_I_block_bootstrap.json    (dependence-aware interval)
     results/tables/stats_J_redundancy_sensitivity.csv
     results/tables/stats_K_cpg_null_enumerated.csv
     results/tables/stats_K_cpg_precision.csv
     results/tables/conservation_qc_weights.csv
     results/tables/stats_review_response_report.json

Why this stage exists. Four review points could not be answered from the
existing output:

  1. pairwise correlations do not establish the absence of collinearity, since
     a predictor can be nearly a linear combination of two others while
     correlating only moderately with each -> variance inflation factors;
  2. Henikoff position-based weights reduce compositional redundancy within an
     alignment column but are not a phylogenetic correction, so the agreement
     between weighted and unweighted scores says nothing about whether the
     dense mammalian sampling matters -> conservation recomputed with the
     orthologues capped per identity cluster, using this repository's own
     position_metrics;
  3. the conservation/pathogenic-density correlation is tested over positions
     that are spatially autocorrelated, so its nominal p-value is
     anticonservative -> moving-block bootstrap and circular block permutation;
  4. the CpG null proportions are quoted rounded in the manuscript, and the
     two-sided exact binomial p-value is a step function of the null
     proportion -> the substitution space re-enumerated independently of
     scripts/06_classify_cpg.py and every test recomputed at both precisions.

The stage reproduces the published GEE sample, GEE coefficients, AUC and
Spearman rho before computing anything new, and fails if any of them drifts.
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
import json
from collections import Counter

import numpy as np
import pandas as pd
import statsmodels.api as sm
from Bio.Seq import Seq
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import binomtest, mannwhitneyu, spearmanr
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.tools.tools import add_constant

from gla import conservation as cons
from gla import reference
from gla.common import PROCESSED, RAW, RESULTS, load_config

T = RESULTS / "tables"
CONT = ["rsa", "dist_ligand", "conservation", "blosum62"]
FULL_FORMULA = ("y ~ z_rsa + z_dist_ligand + active_site_i + z_conservation "
                "+ z_blosum62 + alt_seen_i")
BLOCK = 20          # residues; matches the window used for regional clustering
N_BLOCK_DRAWS = 10000
IDENTITY_THRESHOLDS = (0.95, 0.90, 0.80, 0.70)
CAPS = (1, 2)
REPS = 30


# --------------------------------------------------------------------------
def build_model_frame():
    """The GEE design frame, built exactly as scripts/13_multivariable.py does."""
    M = pd.read_parquet(PROCESSED / "variants_master.parquet")
    S = pd.read_parquet(PROCESSED / "features_structural.parquet")
    C = pd.read_csv(PROCESSED / "features_conservation.csv")
    B = pd.read_parquet(PROCESSED / "features_substitution.parquet")
    R = S[S.structure_resolved].set_index("protein_pos")
    a = M[M.S_amen].drop_duplicates("protein")[["protein", "amenability_status"]].copy()
    a["pos"] = a.protein.str.extract(r"(\d+)")[0].astype(int)
    a = a[a.pos.isin(R.index)].reset_index(drop=True)
    a["y"] = (a.amenability_status == "non_amenable").astype(int)
    a = a.merge(R[["rsa", "dist_ligand", "active_site"]], left_on="pos", right_index=True, how="left")
    a = a.merge(C[["protein_pos", "conservation", "valid"]], left_on="pos", right_on="protein_pos", how="left")
    a = a.merge(B[["protein", "blosum62", "alt_seen"]], on="protein", how="left")
    d = a[a.valid.fillna(False)].dropna(subset=CONT + ["alt_seen"]).copy()
    for c in CONT:
        d["z_" + c] = (d[c] - d[c].mean()) / d[c].std()
    d["alt_seen_i"] = d.alt_seen.astype(int)
    d["active_site_i"] = d.active_site.astype(int)
    return M, a, d


def enumerate_substitution_space(cds):
    """Every coding single-nucleotide substitution, classified from scratch.

    Independent of src/gla/cpg.py: the consequence is re-derived by translating
    the mutated codon, and the CpG context is re-read off the reference CDS.
    """
    rows = []
    for i, rb in enumerate(cds):
        ci, off = divmod(i, 3)
        codon = cds[ci * 3: ci * 3 + 3]
        if len(codon) < 3:
            continue
        wt = str(Seq(codon).translate())
        for alt in "ACGT":
            if alt == rb:
                continue
            mt = str(Seq(codon[:off] + alt + codon[off + 1:]).translate())
            cls = ("synonymous" if wt == mt else "nonsense" if mt == "*"
                   else "stop_loss" if wt == "*" else "missense")
            cpg = ((rb == "C" and alt == "T" and i + 1 < len(cds) and cds[i + 1] == "G")
                   or (rb == "G" and alt == "A" and i > 0 and cds[i - 1] == "C"))
            rows.append({"cds_pos": i + 1, "ref": rb, "alt": alt, "codon": codon,
                         "codon_index": ci + 1, "wt_aa": wt, "mt_aa": mt,
                         "class": cls, "cpg_transition": bool(cpg)})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
if __name__ == "__main__":
    cfg_all = load_config()
    SEED = cfg_all["stats"]["random_seed"]
    ccfg = cfg_all["conservation"]
    T.mkdir(parents=True, exist_ok=True)
    rep = {"seed": SEED, "statsmodels": sm.__version__}

    # ---- control: the published results must reproduce --------------------
    M, a3_all, d = build_model_frame()
    print(f"model sample {len(d)} changes / {d.pos.nunique()} positions")
    rep["model_sample"] = {"n_substitutions": int(len(d)), "n_positions": int(d.pos.nunique())}

    for c in CONT:
        assert abs(d["z_" + c].std(ddof=1) - 1) < 1e-9 and abs(d["z_" + c].mean()) < 1e-9, c
    rep["standardisation_unit"] = ("SD computed on the rows the model is fitted on "
                                   f"(n = {len(d)}), i.e. substitution-weighted")

    m = sm.GEE.from_formula(FULL_FORMULA, groups="pos", data=d,
                            family=sm.families.Binomial(),
                            cov_struct=sm.cov_struct.Exchangeable()).fit()
    rep["gee_cov_type"] = str(getattr(m, "cov_type", "n/a"))
    print(f"GEE cov_type = {rep['gee_cov_type']} (statsmodels {sm.__version__} default)")
    assert rep["gee_cov_type"] == "robust", "GEE is no longer using sandwich covariance"

    pub = pd.read_csv(T / "stats_G_gee_amenability.csv")
    chk = pd.DataFrame({"term": m.params.index, "rerun": m.params.values}).merge(pub[["term", "coef"]], on="term")
    assert np.allclose(chk.rerun, chk.coef, atol=5e-4), "GEE coefficients drifted"
    print("control: GEE coefficients reproduce stats_G")

    # ---- 1. multicollinearity -------------------------------------------
    X = d[["z_" + c for c in CONT] + ["active_site_i", "alt_seen_i"]].astype(float)
    X.columns = [c.replace("z_", "") for c in X.columns]
    Xc = add_constant(X, has_constant="add")
    vif = pd.DataFrame({
        "predictor": [c for c in Xc.columns if c != "const"],
        "VIF": [variance_inflation_factor(Xc.values, i)
                for i, c in enumerate(Xc.columns) if c != "const"]})
    vif["tolerance"] = 1 / vif.VIF
    cond = float(np.linalg.cond(((X - X.mean()) / X.std()).values))
    vif.round(4).to_csv(T / "stats_I_multicollinearity.csv", index=False)
    X.corr(method="spearman").round(4).to_csv(T / "stats_I_feature_correlation_rerun.csv")
    rep["vif"] = {r.predictor: round(r.VIF, 3) for r in vif.itertuples()}
    rep["condition_number"] = round(cond, 2)
    print(f"VIF max {vif.VIF.max():.2f} ({vif.loc[vif.VIF.idxmax(), 'predictor']}); "
          f"condition number {cond:.2f}")

    # ---- 2. phylogenetic redundancy -------------------------------------
    ref = reference.load()
    recs, human = cons.load_alignment(RAW / ccfg["alignment"])
    cc = cons.codon_columns(human)
    q, prot = cons.qc_table(recs, human, cc, ref.protein_gb, ccfg)
    kept = q[q.status == "kept"].id.tolist()
    hp = cons.translate_row(human.seq, cc)
    W = cons.position_metrics(prot, kept, hp, ccfg, "henikoff")
    U = cons.position_metrics(prot, kept, hp, ccfg, "unweighted")
    valid = W.valid.values

    mat = np.array([[cons.IDX.get(x, -1) for x in prot[i]] for i in kept])
    w = cons.henikoff_weights(mat)
    n_eff = float(1 / np.sum(w ** 2))
    rel = w * len(w)
    rep["weights"] = {"n_kept": len(kept),
                      "n_effective_inverse_simpson": round(n_eff, 1),
                      "fraction_of_n": round(n_eff / len(kept), 4),
                      "relative_min": round(float(rel.min()), 3),
                      "relative_median": round(float(np.median(rel)), 3),
                      "relative_max": round(float(rel.max()), 3)}
    rep["rho_weighted_vs_unweighted"] = round(
        float(spearmanr(W.conservation[valid], U.conservation[valid]).statistic), 4)
    print(f"effective number of sequences {n_eff:.1f} of {len(kept)}; "
          f"rho(weighted, unweighted) = {rep['rho_weighted_vs_unweighted']}")

    qw = q.drop(columns=[c for c in ("score",) if c in q.columns]).copy()
    wmap = dict(zip(kept, w))
    qw["henikoff_weight"] = qw.id.map(wmap)
    qw["relative_weight"] = qw.henikoff_weight * len(kept)
    qw.round(6).to_csv(T / "conservation_qc_weights.csv", index=False)

    # the stats_A3 sample: substitution level, feature constant within a position
    a3 = a3_all.merge(W[["protein_pos", "valid"]].rename(columns={"valid": "valid_w"}),
                      left_on="pos", right_on="protein_pos", how="left", suffixes=("", "_w"))
    a3 = a3[a3.valid_w.fillna(False)]
    a3 = a3.assign(nonam=a3.y.astype(bool))

    def auc_substitution_level(cons_df):
        cmap = cons_df.set_index("protein_pos").conservation
        vmap = cons_df.set_index("protein_pos").valid
        s = a3.assign(x=a3.pos.map(cmap), ok=a3.pos.map(vmap).fillna(False))
        s = s[s.ok & s.x.notna()]
        xa = s.x[s.nonam].to_numpy(float); xb = s.x[~s.nonam].to_numpy(float)
        if not len(xa) or not len(xb):
            return float("nan")
        return float(mannwhitneyu(xa, xb, alternative="two-sided").statistic / (len(xa) * len(xb)))

    auc_full = auc_substitution_level(W)
    pub_auc = float(pd.read_csv(T / "stats_A3_conservation.csv").iloc[0]["estimate"])
    assert abs(auc_full - pub_auc) < 1e-3, f"AUC drifted: {auc_full} vs {pub_auc}"
    print(f"control: conservation AUC reproduces stats_A3 ({auc_full:.4f})")

    n = len(kept)
    ident = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            b = (mat[i] >= 0) & (mat[j] >= 0)
            ident[i, j] = ident[j, i] = float(np.mean(mat[i][b] == mat[j][b])) if b.any() else 0.0
    Z = linkage(squareform(1 - ident, checks=False), method="average")

    rng = np.random.default_rng(SEED)
    rows = [{"scheme": "full retained set", "clustering_threshold": "", "n_clusters": n,
             "n_sequences": n, "n_valid_positions": int(valid.sum()),
             "spearman_vs_full": 1.0, "spearman_sd": "",
             "auc_non_amenable_vs_amenable": round(auc_full, 4), "auc_sd": ""}]
    for thr in IDENTITY_THRESHOLDS:
        labels = fcluster(Z, t=1 - thr, criterion="distance")
        groups = {}
        for i, lab in enumerate(labels):
            groups.setdefault(lab, []).append(i)
        singletons = all(len(g) == 1 for g in groups.values())
        for cap in CAPS:
            reps = 1 if (cap == 1 and singletons) else REPS
            rh, au, ns, nv = [], [], [], []
            for _ in range(reps):
                keep_i = []
                for g in groups.values():
                    keep_i.extend(g if len(g) <= cap
                                  else rng.choice(g, size=cap, replace=False).tolist())
                ids = [kept[i] for i in sorted(keep_i)]
                Wd = cons.position_metrics(prot, ids, hp, ccfg, "henikoff")
                both = (valid & Wd.valid.values
                        & W.conservation.notna().values & Wd.conservation.notna().values)
                rh.append(spearmanr(Wd.conservation[both], W.conservation[both]).statistic)
                au.append(auc_substitution_level(Wd))
                ns.append(len(ids)); nv.append(int(Wd.valid.sum()))
            rows.append({"scheme": f"<= {cap} sequence(s) per cluster",
                         "clustering_threshold": f"identity >= {thr:.2f}",
                         "n_clusters": len(groups), "n_sequences": int(np.mean(ns)),
                         "n_valid_positions": int(np.mean(nv)),
                         "spearman_vs_full": round(float(np.mean(rh)), 4),
                         "spearman_sd": round(float(np.std(rh)), 4),
                         "auc_non_amenable_vs_amenable": round(float(np.nanmean(au)), 4),
                         "auc_sd": round(float(np.nanstd(au)), 4)})
            print(f"  identity>={thr:.2f} cap {cap}: n={int(np.mean(ns))}, "
                  f"rho={np.mean(rh):.4f}, AUC={np.nanmean(au):.4f}")

    ident_by_id = q.set_index("id").identity
    med = float(np.median([ident_by_id[i] for i in kept]))
    far = [i for i in kept if ident_by_id[i] < med]
    Wf = cons.position_metrics(prot, far, hp, ccfg, "henikoff")
    both = valid & Wf.valid.values & W.conservation.notna().values & Wf.conservation.notna().values
    rows.append({"scheme": "most-similar half of the orthologues removed",
                 "clustering_threshold": f"identity to human < {med:.3f}",
                 "n_clusters": "", "n_sequences": len(far),
                 "n_valid_positions": int(Wf.valid.sum()),
                 "spearman_vs_full": round(float(spearmanr(Wf.conservation[both], W.conservation[both]).statistic), 4),
                 "spearman_sd": "",
                 "auc_non_amenable_vs_amenable": round(auc_substitution_level(Wf), 4),
                 "auc_sd": ""})
    S5 = pd.DataFrame(rows)
    S5.to_csv(T / "stats_J_redundancy_sensitivity.csv", index=False)
    rep["redundancy_sensitivity"] = rows

    # ---- 3. positional non-independence ---------------------------------
    Cv = W[W.valid].set_index("protein_pos")
    cnt = M[M.S_path].protein.str.extract(r"(\d+)")[0].astype(int).value_counts()
    Fd = Cv.assign(n_plp=Cv.index.map(cnt).fillna(0).astype(int))
    x = Fd.conservation.to_numpy(float); y = Fd.n_plp.to_numpy(float)
    rho, p_iid = spearmanr(x, y)
    pub_rho = float(pd.read_csv(T / "stats_F_conservation_summary.csv")
                    .set_index("quantity").loc[
                        "Spearman rho, conservation vs number of P/LP missense per position", "value"])
    assert abs(rho - pub_rho) < 1e-6, f"rho drifted: {rho} vs {pub_rho}"
    print(f"control: conservation-density rho reproduces stats_F ({rho:.6f})")

    rng = np.random.default_rng(SEED)
    nblk = int(np.ceil(len(x) / BLOCK))
    boots = np.empty(N_BLOCK_DRAWS)
    for b in range(N_BLOCK_DRAWS):
        st = rng.integers(0, len(x) - BLOCK + 1, size=nblk)
        idx = np.concatenate([np.arange(s, s + BLOCK) for s in st])[:len(x)]
        boots[b] = spearmanr(x[idx], y[idx]).statistic
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    perms = np.array([spearmanr(x, np.roll(y, rng.integers(1, len(x)))).statistic
                      for _ in range(N_BLOCK_DRAWS)])
    p_block = (1 + np.sum(np.abs(perms) >= abs(rho))) / (1 + N_BLOCK_DRAWS)
    bb = {"n_positions": int(len(Fd)), "spearman_rho": round(float(rho), 6),
          "p_nominal_assuming_independent_positions": float(p_iid),
          "block_length_residues": BLOCK, "n_draws": N_BLOCK_DRAWS,
          "block_bootstrap_ci95": [round(float(lo), 4), round(float(hi), 4)],
          "p_circular_block_permutation": round(float(p_block), 5), "seed": SEED}
    with open(T / "stats_I_block_bootstrap.json", "w") as fh:
        json.dump(bb, fh, indent=2)
    rep["block_bootstrap"] = bb
    print(f"block bootstrap CI95 [{lo:.4f}, {hi:.4f}]; block permutation p = {p_block:.5f}")

    # ---- 4. CpG null, re-enumerated -------------------------------------
    cds = str(ref.cds).upper()
    SUB = enumerate_substitution_space(cds)
    null_rows = []
    for name, g in [("all_coding", SUB)] + [(c, SUB[SUB["class"] == c])
                                            for c in ("missense", "synonymous", "nonsense")]:
        k, nn = int(g.cpg_transition.sum()), len(g)
        null_rows.append({"class": name, "n_possible": nn, "n_cpg_transitions": k,
                          "p_null_full_precision": k / nn,
                          "p_null_pct_2dp": round(100 * k / nn, 2)})
    NULL = pd.DataFrame(null_rows)
    NULL.to_csv(T / "stats_K_cpg_null_enumerated.csv", index=False)
    print(NULL.to_string(index=False, float_format=lambda v: f"{v:.6f}"))

    pubcpg = pd.read_csv(T / "cpg_enrichment.csv")
    assert int(NULL.loc[NULL["class"] == "all_coding", "n_cpg_transitions"].iloc[0]) == \
        int(pubcpg.n_cpg_ts_possible.iloc[0]), "CpG enumeration disagrees with stage 3"
    lut = NULL.set_index("class")
    tests = []
    for _, r in pubcpg.iterrows():
        k, nn = int(r.n_cpg_ts_observed), int(r.n_observed)
        p_pipe = float(r.frac_expected)
        p_round = round(p_pipe * 100, 2) / 100
        cls = r.consequences if r.consequences in lut.index else "all_coding"
        p_enum = float(lut.loc[cls, "p_null_full_precision"])
        tests.append({"sample": r["sample"], "consequences": r.consequences, "k": k, "n": nn,
                      "p_null_pipeline": p_pipe,
                      "p_value_full_precision": binomtest(k, nn, p_pipe).pvalue,
                      "p_null_rounded_2dp": p_round,
                      "p_value_from_rounded_null": binomtest(k, nn, p_round).pvalue,
                      "p_null_independent_enumeration": p_enum,
                      "p_value_independent_enumeration": binomtest(k, nn, p_enum).pvalue,
                      "p_value_published": float(r.p_binomial_two_sided)})
    TT = pd.DataFrame(tests)
    TT["shift_from_rounding"] = (TT.p_value_from_rounded_null - TT.p_value_full_precision).abs()
    assert np.allclose(TT.p_value_full_precision, TT.p_value_published, rtol=1e-6), \
        "recomputed CpG p-values disagree with stage 3"
    TT.to_csv(T / "stats_K_cpg_precision.csv", index=False)
    print("control: all CpG p-values reproduce cpg_enrichment.csv")
    print(f"largest shift from quoting the null rounded to 2 dp: "
          f"{TT.shift_from_rounding.max():.4f} "
          f"({TT.loc[TT.shift_from_rounding.idxmax(), 'sample']})")
    rep["cpg_missense_denominator"] = {
        "independent_enumeration": int(lut.loc["missense", "n_possible"]),
        "stage3": int(pubcpg.loc[pubcpg.consequences == "missense", "n_possible"].iloc[0]),
        "note": ("the difference is the three start-codon bases times three "
                 "alternatives, which stage 3 classifies as start_lost rather "
                 "than missense; the CpG counts are unaffected")}
    rep["largest_rounding_shift"] = round(float(TT.shift_from_rounding.max()), 5)

    with open(T / "stats_review_response_report.json", "w") as fh:
        json.dump(rep, fh, indent=2)
    print(f"\nwrote 7 files to {T}")
