#@title Export this comparison for the cross-tissue analysis
# Paste this cell at the END of any route notebook and run it after that notebook has finished.
# It writes ONE file in a uniform schema, which the cross-tissue notebook reads. Nothing is
# recomputed here: it only copies out what that notebook already has in memory.
#
# Why this exists. The cross-tissue test needs, for every comparison, the fold change of EVERY
# gene and its expression level - not just the genes in a redox set. Without the background it is
# impossible to draw expression-matched random sets, and without those the comparison between
# tissues is not like for like. The saved genes.csv files hold only the set members, so the
# background has to come out of the live kernel.

TAG = "follicle_rust"   #@param {type:"string"}
OUT = "/content/drive/MyDrive/Colab Notebooks/crosstissue"   #@param {type:"string"}
#@markdown Suggested tags: `gland`, `s2_cyca`, `s2_myb`, `follicle_rust`, `follicle_jevitt`,
#@markdown `germline`, `gut_ec_vs_ee`, `gut_ec_vs_isc`, `optic_lobe`.

import os
import numpy as np
import pandas as pd
os.makedirs(OUT, exist_ok=True)
G = globals()


def _detect(idx_a, idx_b, genes):
    """Per-gene detection fraction in two cell groups, when the count matrix is in the kernel."""
    if not all(k in G for k in ("X", "gpos")):
        return None, None, None, None
    cols = [G["gpos"][g] for g in genes if g in G["gpos"]]
    keep = [g for g in genes if g in G["gpos"]]
    da = pd.Series(np.asarray((G["X"][idx_a][:, cols] > 0).mean(axis=0)).ravel(), index=keep)
    db = pd.Series(np.asarray((G["X"][idx_b][:, cols] > 0).mean(axis=0)).ravel(), index=keep)
    return da, db, len(idx_a), len(idx_b)


def _finish(fc, level, da=None, db=None, na=None, nb=None, note=""):
    fc = pd.Series(fc).dropna()
    out = pd.DataFrame({"gene": fc.index, "log2FC": fc.to_numpy()})
    out["expr_level"] = pd.Series(level).reindex(fc.index).to_numpy() if level is not None else np.nan
    out["detect_a"] = pd.Series(da).reindex(fc.index).to_numpy() if da is not None else np.nan
    out["detect_b"] = pd.Series(db).reindex(fc.index).to_numpy() if db is not None else np.nan
    out["n_cells_a"], out["n_cells_b"] = na, nb
    out["tag"], out["note"] = TAG, note
    path = os.path.join(OUT, f"crosstissue_{TAG}.csv")
    out.to_csv(path, index=False)
    print(f"Wrote {len(out):,} genes to {path}")
    print(f"   expression level present: {out.expr_level.notna().any()}")
    print(f"   detection fractions present: {out.detect_a.notna().any()}")
    if not out.expr_level.notna().any():
        print("   *** No expression level found. The cross-tissue notebook will fall back to an")
        print("       UNMATCHED null for this comparison and will say so. Prefer to fix this. ***")
    return out


found = None

# --- Route E, follicle cells: fc over all genes, Lp the pseudobulk log2 CPM ---
if found is None and "fc" in G and "Lp" in G and "cells" in G and "MIT" in G:
    lvl = G["Lp"].mean(axis=1)
    idx_a = np.flatnonzero(((G["cells"].role == G["MIT"]) & G["cells"].low_stress).to_numpy())
    idx_b = np.flatnonzero(((G["cells"].role == G["ENDO"]) & G["cells"].low_stress).to_numpy())
    da, db, na, nb = _detect(idx_a, idx_b, list(G["fc"].index))
    found = _finish(G["fc"], lvl, da, db, na, nb, "endocycling vs mitotic follicle cells")

# --- Route E, germline arm ---
elif found is None and "fc_gl" in G and "Lg" in G:
    lvl = G["Lg"].mean(axis=1)
    da = db = na = nb = None
    if all(k in G for k in ("cells", "GMIT", "GENDO", "low_g")):
        ia = np.flatnonzero(((G["cells"].gl_role == G["GMIT"]) & G["low_g"]).to_numpy())
        ib = np.flatnonzero(((G["cells"].gl_role == G["GENDO"]) & G["low_g"]).to_numpy())
        da, db, na, nb = _detect(ia, ib, list(G["fc_gl"].index))
    found = _finish(G["fc_gl"], lvl, da, db, na, nb, "endocycling vs mitotic germline")

# --- Route D / Route F, bulk pseudobulk with a dict of group means ---
elif found is None and "gmean" in G and "CONTRASTS" in G:
    gm = G["gmean"]
    t, r = G["CONTRASTS"][0]
    fc = gm[t] - gm[r]
    lvl = pd.concat([pd.Series(v) for v in gm.values()], axis=1).mean(axis=1)
    found = _finish(fc, lvl, note=f"{t} vs {r}")
    if len(G["CONTRASTS"]) > 1:
        print(f"   NOTE: this notebook has {len(G['CONTRASTS'])} contrasts and only the first was")
        print(f"   written. Re-run this cell with TAG changed for each of: {G['CONTRASTS']}")
        print("   after editing CONTRASTS[0], or export each separately.")

# --- Route B bulk, age x region interaction ---
elif found is None and "gene_result" in G and "interaction" in G["gene_result"].columns:
    gr = G["gene_result"].set_index("gene")
    lvl = None
    for cand in ("expr_mean", "mean_expr", "baseMean", "level"):
        if cand in gr.columns:
            lvl = gr[cand]
            break
    if lvl is None:
        for cand in ("expr", "lcpm", "mat", "E"):
            if cand in G and hasattr(G[cand], "mean"):
                try:
                    lvl = pd.DataFrame(G[cand]).mean(axis=1).reindex(gr.index)
                    break
                except Exception:
                    pass
    found = _finish(gr["interaction"], lvl, note="optic lobe vs central brain, age interaction")

if found is None:
    print("Could not recognise this notebook's variables. Nothing was written.")
    print("Series and frames currently in memory that might hold fold changes:")
    for k, v in G.items():
        if k.startswith("_"):
            continue
        if isinstance(v, pd.Series) and v.dtype.kind == "f" and len(v) > 500:
            print(f"   Series {k}: {len(v):,} values, index looks like {list(v.index[:3])}")
        if isinstance(v, pd.DataFrame) and len(v) > 500:
            print(f"   DataFrame {k}: {v.shape}, columns {list(v.columns)[:8]}")
    print("Send that list and the cross-tissue notebook can be pointed at the right names.")
