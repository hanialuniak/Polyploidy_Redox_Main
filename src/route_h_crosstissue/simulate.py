"""Fake per-comparison exports, to test the cross-tissue notebook before it sees real data.

Scenarios
  flat     every comparison has an unremarkable thioredoxin arm; the notebook must report
           "not induced" everywhere and must still find the planted mitotic fall.
  induced  the arm is genuinely raised in two comparisons; the notebook must find exactly those.
  sparse   the arm genes are barely detected in one comparison; that comparison must be reported
           as "not tested", NOT as a null.
"""
import os, sys
import numpy as np
import pandas as pd

OUT, SCEN = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "flat")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)

ARM = ["Trx-2", "Trxr-1", "Txl", "dhd", "Trxr-2", "TrxT"]
OTHER = {"Jafrac1": 0, "Prx2540-1": 0, "Prx2540-2": 0, "Cat": 0, "Sod1": 0, "Sod2": 0,
         "Sod3": 0, "Gclc": 0, "Gclm": 0, "Zw": 0, "Pgd": 0, "Men": 0, "Idh": 0}
MITOTIC = ["polo", "aurB", "pav", "Incenp", "CycB", "stg"]
LICENSING = ["geminin", "dup", "Cdc6", "Orc1", "Mcm5"]
BACKGROUND = [f"CG{i}" for i in range(4000)]

# a source that uses the other annotation's symbols, to exercise the alias map
ALIAS_TAGS = {"gut_ec_vs_ee": {"Trx-2": "Trx2", "Trxr-1": "Trxr1", "Jafrac1": "Prx2"}}

TAGS = ["gland", "s2_myb", "follicle_rust", "germline", "gut_ec_vs_ee", "optic_lobe"]
ARM_UP = {"follicle_rust": 1.2, "gut_ec_vs_ee": 1.0} if SCEN == "induced" else {}

for tag in TAGS:
    genes = BACKGROUND + ARM + list(OTHER) + MITOTIC + LICENSING
    fc = rng.normal(0, 0.6, len(genes))
    lvl = rng.normal(5, 2.2, len(genes))
    d = pd.DataFrame({"gene": genes, "log2FC": fc, "expr_level": lvl})
    d = d.set_index("gene")
    d.loc[MITOTIC, "log2FC"] = rng.normal(-2.4, 0.3, len(MITOTIC))     # the positive control
    d.loc[LICENSING, "log2FC"] = rng.normal(-0.8, 0.3, len(LICENSING))
    d.loc[["Cat", "Gclc", "Gclm"], "log2FC"] = rng.normal(1.3, 0.3, 3)  # a class that does rise
    d.loc[ARM, "log2FC"] = rng.normal(ARM_UP.get(tag, 0.0), 0.35, len(ARM))
    d["detect_a"] = np.clip(rng.beta(2, 3, len(d)), 0.02, 0.99)
    d["detect_b"] = np.clip(d.detect_a + rng.normal(0, 0.05, len(d)), 0.01, 0.99)
    if tag in ("gland", "optic_lobe"):                                  # bulk: no detection
        d["detect_a"] = d["detect_b"] = np.nan
    if SCEN == "sparse" and tag == "germline":
        d.loc[ARM, ["detect_a", "detect_b"]] = 0.03
    d.loc[["dhd", "TrxT"], ["detect_a", "detect_b"]] = 0.02             # tissue-restricted
    d = d.reset_index().rename(columns={"index": "gene"})
    ren = ALIAS_TAGS.get(tag, {})
    d["gene"] = [ren.get(g, g) for g in d.gene]
    d["n_cells_a"], d["n_cells_b"], d["tag"], d["note"] = 400, 400, tag, f"simulated {SCEN}"
    d.to_csv(os.path.join(OUT, f"crosstissue_{tag}.csv"), index=False)

print(f"ok {SCEN}: {len(TAGS)} comparisons, arm raised in {sorted(ARM_UP) or 'none'}")
