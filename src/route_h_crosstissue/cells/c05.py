#@title Cell 5 - The control that makes the absence mean something
# A module that never moves could be a module that cannot move. GSE178464 settles that: in diploid
# S2R+ cells under arsenite the same genes are switched on strongly. These values are the authors'
# own DESeq2 output as recorded in `claude/cross-tissue-and-thioredoxin.md` - they are NOT
# recomputed here, and the table says so, because quoting someone else's numbers as if they were
# ours is the one thing that would undermine the argument this figure is making.
INDUCIBILITY = pd.DataFrame([
    {"gene": "Trx-2",  "log2FC_3h": 0.69, "log2FC_6h": 0.90, "padj_3h": 7e-59},
    {"gene": "Trxr-1", "log2FC_3h": 0.53, "log2FC_6h": 0.81, "padj_3h": np.nan},
    {"gene": "Gclc",   "log2FC_3h": 0.76, "log2FC_6h": 1.21, "padj_3h": np.nan},
    {"gene": "GstD1",  "log2FC_3h": 0.67, "log2FC_6h": 1.34, "padj_3h": np.nan},
    {"gene": "cnc",    "log2FC_3h": 0.28, "log2FC_6h": 0.69, "padj_3h": np.nan},
])
INDUCIBILITY["source"] = "GSE178464, S2R+ 0.5 mM arsenite, authors' DESeq2 (not recomputed here)"
print("=== the arm IS inducible in fly cells ===")
display(INDUCIBILITY)
arm_ind = INDUCIBILITY[INDUCIBILITY.gene.isin(SETS[FOCAL])]
print(f"Core-arm genes under arsenite: mean +{arm_ind.log2FC_3h.mean():.2f} at 3 h, "
      f"+{arm_ind.log2FC_6h.mean():.2f} at 6 h.")

print("""
Two caveats to carry into the figure legend. Arsenite is a thiol and electrophile stress acting
through cnc, not nuclear H2O2 acting through p53, so it shows the module can be transcribed, not
that this particular stimulus is the relevant one. And S2 cells are not cleanly diploid. A
GSE220760 experiment with 10 mM H2O2 for 30 min shows no transcriptional change at all, which is
too early to be informative either way.
""")

tested = res[(res.set == FOCAL) & (res.verdict == "")]
if len(tested):
    print("=== the claim this supports, in one sentence ===")
    print(f"In {len(tested)} fly comparisons spanning "
          f"{', '.join(sorted(tested.comparison))}, the thioredoxin arm is not induced "
          f"(effects {tested.effect.min():+.2f} to {tested.effect.max():+.2f}, "
          f"minimum detectable rise {tested.detectable_rise.min():.2f} log2), while the same genes "
          f"rise by +{arm_ind.log2FC_3h.mean():.2f} under arsenite in diploid fly cells.")
    others = res[(~res.set.str.startswith("CONTROL")) & (res.set != FOCAL) &
                 (res.verdict == "") & (res.q < 0.1) & (res.effect > 0)]
    if len(others):
        print(f"\nIn the same cells, these removal classes DO rise at q < 0.1: "
              f"{', '.join(sorted(set(others.set)))}.")
        print("That contrast is the figure's point: the cells are not failing to change anything,")
        print("they are failing to change this.")
    else:
        print("\nNOTE: no other removal class rises significantly either, in these comparisons.")
        print("The 'everything else rises, this does not' contrast is then NOT supported, and the")
        print("claim must be narrowed to the arm alone. Check this before drafting the legend.")
