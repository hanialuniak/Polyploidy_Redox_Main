#@title Cell 3 - One gene set for every tissue, and the measurability triage
# The arm is split into a core that is expressed broadly and a tissue-restricted extension, because
# dhd is an ovary thioredoxin and TrxT a testis one: including them everywhere would count them as
# "not induced" in tissues that never express them, which is not the same claim.
SETS = {
    "Thioredoxin arm (core)":        "Trx-2 Trxr-1 Txl",
    "Thioredoxin arm (+restricted)": "Trx-2 Trxr-1 Txl dhd Trxr-2 TrxT",
    "Cytosolic peroxiredoxins":      "Jafrac1 Prx2540-1 Prx2540-2",
    "Catalase and SOD":              "Cat Sod1 Sod2 Sod3",
    "Glutathione synthesis":         "Gclc Gclm",
    "NADPH supply":                  "Zw Pgd Men Idh",
    "CONTROL: mitotic":              "polo aurB pav Incenp CycB stg",
    "CONTROL: licensing":            "geminin dup Cdc6 Orc1 Mcm5",
}
SETS = {k: v.split() for k, v in SETS.items()}
FOCAL = "Thioredoxin arm (core)"

rows = []
for tag, d in comps.items():
    pct = d.log2FC.rank(pct=True) * 100
    epct = d.expr_level.rank(pct=True) * 100 if d.expr_level.notna().any() else pd.Series(np.nan, index=d.index)
    det = d[["detect_a", "detect_b"]].max(axis=1)
    for sname, genes in SETS.items():
        for g in genes:
            if g not in d.index:
                rows.append(dict(comparison=tag, set=sname, gene=g, log2FC=np.nan,
                                 verdict="not detected"))
                continue
            fc, e, dt = d.log2FC[g], epct.get(g, np.nan), det.get(g, np.nan)
            if pd.notna(dt) and dt < MIN_DETECT:
                v = "too sparse to judge"
            elif pd.notna(e) and e > CEILING_PCT and abs(fc) < CEILING_FC:
                v = "at ceiling"
            else:
                v = "measurable"
            rows.append(dict(comparison=tag, set=sname, gene=g, log2FC=fc,
                             expr_pct=e, detect_max=dt, fc_pct=pct[g], verdict=v))
triage = pd.DataFrame(rows)
triage.to_csv(os.path.join(GDIR, "thioredoxin_triage.csv"), index=False)

counts = (triage.assign(ok=triage.verdict.eq("measurable"))
          .pivot_table(index="set", columns="comparison", values="ok", aggfunc="sum")
          .reindex(SETS.keys()).astype(int))
print("=== measurable genes per set per comparison ===")
print(f"(set size in brackets; fewer than {MIN_MEASURABLE} measurable = not tested, not a null)")
counts.index = [f"{k} [{len(v)}]" for k, v in SETS.items()]
display(counts)

tiny = [k for k, v in SETS.items() if len(v) < MIN_MEASURABLE]
if tiny:
    print(f"\nThese sets are smaller than MIN_MEASURABLE ({MIN_MEASURABLE}) and so can never be")
    print(f"tested under this rule, in any tissue: {', '.join(tiny)}.")
    print("Either add a gene to them or accept that they are not part of the comparison; they")
    print("are left out of the figure rather than shown as empty.")

thin = counts.loc[[f"{FOCAL} [{len(SETS[FOCAL])}]"]]
if (thin < MIN_MEASURABLE).any().any():
    weak = list(thin.columns[(thin < MIN_MEASURABLE).to_numpy()[0]])
    print(f"\nThe core arm falls below {MIN_MEASURABLE} measurable genes in: {', '.join(weak)}.")
    print("Those comparisons cannot contribute to a 'not induced anywhere' claim and are reported")
    print("as not tested below. Consider the +restricted set for the ovary comparisons only.")

why = triage[(triage.set == FOCAL) & (triage.verdict != "measurable")]
if len(why):
    print("\nWhy each core-arm gene was set aside, where it was:")
    display(why[["comparison", "gene", "verdict", "expr_pct", "detect_max"]].round(2))
