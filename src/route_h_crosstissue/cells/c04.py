#@title Cell 4 - The same test in every tissue, with a sensitivity bound
# For each set in each comparison: the mean log2 change of its measurable genes, against 2,000
# random sets of the same size drawn to match the expression distribution of those genes.
# Reported alongside is the effect that WOULD have reached significance - the 97.5th percentile of
# the null. That number is what turns "we saw nothing" into "an induction above X would have been
# seen and was not", which is the only form of a flat result worth showing.

def matched_null(d, genes, n_sets):
    have_expr = d.expr_level.notna().any()
    if have_expr:
        bins = pd.qcut(d.expr_level.rank(method="first"), 10, labels=False)
        pools = {b: d.index[bins == b].to_numpy() for b in range(10)}
        gb = [bins[g] for g in genes]
        draws = np.array([[rng.choice(pools[b]) for b in gb] for _ in range(n_sets)])
    else:
        allg = d.index.to_numpy()
        draws = rng.choice(allg, size=(n_sets, len(genes)))
    return np.array([d.log2FC.reindex(r).mean() for r in draws]), have_expr


res = []
for tag, d in comps.items():
    for sname, genes in SETS.items():
        ok = triage[(triage.comparison == tag) & (triage.set == sname) &
                    (triage.verdict == "measurable")].gene.tolist()
        if len(ok) < MIN_MEASURABLE:
            res.append(dict(comparison=tag, set=sname, n_measurable=len(ok),
                            observed=np.nan, verdict="not tested (too few measurable genes)"))
            continue
        obs = d.log2FC.reindex(ok).mean()
        null, matched = matched_null(d, ok, N_RANDOM_SETS)
        centred = obs - np.median(null)
        p = (1 + min((null >= obs).sum(), (null <= obs).sum())) * 2 / (N_RANDOM_SETS + 1)
        res.append(dict(comparison=tag, set=sname, n_measurable=len(ok),
                        observed=obs, null_median=float(np.median(null)),
                        effect=centred, p=min(p, 1.0),
                        detectable_rise=float(np.percentile(null, 97.5) - np.median(null)),
                        null_matched=matched, verdict=""))
res = pd.DataFrame(res)

# BH within each comparison, across the sets tested there
res["q"] = np.nan
for tag, idx in res.dropna(subset=["p"]).groupby("comparison").groups.items():
    sub = res.loc[idx].sort_values("p")
    q = np.minimum.accumulate(
        (sub.p.to_numpy() * len(sub) / np.arange(1, len(sub) + 1))[::-1])[::-1].clip(max=1)
    res.loc[sub.index, "q"] = q
res.to_csv(os.path.join(GDIR, "thioredoxin_set_tests.csv"), index=False)

print("=== positive controls: these must move, or the comparison is not finding the switch ===")
ctl = res[res.set.str.startswith("CONTROL")]
display(ctl[["comparison", "set", "n_measurable", "effect", "q", "verdict"]].round(3))
bad = ctl[(ctl.set == "CONTROL: mitotic") & (ctl.effect > -0.3)]
if len(bad):
    print(f"\n*** Mitotic genes do not fall in: {', '.join(bad.comparison)}. Those comparisons are")
    print("    not finding endocycling cells and their redox numbers mean nothing. Drop them ***")

print("\n=== the thioredoxin arm, every comparison ===")
arm = res[res.set == FOCAL].copy()
arm["reads_as"] = np.where(arm.verdict != "", arm.verdict,
                  np.where(arm.q < 0.1, np.where(arm.effect > 0, "INDUCED", "falls"),
                           "not induced"))
display(arm[["comparison", "n_measurable", "observed", "effect", "p", "q",
             "detectable_rise", "null_matched", "reads_as"]].round(3))

tested = arm[arm.verdict == ""]
if len(tested):
    worst = tested.detectable_rise.max()
    print(f"\nSensitivity: across the comparisons that could be tested, an induction of "
          f"{tested.detectable_rise.min():.2f} to {worst:.2f} log2 would have been detected.")
    print(f"Observed effects run {tested.effect.min():+.2f} to {tested.effect.max():+.2f}.")
    n_ind = int((tested.q < 0.1).sum() and (tested[tested.q < 0.1].effect > 0).sum())
    print(f"Comparisons where the arm is induced at q < 0.1: {n_ind} of {len(tested)}.")

print("\n=== every set, for the comparison figure ===")
display(res.pivot(index="set", columns="comparison", values="effect").reindex(SETS.keys()).round(2))
