#@title Cell 6 - The figure
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#9a9a9a"
INK, META, RULE = "#191919", "#5f5f5f", "#dedede"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "figure.facecolor": "white", "axes.facecolor": "white",
                     "axes.edgecolor": RULE, "text.color": INK,
                     "axes.labelcolor": META, "xtick.color": META, "ytick.color": META})

order = [s for s in SETS if not s.startswith("CONTROL") and s != "Thioredoxin arm (+restricted)"]
tags = [t for t in comps if ((res.comparison == t) & (res.set == FOCAL) & (res.verdict == "")).any()]
if not tags:
    print("No comparison passed the measurability rule for the core arm; nothing to draw.")
else:
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 0.42 * len(tags) + 2.0),
                             gridspec_kw={"width_ratios": [2.5, 1.0]})
    ax = axes[0]
    for k, sname in enumerate(order):
        focal = sname == FOCAL
        xs, ys = [], []
        for i, t in enumerate(tags):
            r = res[(res.comparison == t) & (res.set == sname)]
            if len(r) and r.verdict.iloc[0] == "":
                xs.append(r.effect.iloc[0]); ys.append(i + (k - len(order) / 2) * 0.11)
        if not xs:
            continue          # a set no comparison could test gets no legend entry either
        ax.scatter(xs, ys, s=46 if focal else 22, zorder=4 if focal else 3,
                   color=ORANGE if focal else GREY, alpha=1.0 if focal else 0.65,
                   edgecolor="white", linewidth=0.6 if focal else 0.0, label=sname)
    lo, hi = ax.get_xlim()
    ax.set_xlim(lo, hi + (hi - lo) * 0.12)
    for i, t in enumerate(tags):
        r = res[(res.comparison == t) & (res.set == FOCAL)]
        ax.text(ax.get_xlim()[1], i, f"n={int(r.n_measurable.iloc[0])} ", fontsize=6.5,
                color=META, va="center", ha="right")
    ax.axvline(0, color=INK, lw=1.0, zorder=2)
    ax.set_yticks(range(len(tags)), [t.replace("_", " ") for t in tags])
    ax.invert_yaxis()
    ax.set_xlabel("set mean log2 change, minus expression-matched random sets")
    # The title states the result, so it is written from the result and not fixed in advance.
    tested_f = res[(res.set == FOCAL) & (res.verdict == "")]
    up = tested_f[(tested_f.q < 0.1) & (tested_f.effect > 0)]
    if len(up) == 0:
        headline = f"The thioredoxin arm is not induced in any of {len(tested_f)} fly polyploid comparisons"
    elif len(up) == len(tested_f):
        headline = f"The thioredoxin arm is induced in all {len(tested_f)} comparisons"
    else:
        headline = (f"The thioredoxin arm is induced in {len(up)} of {len(tested_f)} comparisons: "
                    + ", ".join(sorted(up.comparison)).replace("_", " "))
    ax.set_title(headline, loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.22), ncol=3)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=0)
    ax.grid(axis="x", color=RULE, lw=0.7); ax.set_axisbelow(True)

    ax2 = axes[1]
    g = INDUCIBILITY[INDUCIBILITY.gene.isin(SETS[FOCAL] + ["Gclc", "GstD1"])]
    y = np.arange(len(g))
    ax2.barh(y + 0.19, g.log2FC_3h, height=0.34, color=BLUE, label="3 h")
    ax2.barh(y - 0.19, g.log2FC_6h, height=0.34, color="#8bbcf0", label="6 h")
    ax2.set_yticks(y, g.gene); ax2.invert_yaxis()
    ax2.axvline(0, color=INK, lw=1.0)
    ax2.set_xlabel("log2 change")
    ax2.set_title("but it is inducible:\narsenite, diploid S2R+", loc="left", fontsize=9)
    ax2.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.22))
    for sp in ("top", "right", "left"):
        ax2.spines[sp].set_visible(False)
    ax2.tick_params(length=0)
    ax2.grid(axis="x", color=RULE, lw=0.7); ax2.set_axisbelow(True)
    fig.text(0.60, -0.02, "arsenite values: GSE178464, authors' DESeq2, not recomputed here",
             fontsize=6, color=META)

    # Methods: thioredoxin_crosstissue.png
    # 1. Per-comparison fold changes exported from each route notebook, symbols normalised and
    #    aliased so that Trx2/Trx-2 and Prx2/Jafrac1 match across sources.
    # 2. Genes triaged per comparison into measurable, at ceiling, too sparse or not detected; a
    #    set with fewer than three measurable genes is reported as not tested, not as a null.
    # 3. Left: set mean log2 change minus the median of 2,000 expression-decile-matched random
    #    sets of the same size. n is the number of measurable thioredoxin genes in that comparison.
    # 4. Right: the same genes under arsenite in diploid S2R+ cells, taken from the authors' own
    #    DESeq2 output for GSE178464 and not recomputed here.
    fig.tight_layout()
    out = os.path.join(GDIR, "thioredoxin_crosstissue.png")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.show()
    print("Saved", out)
    print("Also saved: thioredoxin_set_tests.csv, thioredoxin_triage.csv")
