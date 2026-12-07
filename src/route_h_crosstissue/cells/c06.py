#@title Cell 6 - The figure
# One cell per set per comparison. The earlier dot-plot version of this figure was wrong: four of
# the five sets were drawn in the same grey with separate legend entries, so the legend claimed a
# distinction the plot could not show, and which set a dot belonged to was carried by a small
# vertical offset that reads as jitter. A grid has one row and one column per value, so there is
# nothing to decode.
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

BLUE, ORANGE = "#257de0", "#f47230"
INK, META, RULE = "#191919", "#5f5f5f", "#dedede"
DIVERGING = LinearSegmentedColormap.from_list("bo", [BLUE, "#eeeeee", ORANGE])
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "figure.facecolor": "white", "axes.facecolor": "white",
                     "axes.edgecolor": RULE, "text.color": INK,
                     "axes.labelcolor": META, "xtick.color": META, "ytick.color": META})

order = [s for s in SETS if not s.startswith("CONTROL") and s != "Thioredoxin arm (+restricted)"]
order = [s for s in order if ((res.set == s) & (res.verdict == "")).any()]
order = [FOCAL] + [s for s in order if s != FOCAL]
tags = [t for t in comps if ((res.comparison == t) & (res.set == FOCAL) & (res.verdict == "")).any()]

if not tags:
    print("No comparison passed the measurability rule for the core arm; nothing to draw.")
else:
    M = (res.pivot(index="set", columns="comparison", values="effect")
            .reindex(index=order, columns=tags))
    lim = float(np.nanmax(np.abs(M.to_numpy()))) or 1.0
    fig, axes = plt.subplots(1, 2, figsize=(1.05 * len(tags) + 4.4, 0.52 * len(order) + 2.1),
                             gridspec_kw={"width_ratios": [max(len(tags), 3), 2.2]})
    ax = axes[0]
    im = ax.imshow(M.to_numpy(), cmap=DIVERGING, norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for i, sname in enumerate(order):
        for j, t in enumerate(tags):
            r = res[(res.comparison == t) & (res.set == sname)]
            v = r.effect.iloc[0] if len(r) else np.nan
            if len(r) == 0 or r.verdict.iloc[0] != "" or pd.isna(v):
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="white",
                                           edgecolor=RULE, hatch="////", lw=0.5))
                ax.text(j, i, "n.t.", ha="center", va="center", fontsize=6.5, color=META)
            else:
                star = "*" if r.q.iloc[0] < 0.1 else ""
                ax.text(j, i, f"{v:+.2f}{star}", ha="center", va="center", fontsize=7,
                        color="white" if abs(v) > 0.62 * lim else INK)
    # Raw tags are unreadable on an axis: "gut ec vs ee" says nothing unless you already know that
    # enteroendocrine cells are the diploid, differentiated comparator. Each label names the
    # polyploid cells and what they are compared against, with the comparator's ploidy.
    LABELS = {
        "follicle_rust":   "Follicle cells\nvs mitotic (2n)",
        "follicle_jevitt": "Follicle cells\nvs mitotic (2n), 2nd atlas",
        "germline":        "Nurse cells\nvs mitotic cystocytes (2n)",
        "gland":           "Salivary gland\nvs brain + discs (2n)",
        "s2_cyca":         "S2 endocycles\nvs control (CycA RNAi)",
        "s2_myb":          "S2 endocycles\nvs control (Myb RNAi)",
        "gut_ec_vs_ee":    "Gut enterocytes\nvs enteroendocrine (2n)",
        "gut_ec_vs_isc":   "Gut enterocytes\nvs stem/progenitor (2n)",
        "optic_lobe":      "Optic lobe\nvs central brain, ageing",
    }
    ax.set_xticks(range(len(tags)),
                  [LABELS.get(t, t.replace("_", " ")) for t in tags], rotation=30, ha="right")
    ax.set_yticks(range(len(order)), order)
    ax.get_yticklabels()[0].set_color(INK)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.axhline(0.5, color=INK, lw=1.4)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)

    tested_f = res[(res.set == FOCAL) & (res.verdict == "")]
    up = tested_f[(tested_f.q < 0.1) & (tested_f.effect > 0)]
    # The title says what the figure means in plain words. It is written from the result, not fixed
    # in advance, because the contrast it draws has to be true of the rows actually plotted: if no
    # other class rises either, "while others are switched on" would be a false claim.
    others_up = res[(~res.set.str.startswith("CONTROL")) & (res.set != FOCAL) &
                    (res.verdict == "") & (res.q < 0.1) & (res.effect > 0)]
    # "other classes are switched on" needs more than one significant cell behind it, or the
    # contrast in the title rests on a single number.
    if len(up) == 0 and len(others_up) >= 2:
        headline = ("Polyploid cells switch on other antioxidant genes, but never the "
                    "thioredoxin system")
    elif len(up) == 0 and len(others_up) == 1:
        o = others_up.iloc[0]
        headline = (f"The thioredoxin system is not switched on in any comparison; of the other "
                    f"classes only {o.set[0].lower() + o.set[1:]} rises, and only in one")
    elif len(up) == 0:
        headline = ("No antioxidant class is switched on in any of these polyploid comparisons, "
                    "the thioredoxin system included")
    elif len(up) == len(tested_f):
        headline = "The thioredoxin system is switched on in every polyploid comparison"
    else:
        headline = ("The thioredoxin system is switched on only in "
                    + ", ".join(sorted(LABELS.get(c, c).split("\n")[0] for c in up.comparison)))
    import textwrap
    ax.set_title("\n".join(textwrap.wrap(headline, width=11 * max(len(tags), 4))),
                 loc="left", fontsize=10, pad=12)
    big = tested_f.effect.abs().max()
    sens = (f"A star marks q < 0.1. Largest thioredoxin effect {big:+.2f}, against a rise of "
            f"{tested_f.detectable_rise.min():.2f}–{tested_f.detectable_rise.max():.2f} "
            f"these comparisons could have detected")
    sens += (" — so the row is flat, not merely unresolved."
             if big < tested_f.detectable_rise.min() else
             ", so the largest cell is within what this design cannot resolve.")
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, ticks=[-lim, 0, lim])
    cb.set_label("higher in the polyploid cells →\nlog2 change vs matched random genes",
                 fontsize=7)
    cb.ax.set_yticklabels([f"{-lim:.1f}", "0", f"{lim:+.1f}"], fontsize=7)
    cb.ax.tick_params(length=0)
    cb.outline.set_visible(False)
    # The "not tested" note goes with the other footnotes at the bottom: above the axes it
    # collides with a wrapped title.
    nt_note = f"n.t. = not tested, fewer than {MIN_MEASURABLE} measurable genes in that comparison."

    ax2 = axes[1]
    g = INDUCIBILITY[INDUCIBILITY.gene.isin(SETS[FOCAL] + ["Gclc", "GstD1"])]
    y = np.arange(len(g))
    ax2.barh(y + 0.19, g.log2FC_3h, height=0.34, color=ORANGE, label="3 h")
    ax2.barh(y - 0.19, g.log2FC_6h, height=0.34, color="#f9b48a", label="6 h")
    ax2.set_yticks(y, g.gene); ax2.invert_yaxis()
    ax2.axvline(0, color=INK, lw=1.0)
    ax2.set_xlabel("log2 change")
    ax2.set_title("but the same genes are inducible:\narsenite, diploid S2R+", loc="left", fontsize=9)
    ax2.legend(frameon=False, fontsize=7, loc="lower right")
    for sp in ("top", "right", "left"):
        ax2.spines[sp].set_visible(False)
    ax2.tick_params(length=0)
    ax2.grid(axis="x", color=RULE, lw=0.7); ax2.set_axisbelow(True)

    # Methods: thioredoxin_crosstissue.png
    # 1. Per-comparison fold changes exported from each route notebook, symbols normalised and
    #    aliased so that Trx2/Trx-2 and Prx2/Jafrac1 match across sources.
    # 2. Genes triaged per comparison into measurable, at ceiling, too sparse or not detected; a
    #    set with fewer than three measurable genes is marked n.t. rather than shown as a null.
    # 3. Left: set mean log2 change minus the median of 2,000 expression-decile-matched random
    #    sets of the same size, one cell per set per comparison, colour centred on no change.
    #    A star marks q < 0.1 after Benjamini-Hochberg within that comparison.
    # 4. Right: the same genes under arsenite in diploid S2R+ cells, taken from the authors' own
    #    DESeq2 output for GSE178464 and not recomputed here.
    fig.tight_layout()
    fig.text(0.01, -0.035, sens + " " + nt_note, fontsize=7, color=INK)
    fig.text(0.01, -0.075, "arsenite values: GSE178464, authors' DESeq2, not recomputed here",
             fontsize=6.5, color=META)
    out = os.path.join(GDIR, "thioredoxin_crosstissue.png")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.show()
    print("Saved", out)
    print("Also saved: thioredoxin_set_tests.csv, thioredoxin_triage.csv")
