#@title Cell 2 - Load the comparisons and check what each one can support
# Gene symbols differ between the sources: the gut tables use Trx2, Trxr1, Prx2 where the ovary
# tables use Trx-2, Trxr-1, Jafrac1. Matching on the raw string would silently drop genes and
# every dropped gene makes a set look flatter, so symbols are normalised and aliased here.
ALIASES = {
    "prx2": "Jafrac1", "jafrac1": "Jafrac1", "prx2540_1": "Prx2540-1", "prx2540_2": "Prx2540-2",
    "trx2": "Trx-2", "trx_2": "Trx-2", "trxr1": "Trxr-1", "trxr_1": "Trxr-1",
    "trxr2": "Trxr-2", "trxr_2": "Trxr-2", "txl": "Txl", "dhd": "dhd", "trxt": "TrxT",
    "prx3": "Prx3", "prx5": "Prx5", "jafrac2": "Jafrac2", "cat": "Cat", "catalase": "Cat",
    "sod1": "Sod1", "sod2": "Sod2", "sod3": "Sod3", "gclc": "Gclc", "gclm": "Gclm",
    "zw": "Zw", "pgd": "Pgd", "men": "Men", "idh": "Idh", "ero1l": "Ero1L", "gstd1": "GstD1",
    "cnc": "cnc", "polo": "polo", "aurb": "aurB", "pav": "pav", "incenp": "Incenp",
    "cycb": "CycB", "stg": "stg", "geminin": "geminin", "dup": "dup", "cdc6": "Cdc6",
    "orc1": "Orc1", "mcm5": "Mcm5", "rrp1": "Rrp1",
}


def norm(sym):
    k = re.sub(r"[^a-z0-9]+", "_", str(sym).lower()).strip("_")
    return ALIASES.get(k, str(sym))


comps, warn = {}, []
for f in files:
    tag = re.sub(r"^crosstissue_|\.csv$", "", f)
    d = pd.read_csv(os.path.join(IN_DIR, f))
    missing = [c for c in ("gene", "log2FC") if c not in d.columns]
    if missing:
        warn.append(f"{f}: missing column(s) {missing} - skipped")
        continue
    d["gene_std"] = [norm(g) for g in d.gene]
    d = d.dropna(subset=["log2FC"]).drop_duplicates("gene_std", keep="first").set_index("gene_std")
    for c in ("expr_level", "detect_a", "detect_b"):
        if c not in d.columns:
            d[c] = np.nan
    comps[tag] = d

if warn:
    print("\n".join(warn))
if len(comps) < 2:
    raise StopHere(f"Only {len(comps)} usable comparison(s). The whole point is the comparison "
                   "across tissues, so export at least two before running this.")

cov = pd.DataFrame([{
    "comparison": t,
    "genes": len(d),
    "has_expression": bool(d.expr_level.notna().any()),
    "has_detection": bool(d.detect_a.notna().any()),
    "null": "expression-matched" if d.expr_level.notna().any() else "UNMATCHED (weaker)",
    "note": (d["note"].dropna().iloc[0] if "note" in d.columns and d["note"].notna().any() else ""),
} for t, d in comps.items()])
print("\n=== what each comparison can support ===")
display(cov)

if not cov.has_expression.all():
    print("\n*** Some comparisons have no expression level, so their null is a random draw from all")
    print("    genes rather than from genes of matched expression. Those rows are flagged in every")
    print("    table below and should not be read as equivalent to the matched ones. ***")
if not cov.has_detection.all():
    print("\nComparisons without detection fractions (bulk data) cannot be triaged for sparsity;")
    print("they are triaged on expression rank alone, which is the best available there.")
