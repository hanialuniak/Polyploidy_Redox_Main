import glob, json, os
here = os.path.dirname(os.path.abspath(__file__))
cells = [{"cell_type": "markdown", "metadata": {}, "source": "# Cross-tissue: is the thioredoxin arm induced in any fly polyploid comparison?\n\nOne gene set, one null, one statistic applied to every comparison, so that the tissues can go in a single figure. This notebook reads the uniform files that `export_cell.py` writes from each route notebook; it recomputes nothing from raw data. Run `export_cell.py` once per comparison first, then **Runtime → Run all** here."}]
for p in sorted(glob.glob(os.path.join(here, "cells", "c*.py"))):
    cells.append({"cell_type": "code", "metadata": {"cellView": "form"}, "execution_count": None, "outputs": [], "source": open(p).read().rstrip("\n")})
for c in cells:
    s = c["source"].split("\n"); c["source"] = [x + "\n" for x in s[:-1]] + [s[-1]]
json.dump({"nbformat": 4, "nbformat_minor": 0, "cells": cells, "metadata": {"kernelspec": {"name": "python3", "display_name": "Python 3"}}},
          open(os.path.join(here, "CrossTissue_thioredoxin.ipynb"), "w"), indent=1)
print("built", len(cells) - 1, "code cells")
