#@title Cell 1 - Settings and connect Google Drive
# Cross-tissue test: is the thioredoxin arm induced in ANY fly polyploid comparison?
#
# This notebook recomputes nothing from raw data. It reads the uniform per-comparison files that
# `export_cell.py` writes from each route notebook, and applies ONE gene set, ONE null and ONE
# statistic to all of them. The point is comparability: the earlier per-route numbers used
# different gene lists (three genes in the gut, up to twelve nominal in the ovary, a merged
# thioredoxin/peroxiredoxin class in the gland), so they cannot be put in a single figure as they
# stand.
import os, re, warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
try:
    from IPython.display import display
except ImportError:
    display = print

IN_DIR = "/content/drive/MyDrive/Colab Notebooks/crosstissue"  #@param {type:"string"}
N_RANDOM_SETS = 2000  #@param {type:"integer"}
MIN_MEASURABLE = 3    #@param {type:"integer"}
#@markdown A set with fewer than `MIN_MEASURABLE` measurable genes in a comparison is reported as
#@markdown **not tested** rather than as a null. That is the rule Chapter 1 asks of other people's
#@markdown screens and it is applied here to our own.
MIN_DETECT = 0.10     #@param {type:"number"}
CEILING_PCT = 95.0    #@param {type:"number"}
CEILING_FC = 0.30     #@param {type:"number"}
SEED = 1              #@param {type:"integer"}

IN_DIR = os.environ.get("ROUTE_H_DIR", IN_DIR)
GDIR = IN_DIR
rng = np.random.default_rng(SEED)


class StopHere(Exception):
    pass


if not os.environ.get("ROUTE_H_DIR"):
    try:
        from google.colab import drive
        drive.mount("/content/drive")
    except Exception as e:
        print("Drive not mounted:", e)

os.makedirs(IN_DIR, exist_ok=True)
# Outputs are written with a different prefix, but exclude them by name as well: a notebook that
# reads its own output back in as if it were data is the kind of error that produces a plausible
# extra row and no warning.
OUTPUT_NAMES = {"thioredoxin_triage.csv", "thioredoxin_set_tests.csv"}
files = sorted(f for f in os.listdir(IN_DIR)
               if re.match(r"crosstissue_.+\.csv$", f) and f not in OUTPUT_NAMES)
print(f"Looking in {IN_DIR}")
if not files:
    raise StopHere(
        f"No crosstissue_*.csv files in {IN_DIR}.\n\n"
        "Run `export_cell.py` at the end of each route notebook first, once per comparison, "
        "changing TAG each time. Suggested tags: gland, s2_cyca, s2_myb, follicle_rust, "
        "follicle_jevitt, germline, gut_ec_vs_ee, gut_ec_vs_isc, optic_lobe.")
print(f"Found {len(files)} comparison file(s):")
for f in files:
    print("   ", f)
