import json, os, sys, time, matplotlib
matplotlib.use("Agg")
os.environ["ROUTE_H_DIR"] = sys.argv[1]
nb = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                 "CrossTissue_thioredoxin.ipynb")))
ns = {}
for i, c in enumerate([c for c in nb["cells"] if c["cell_type"] == "code"]):
    t = time.time()
    exec("".join(c["source"]), ns)
    print(f"--- cell {i+1} ok {time.time()-t:.0f}s", flush=True)
