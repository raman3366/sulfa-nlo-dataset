import importlib.util, json, math, sys
import numpy as np
IN, OUT = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], IN, OUT + ".base.json"]
sp = importlib.util.spec_from_file_location("vr", "/data/runs/item36_c/verify_numbers/vn_recompute.py")
vr = importlib.util.module_from_spec(sp); sp.loader.exec_module(vr)
X = {}
P = vr.P
for nm, stem in (("M300", "optic_hse_minus300meV"), ("P300", "optic_hse_plus300meV")):
    vr.runs[nm] = vr.run(P, stem)
def summ(r):
    o = {}
    for key, e0 in (("1064", vr.E1064), ("1550", vr.E1550), ("static", None)):
        d = vr.dvals(r, e0)
        o["maxabs_" + key] = max(abs(v) for v in d.values())
        o["d_" + key] = {k: v for k, v in d.items()}
        o["powder_" + key] = vr.ot.powder(vr.dtensor(d, "re"))[0]
    for key, e0 in (("532", vr.E532), ("546", vr.E546), ("1064", vr.E1064), ("1550", vr.E1550), ("static", None)):
        n, V = vr.principal(vr.eps_at(r, e0))
        o["n_" + key] = n; o["dn_" + key] = n[2] - n[0]
    o["scissor"] = r["scissor"]
    return o
S = {k: summ(vr.runs[k]) for k in ("O1", "O2", "O3", "PROD", "PROD462", "M300", "P300")}
pct = lambda a, b: (a / b - 1) * 100
# scissor sensitivity (production): minus300 -> +, plus300 -> -
for q in ("maxabs_1064", "maxabs_1550", "maxabs_static", "dn_532", "dn_546", "dn_1064", "dn_1550", "dn_static", "powder_1064"):
    X[f"sciss_{q}"] = [pct(S["M300"][q], S["PROD"][q]), pct(S["P300"][q], S["PROD"][q])]
X["sciss_scissors"] = [S["M300"]["scissor"], S["P300"]["scissor"]]
# nbs462 delta_geom of dn and max|d|
for key in ("532", "546", "1064", "1550", "static"):
    X[f"nbs462_dgeom_dn_{key}"] = pct(S["O3"]["dn_" + key], S["PROD462"]["dn_" + key])
    X[f"n_dgeom_{key}_O1"] = [pct(a, b) for a, b in zip(S["O1"]["n_" + key], S["PROD"]["n_" + key])]
    X[f"n_dgeom_{key}_O2"] = [pct(a, b) for a, b in zip(S["O2"]["n_" + key], S["PROD"]["n_" + key])]
# 462 -> 924 component changes (O3 -> O1)
for key in ("1064", "1550", "static"):
    d9, d4 = S["O1"]["d_" + key], S["O3"]["d_" + key]
    m9, m4 = S["O1"]["maxabs_" + key], S["O3"]["maxabs_" + key]
    ch = {k: abs(d9[k].real - d4[k].real) for k in d9}
    X[f"comp_change_{key}_of_max924"] = sorted(((k, v / m9 * 100) for k, v in ch.items()), key=lambda t: -t[1])[:4]
    X[f"comp_change_{key}_of_max462"] = sorted(((k, v / m4 * 100) for k, v in ch.items()), key=lambda t: -t[1])[:4]
    X[f"comp_change_{key}_relative_own"] = sorted(((k, abs(d9[k].real / d4[k].real - 1) * 100) for k in d9), key=lambda t: -t[1])[:4]
    X[f"sign_changes_{key}"] = [k for k in d9 if np.sign(d9[k].real) != np.sign(d4[k].real)]
    X[f"maxabs_{key}_O3_O1"] = [m4, m9]
X["dn1064_462_924"] = [S["O3"]["dn_1064"], S["O1"]["dn_1064"], (S["O1"]["dn_1064"] - S["O3"]["dn_1064"]) / S["O1"]["dn_1064"] * 100,
                       pct(S["O1"]["dn_1064"], S["O3"]["dn_1064"])]
# PM own-IPA-axes variant and axis angles
if len(sys.argv) > 0:
    pass
json.dump(X, open(OUT, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
for k, v in X.items():
    print(k, v)
