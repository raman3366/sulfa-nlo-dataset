#!/usr/bin/env python3
"""For the five production 1064 nm tensors: the coefficient set printed as Kurtz-Perry (Cheng et al. SI Eq. 10) read
(i) with the cross term over all six orderings of distinct (a, b, c) (the builder's reading, = Cheng Eq. 11 for mm2) and
(ii) with three cyclic terms; (ii) is rotation-invariant and equals (11/12)<d_par^2> + (7/4)<d_perp^2> of the
Kleinman-symmetrised tensor. Range of (i) over 20,000 random rotations (frame dependence). numpy; seeded."""
import itertools, json, sys
import numpy as np
root = sys.argv[1]
F = {"SA_NO3": "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
     "SA_H2PO4": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
     "SA_ClO4": "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
     "KDP_a": "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
     "KDP_b": "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json"}
AX = {"x": 0, "y": 1, "z": 2}
def tens(chi):
    d = np.zeros((3, 3, 3))
    for k, v in chi.items():
        i, j, l = AX[k[0]], AX[k[1]], AX[k[2]]
        d[i, j, l] = d[i, l, j] = v[0] / 2
    return d
def ksym(d):
    return sum(np.transpose(d, p) for p in itertools.permutations(range(3))) / 6
def kp(d, six=True):
    D = ksym(d)
    s = 19 / 105 * sum(D[a, a, a] ** 2 for a in range(3))
    s += 13 / 105 * sum(D[a, a, a] * D[a, b, b] for a in range(3) for b in range(3) if a != b)
    s += 44 / 105 * sum(D[a, a, b] ** 2 for a in range(3) for b in range(3) if a != b)
    trip = list(itertools.permutations(range(3))) if six else [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    s += 13 / 105 * sum(D[a, a, b] * D[b, c, c] for a, b, c in trip)
    s += 5 / 7 * D[0, 1, 2] ** 2
    return s
def par_perp(D):  # Kleinman-symmetric D: closed forms
    t = np.einsum("ijj->i", D); n2 = float((D * D).sum()); t2 = float(t @ t)
    return (6 * n2 + 9 * t2) / 105, (4 * n2 - t2) / 105
rng = np.random.default_rng(11)
Qs = []
for _ in range(20000):
    q, r = np.linalg.qr(rng.normal(size=(3, 3))); Qs.append(q * np.sign(np.diag(r)))
out = {}
for s, f in F.items():
    d = tens(json.load(open(f"{root}/{f}"))["results"][0]["chi2"]["at"]["1064"]["chi_pm_V"])
    D = ksym(d)
    pa, pe = par_perp(D)
    six = kp(d, True); cyc = kp(d, False)
    vals = [kp(np.einsum("ia,jb,kc,abc->ijk", Q, Q, Q, D), True) for Q in Qs]
    out[s] = dict(six_calc_frame=six, cyclic=cyc, combo=11 / 12 * pa + 7 / 4 * pe, six_min_over_rot=min(vals),
                  six_max_over_rot=max(vals), par_D=pa, perp_D=pe)
for s in ("SA_NO3", "SA_H2PO4", "SA_ClO4"):
    for k in ("KDP_a", "KDP_b"):
        out[f"ratio_{s}_{k}"] = dict(six=out[s]["six_calc_frame"] / out[k]["six_calc_frame"],
                                     cyclic=out[s]["cyclic"] / out[k]["cyclic"])
print(json.dumps(out, indent=1))
