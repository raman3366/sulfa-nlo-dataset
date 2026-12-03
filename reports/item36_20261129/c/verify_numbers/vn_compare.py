import csv, json, sys
R = json.load(open(sys.argv[1])); D = R["derived"]
rows = list(csv.DictReader(open(sys.argv[2], newline="")))
O = ["d11","d12","d13","d15","d24","d26","d31","d32","d33","d35"]
K = {"1064nm": "1064", "1550nm": "1550", "lowest_omega": "static"}
def nb(key):  # production convention: (X924 - X462)/X924
    a = D[f"maxabs_{key}_O1"][0]; b = D[f"maxabs_{key}_O3"][0]
    return (a - b) / a * 100
M = {}
g = D["gaps"]
M["E_gap_Gamma_PBE_NC_optB88geom_ar1083"] = [g["pbe"]]
M["E_gap_Gamma_HSE06_NC_optB88geom_ar1083"] = [g["hse"]]
M["Delta_HSE_NC_optB88geom_ar1083"] = [g["delta_hse"]]
M["delta_NC_optB88geom_ar1083"] = [0.0 if abs(g["delta_nc_raw"]) < 0.0005 else g["delta_nc_raw"]]
M["scissor_NC_optB88geom_ar1083"] = [g["delta_hse"]]
for lab, key in K.items():
    M[f"Re_d_{lab}_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_optB88geom_ar1083"] = [D[f"Re_d_{key}"][k] for k in O]
    M[f"max_abs_d_{lab}_optB88geom_ar1083"] = [D[f"maxabs_{key}_O1"][0]]
    for o in ("O1", "O2"):
        M[f"Re_d_{lab}_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_delta_geom_{o}_optB88geom_ar1083"] = [D[f"dgeom_Re_d_{key}_{o}"][k] for k in O]
        M[f"max_abs_d_{lab}_delta_geom_{o}_optB88geom_ar1083"] = [D[f"dgeom_maxabs_{key}_{o}"]]
    M[f"nband_sum_scan_rel_change_max_abs_d_{lab}_optB88geom_ar1083"] = [nb(key)]
M["Kleinman_spread_lowest_omega_optB88geom_ar1083"] = [D["kleinman_max_O1"]]
for o in ("O1", "O2"):
    M[f"Kleinman_spread_lowest_omega_delta_geom_{o}_optB88geom_ar1083"] = [D[f"dgeom_kleinman_{o}"]]
for lab, key in (("532nm","532"),("546nm","546"),("1064nm","1064"),("1550nm","1550"),("static_IPA","static")):
    M[f"Delta_n_{lab}_optB88geom_ar1083"] = [D[f"dn_{key}_O1"]]
    for o in ("O1","O2"):
        M[f"Delta_n_{lab}_delta_geom_{o}_optB88geom_ar1083"] = [D[f"dgeom_dn_{key}_{o}"]]
M["Delta_n_546nm_apparent_principal_cuts_optB88geom_ar1083"] = D["cuts546_O1"]
for o in ("O1","O2"):
    M[f"Delta_n_546nm_apparent_span_lower_upper_delta_geom_{o}_optB88geom_ar1083"] = D[f"dgeom_span546_{o}"]
M["powder_SHG_x_KDP_1064nm_optB88geom_ar1083"] = [D["powder_KDPa_1064_O1"]]
M["powder_SHG_x_KDP_b_1064nm_optB88geom_ar1083"] = [D["powder_KDPb_1064_O1"]]
for o in ("O1","O2"):
    M[f"powder_SHG_x_KDP_1064nm_delta_geom_{o}_optB88geom_ar1083"] = [D[f"dgeom_powder_1064_{o}"]]
    M[f"powder_SHG_x_KDP_b_1064nm_delta_geom_{o}_optB88geom_ar1083"] = [D[f"dgeom_powder_1064_{o}"]]
pm = R.get("pm_dgeom")
if pm:
    for tag, lab in (("_IPA","IPA"),("_LFmul","LF_static_mul"),("_LFadd","LF_static_add")):
        M[f"powder_SHG_PM_x_KDP_a_1064nm_{lab}_optB88geom_ar1083"] = [pm[tag]["O1"]]
        for o in ("O1","O2"):
            M[f"powder_SHG_PM_x_KDP_a_1064nm_{lab}_delta_geom_{o}_optB88geom_ar1083"] = [pm[tag][f"d{o}"]]
nbad = 0
for i, r in enumerate(rows):
    q = r["quantity"]; vals = r["value"].split("/")
    if q not in M:
        print(f"row {i+2} {q}: NOT RECOMPUTED"); continue
    mine = M[q]
    out = []
    ok = len(mine) == len(vals)
    for v, m in zip(vals, mine):
        dec = len(v.split(".")[1]) if "." in v else 0
        mm = f"{m:+.{dec}f}" if v.startswith("+") else f"{m:.{dec}f}"
        if mm in ("-0", "+0", "-0.0", "+0.0"): mm = mm[1:]
        good = (mm == v) or (mm.lstrip("+") == v.lstrip("+"))
        ok &= good
        out.append(f"{v}{'' if good else '!='+mm}({m:.7g})")
    nbad += not ok
    print(f"row {i+2} {'OK ' if ok else 'BAD'} {q}: " + " ".join(out))
print("mismatching rows:", nbad)
