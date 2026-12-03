import importlib.util, json, math, sys
import numpy as np
IN, BASE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
REPO = IN + "/root/workspace/R012_sulfa-nlo"
def load_mod(name, path):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
spm = load_mod("spm", REPO + "/validation/optic1083/s18/san_phase_matched.py")
R = json.load(open(BASE))
inv = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
def dt(dd, p):
    T = np.zeros((3, 3, 3))
    for k, v in dd.items():
        i = int(k[1]) - 1; j, l = inv[int(k[2])]; T[i, j, l] = T[i, l, j] = v[p]
    return T
def crys(X, e1, e2):
    return spm.crystal("x", e1, e2, dt(X["d_1064"], 0), dt(X["d_1064"], 1))
def evalc(cr):
    fib = spm.fib_integrals(cr, 2000000, 100000, use_E=True)
    fibD = spm.fib_integrals(cr, 500000, 100000, use_E=False)
    mer = spm.meridian(cr, nphi=2880, use_E=True)
    return spm.summary(cr, fib, mer, fibD)
J = json.load(open(REPO + "/results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json"))
c = [c for c in J["cases"] if abs(float(c["scissor_Ha"]) - 0.0597507) < 5e-8][0]
M = np.array(c["dfpt"]["eps_matrix"], float); M = 0.5 * (M + M.T); M[np.abs(M) < 1e-12] = 0.0
PR, ka = R["runs"]["PROD"], R["runs"]["KDP_a"]
E0p = np.array(PR["lin"]["static"]["eps"])
_, Ulf = np.linalg.eigh(M)
_, Uip = np.linalg.eigh(E0p)
ang = lambda u, v: math.degrees(math.acos(min(1.0, abs(float(np.dot(u, v))))))
out = {}
out["prod_ipa_vs_lf_axes_deg"] = [ang(Uip[:, k], Ulf[:, k]) for k in range(3)]
# production factors, 'ipa' mode
a0 = np.diag(Uip.T @ E0p @ Uip); lv = np.diag(Uip.T @ M @ Uip)
r = lv / a0; s = lv - a0
out["r_ipa"] = r.tolist(); out["s_ipa"] = s.tolist()
# KDP_a LF (dfpt mode; KDP axes coincide)
JK = json.load(open(REPO + "/results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json"))
ck = [c for c in JK["cases"] if abs(float(c["scissor_Ha"]) - 0.0665493) < 5e-8][0]
MK = np.array(ck["dfpt"]["eps_matrix"], float); MK = 0.5 * (MK + MK.T); MK[np.abs(MK) < 1e-12] = 0.0
_, UK = np.linalg.eigh(MK)
E0k = np.array(ka["lin"]["static"]["eps"])
offd = lambda A: A - np.diag(np.diag(A))
def lf_dfpt(ew, E0, U, Lm, form):
    A = U.T @ ew @ U; A0 = U.T @ E0 @ U; L = U.T @ Lm @ U
    At = A - offd(A0) + offd(L)
    if form == "mul":
        rr = np.diag(L) / np.diag(A0); B = np.sqrt(np.outer(rr, rr)) * At
    else:
        B = At - np.diag(np.diag(A0) - np.diag(L))
    E = U @ B @ U.T; return 0.5 * (E + E.T)
for X, nm in ((R["runs"]["O1"], "O1"), (PR, "PROD")):
    E0o = np.array(X["lin"]["static"]["eps"])
    _, Uo = np.linalg.eigh(E0o)
    out[f"{nm}_own_ipa_vs_prod_lf_axes_deg"] = [ang(Uo[:, k], Ulf[:, k]) for k in range(3)]
    out[f"{nm}_own_ipa_vs_prod_ipa_axes_deg"] = [ang(Uo[:, k], Uip[:, k]) for k in range(3)]
    for form in ("mul", "add"):
        res = []
        for lam in ("1064", "532"):
            A = Uo.T @ np.array(X["lin"][lam]["eps"]) @ Uo
            B = np.sqrt(np.outer(r, r)) * A if form == "mul" else A + np.diag(s)
            E = Uo @ B @ Uo.T; res.append(0.5 * (E + E.T))
        Sx = evalc(crys(X, res[0], res[1]))
        Sk = evalc(crys(ka, lf_dfpt(np.array(ka["lin"]["1064"]["eps"]), E0k, UK, MK, form),
                         lf_dfpt(np.array(ka["lin"]["532"]["eps"]), E0k, UK, MK, form)))
        out[f"{nm}_LF{form}_ipaaxes_ratio"] = spm.ratio(Sx, Sk)["total"]
        print(nm, form, out[f"{nm}_LF{form}_ipaaxes_ratio"], flush=True)
json.dump(out, open(OUT, "w"), indent=1)
print(json.dumps(out, indent=1))
