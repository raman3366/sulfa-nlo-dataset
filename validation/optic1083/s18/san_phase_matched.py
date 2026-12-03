#!/usr/bin/env python3
"""Phase-matched (PM) powder SHG comparison SA_NO3 vs KDP at 1064 nm, from existing optic outputs only
(INFORMATION ONLY: the plan's acceptance criterion stays the non-phase-matched <d_par^2> powder ratio of
PLAN.md 6.6, validation/optic1083/s18/san_powder_benchmark.py).

Measured: SAN 2.5 x KDP (Zhang et al., Chem. Sci. 2026, 17, 9930, doi:10.1039/d5sc09306f, Fig. 5c: modified
Kurtz-Perry, 1064 nm, 150-200 um, intensity rising with particle size = phase-matchable).

Inputs (no new compute): Re eps(1064 nm), Re eps(532 nm) and d(-2w;w,w) at 1064 nm (Voigt d_il = chi_ijk/2, pm/V,
(R+AR)/2 route) from the optic_analysis.py JSONs, each in its own calculation frame (SA_NO3: x || a, y || b,
z = x cross y, Cc, point group m; KDP_a: Fdd2 frame, x || a_o, y || b_o, z || c), plus the KDP Zernike (1964)
Sellmeier (as stored in reference/plan_research_2026-10-28/plan_literature_result.json) for the experimental
cross-check.

Method
------
1. Eigenmodes: for every propagation direction s the two eigenmodes follow from the impermeability eta = eps^-1
   projected on the plane normal to s: eigenvalues 1/n^2, eigenvectors = D directions; E || eta D. n_f < n_s
   (fast, slow). Done separately at w (1064 nm) and 2w (532 nm), so axis dispersion of the monoclinic crystal is
   included. Full biaxial treatment, no uniaxial approximation.
2. Phase matching (normal dispersion): type I  (s + s -> f): f_I(s)  = n_f(2w) - n_s(w)            = 0
                                       type II (s + f -> f): f_II(s) = n_f(2w) - [n_s(w) + n_f(w)]/2 = 0
   (Delta k = (4 pi / lambda_1) f for both.) The four other mode combinations are checked for sign changes too.
3. d_eff along the PM locus from the full d tensor: d_I = e_f(2w) . d : e_s(w) e_s(w);
   d_II = e_f(2w) . d : e_s(w) e_f(w); e = unit E-field vectors (walk-off included; Roberts, IEEE JQE 28, 2057
   (1992) convention); D-vector values reported for comparison.
4. Powder intensity in the large-particle PM limit (r >> l_pm): Kurtz & Perry, J. Appl. Phys. 39, 3798 (1968),
   doi:10.1063/1.1656857: for phase-matchable powders the SH signal saturates, independent of r, at a value
   proportional to d_PM^2 times a phase-matching length l_pm ~ lambda / (Delta n sin 2 theta_pm) (the fraction of
   particles inside the angular acceptance). Revised form used here: Aramburu, Ortega, Folcia & Etxebarria,
   Appl. Phys. B 116, 211 (2014), doi:10.1007/s00340-013-5678-9 (as reproduced in Sun, Wang & Yao, Molecules 28,
   1116 (2023), doi:10.3390/molecules28031116, Table 3, eqs. 5-9): I_2w ~ (1/2) T_2 T_1^2 I_0^2 g(r),
   g(r) = 8 pi^2/(eps0 c lambda_1) * PolFact * nFact * d_eff^2 * r, PolFact = 3/8 (type I), 1/2 (type II)
   (average over the random angle between the input polarization and the particle's eigenmodes), nFact for a
   negative uniaxial crystal, type I = (1/2) n2o^2 n2e^2 / [cos(theta_c) n1o^6 (n2o^2 - n2e^2)] (biaxial: not
   derived there). nFact = (1/2) x [acceptance per unit solid angle, prop. to 1/|d Delta n/d theta| x sin theta]
   x [plane-wave efficiency 1/(n1 n2 n3)]. The general biaxial form of the same quantity, used here, is the
   orientation average over the PM locus (coarea formula):
       J_t = (1/4 pi) Int_sphere  d_eff,t(s)^2 / (n1 n2 n3) * delta(f_t(s)) dOmega
           = (1/4 pi) Loop_{f_t = 0} d_eff,t^2 / (n1 n2 n3 |grad_s f_t|) dl
       S_PM = 3/8 J_I + 1/2 J_II ;  ratio = S_PM(SA_NO3) / S_PM(KDP)
   For a uniaxial crystal J_I = 2 nFact_I <d_eff^2>_phi (self-test below), so the ratio equals the Aramburu
   ratio. Same lambda, particle size, packing, pulse energy for sample and reference -> those factors cancel.
   Factors included: d_eff^2 along the full locus; angular acceptance 1/|grad f| (the K-P 1/(Delta n sin 2 theta)
   factor, generalized) with the uniform-solid-angle orientation weight; 1/(n1 n2 n3); PolFact. Not included in
   the main ratio: Fresnel transmission T_1^2 T_2 (reported separately, normal incidence, dry powder in air),
   index-dependent scattering (Aramburu's mean free path l ~ 2r/3f is index-free), absorption (both
   transparent at 1064/532 nm), non-PM contributions (decay as l_c^2/r in the large-particle limit).
   Variant "KP68": classic uniform-in-theta form d_PM^2 / (Delta n^2w sin 2 theta_pm), type I, quasi-uniaxial
   (Delta n^2w = (n_Y + n_Z)/2 - n_X at 532 nm, theta_pm = mean locus angle from the X principal axis),
   d_PM^2 = mean over phi of d_eff^2 on the locus.
5. Numerics: (a) Fibonacci sphere (N points) + cubic fit of the cumulative sum of the weights in |f| < delta
   (derivative at f = 0 = delta-function integral); check at delta/2. (b) Independent meridian integration:
   polar axis = X principal axis (lowest n at 1064 nm), phi grid, theta roots by bisection,
   J = (1/4 pi) sum dphi sin(theta) g / |df/dtheta|. Self-test: KDP Zernike n with d14 = d36 = 1 against the
   uniaxial closed forms (type I: d_eff = sin(theta) sin(2 phi); type II: d_eff = sin(2 theta) cos(2 phi), D vectors).

KDP references (all four are reported):
  KDP_a_Fdd2      : as computed (Fdd2, mm2: biaxial n, full d incl. the ordering components d31_t, d15_t, d33_t);
                    same protocol, the like-with-like reference.
  KDP_a_42m       : KDP_a projected on the room-temperature -42m symmetry of the measured reference: tetragonal
                    frame, eps_o = (eps_xx + eps_yy)/2, eps_e = eps_zz, d36_t, d14_t = d25_t only.
  KDP_a_42m_nexp  : the -42m-projected computed d with the Zernike experimental n.
  KDP_exp         : d36 = d14 = 0.39 pm/V (Shoji et al. JOSA B 14, 2268 (1997); Kleinman) with Zernike n.
SA_NO3 sensitivity: anisotropy of eps scaled by k (eps' = tr(eps)/3 + k (eps - tr(eps)/3), at w and 2w), k = 0.8,
0.6 (k = 0.6 gives n_max - n_min ~ 0.11, the measured apparent value at 546 nm).

usage (msi py env, repo root as cwd):
  python -I validation/optic1083/s18/san_phase_matched.py --san SA_NO3_ANALYSIS.json --kdp KDP_a_ANALYSIS.json \
      [--nonpm validation/optic1083/s18/san_powder_benchmark.json] --out-json J --out-txt T [--nfib 2000000]
"""
import argparse
import hashlib
import json
import math
import os
import platform
import sys
import time

import numpy as np

MEASURED = 2.5          # x KDP, Chem. Sci. 2026 Fig. 5c (150-200 um, 1064 nm, phase-matchable)
FACTOR = 2.0            # HANDOVER Stage 3 "within a factor of 2" (used here for information only)
KDP_D36_EXP = 0.39      # pm/V at 1064 nm, Shoji 1997 Table 10
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
POLFACT = {"I": 3.0 / 8.0, "II": 0.5}
COMBOS = {  # name: (SH mode, fundamental modes)  f = n_SH(2w) - (n_a(w) + n_b(w))/2
    "I (s+s->f)": ("f", "s", "s"), "II (s+f->f)": ("f", "s", "f"), "f+f->f": ("f", "f", "f"),
    "s+s->s": ("s", "s", "s"), "s+f->s": ("s", "s", "f"), "f+f->s": ("s", "f", "f")}
ZERNIKE_SRC = ("Zernike, JOSA 54, 1215 (1964) Sellmeier as stored in refractiveindex.info KH2PO4 Zernike-o/e.yml "
               "(reference/plan_research_2026-10-28/plan_literature_result.json)")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def zernike(lam_um):
    l2 = lam_um ** 2
    no2 = 2.259276 + 0.01008956 / (l2 - 0.0129426) + 13.00522 * l2 / (l2 - 400.0)
    ne2 = 2.132668 + 0.008637494 / (l2 - 0.0122810) + 3.2279924 * l2 / (l2 - 400.0)
    return math.sqrt(no2), math.sqrt(ne2)


def d_from_voigt(dv):
    d = np.zeros((3, 3, 3))
    for k, val in dv.items():
        i = int(k[1]) - 1
        j, l = VOIGT[int(k[2])]
        d[i, j, l] = d[i, l, j] = val
    return d


def eps_matrix(re):
    return np.array([[re["xx"], re["xy"], re["xz"]], [re["xy"], re["yy"], re["yz"]],
                     [re["xz"], re["yz"], re["zz"]]], float)


def crystal(label, eps1, eps2, d_re, d_im=None, frame="", note=""):
    w, v = np.linalg.eigh(eps1)
    X, Y = v[:, 0], v[:, 1]
    Z = np.cross(X, Y)
    n1 = np.sqrt(w)
    n2 = np.sqrt(np.linalg.eigvalsh(eps2))
    # optic-axis half angle V_X (from X) at 1064 nm, biaxial: tan V_Z = (n_Z/n_X) sqrt((n_Y^2-n_X^2)/(n_Z^2-n_Y^2))
    if n1[2] - n1[1] > 1e-9:
        VZ = math.degrees(math.atan((n1[2] / n1[0]) * math.sqrt((n1[1] ** 2 - n1[0] ** 2) / (n1[2] ** 2 - n1[1] ** 2))))
        two_VX = 2 * (90.0 - VZ)
    else:
        two_VX = 0.0
    return dict(label=label, eps1=eps1, eps2=eps2, eta1=np.linalg.inv(eps1), eta2=np.linalg.inv(eps2),
                d=d_re, d_im=d_im if d_im is not None else np.zeros((3, 3, 3)), frame=frame, note=note,
                X=X, Y=Y, Z=Z, n1=n1, n2=n2, two_VX_deg=two_VX)


def modes(eta, s, use_E=True):
    """Eigenmodes for unit propagation directions s (N,3): n_f <= n_s and unit E (or D) vectors."""
    a = np.zeros_like(s)
    small = np.abs(s[:, 2]) < 0.9
    a[small, 2] = 1.0
    a[~small, 0] = 1.0
    u = np.cross(s, a)
    u /= np.linalg.norm(u, axis=1)[:, None]
    v = np.cross(s, u)
    eu, ev = u @ eta, v @ eta
    m11 = np.einsum("ij,ij->i", u, eu)
    m12 = np.einsum("ij,ij->i", u, ev)
    m22 = np.einsum("ij,ij->i", v, ev)
    h = 0.5 * (m11 + m22)
    r = np.sqrt(0.25 * (m11 - m22) ** 2 + m12 ** 2)
    nf = 1.0 / np.sqrt(h + r)
    ns = 1.0 / np.sqrt(h - r)
    psi = 0.5 * np.arctan2(2.0 * m12, m11 - m22)
    c, sn = np.cos(psi)[:, None], np.sin(psi)[:, None]
    Df = c * u + sn * v          # eigenvector of the larger eigenvalue 1/n^2: fast wave
    Ds = -sn * u + c * v
    if use_E:
        Ef, Es = Df @ eta, Ds @ eta
        Ef /= np.linalg.norm(Ef, axis=1)[:, None]
        Es /= np.linalg.norm(Es, axis=1)[:, None]
        return nf, ns, Ef, Es
    return nf, ns, Df, Ds


def contract(d, e3, e1, e2):
    t = np.einsum("ijk,nj,nk->ni", d, e1, e2)
    return np.einsum("ni,ni->n", t, e3)


def evaluate(cr, s, use_E=True):
    nf1, ns1, ef1, es1 = modes(cr["eta1"], s, use_E)
    nf2, ns2, ef2, es2 = modes(cr["eta2"], s, use_E)
    n1 = {"f": nf1, "s": ns1}
    n2 = {"f": nf2, "s": ns2}
    out = {"combos": {k: n2[a] - 0.5 * (n1[b] + n1[c]) for k, (a, b, c) in COMBOS.items()}}
    dI = contract(cr["d"], ef2, es1, es1)
    dII = contract(cr["d"], ef2, es1, ef1)
    dIi = contract(cr["d_im"], ef2, es1, es1)
    dIIi = contract(cr["d_im"], ef2, es1, ef1)
    out["I"] = dict(f=nf2 - ns1, d=dI, d_im=dIi, inv_nnn=1.0 / (ns1 * ns1 * nf2))
    out["II"] = dict(f=nf2 - 0.5 * (ns1 + nf1), d=dII, d_im=dIIi, inv_nnn=1.0 / (ns1 * nf1 * nf2))
    return out


def fibonacci(n, start, stop):
    i = np.arange(start, stop, dtype=float) + 0.5
    z = 1.0 - 2.0 * i / n
    rho = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = i * math.pi * (3.0 - math.sqrt(5.0))
    return np.stack([rho * np.cos(phi), rho * np.sin(phi), z], axis=1)


def weights_of(t):
    """weights integrated against delta(f): acceptance, d^2, d^2/nnn (J), |d|^2/nnn with Im (Jc)"""
    d2 = t["d"] ** 2
    return {"A": np.ones_like(d2), "D": d2, "J": d2 * t["inv_nnn"],
            "Jc": (d2 + t["d_im"] ** 2) * t["inv_nnn"]}


def fib_integrals(cr, nfib, chunk, use_E=True, frac=0.04):
    """Delta-function integrals (1/4pi) Int w delta(f) dOmega over a Fibonacci sphere; cubic fit of the cumulative
    weight sum over |f| < delta (delta = frac x f-range) and over delta/2 as a check."""
    pre = evaluate(cr, fibonacci(20000, 0, 20000), use_E)
    rng = {k: (float(v.min()), float(v.max())) for k, v in pre["combos"].items()}
    delta = {t: frac * (pre[t]["f"].max() - pre[t]["f"].min()) for t in ("I", "II")}
    keep = {t: {"f": [], "A": [], "D": [], "J": [], "Jc": []} for t in ("I", "II")}
    for start in range(0, nfib, chunk):
        stop = min(nfib, start + chunk)
        ev = evaluate(cr, fibonacci(nfib, start, stop), use_E)
        for k, v in ev["combos"].items():
            rng[k] = (min(rng[k][0], float(v.min())), max(rng[k][1], float(v.max())))
        for t in ("I", "II"):
            m = np.abs(ev[t]["f"]) < delta[t]
            if m.any():
                keep[t]["f"].append(ev[t]["f"][m])
                for k, w in weights_of({kk: vv[m] for kk, vv in ev[t].items()}).items():
                    keep[t][k].append(w)
    res = {"combos_f_range": {k: dict(min=v[0], max=v[1], sign_change=bool(v[0] < 0.0 < v[1]))
                              for k, v in rng.items()}}
    for t in ("I", "II"):
        r = dict(delta=delta[t], pm=rng[[k for k in COMBOS if k.startswith(t + " ")][0]][0] < 0.0 <
                 rng[[k for k in COMBOS if k.startswith(t + " ")][0]][1])
        if not keep[t]["f"]:
            r.update(n_band=0, A=0.0, D=0.0, J=0.0, Jc=0.0, check_half_delta={})
            res[t] = r
            continue
        f = np.concatenate(keep[t]["f"])
        order = np.argsort(f)
        f = f[order]
        W = {k: np.concatenate(keep[t][k])[order] for k in ("A", "D", "J", "Jc")}
        for lab, dl in (("main", delta[t]), ("half", 0.5 * delta[t])):
            m = np.abs(f) < dl
            vals = {}
            for k, w in W.items():
                H = np.cumsum(w[m]) / nfib
                coef = np.polyfit(f[m] / dl, H, 3)
                vals[k] = float(coef[-2] / dl)
            if lab == "main":
                r.update(n_band=int(m.sum()), **vals)
            else:
                r["check_half_delta"] = dict(n_band=int(m.sum()), **vals)
        res[t] = r
    return res


def s_of(cr, th, ph):
    return (np.cos(th)[:, None] * cr["X"][None, :] + (np.sin(th) * np.cos(ph))[:, None] * cr["Y"][None, :]
            + (np.sin(th) * np.sin(ph))[:, None] * cr["Z"][None, :])


def meridian(cr, nphi=1440, nth=1801, batch=40, use_E=True, iters=48, h=1e-6):
    """Meridian (coarea) integration around the X principal axis; returns J estimates and the root list."""
    th = np.linspace(0.0, math.pi, nth)
    phis = np.arange(nphi) * 2.0 * math.pi / nphi
    roots = {"I": [], "II": []}
    for b0 in range(0, nphi, batch):
        ph = phis[b0:b0 + batch]
        TH, PH = np.meshgrid(th, ph)
        ev = evaluate(cr, s_of(cr, TH.ravel(), PH.ravel()), use_E)
        for t in ("I", "II"):
            F = ev[t]["f"].reshape(TH.shape)
            ii, kk = np.nonzero(np.sign(F[:, :-1]) * np.sign(F[:, 1:]) < 0)
            if ii.size == 0:
                continue
            lo, hi = th[kk].copy(), th[kk + 1].copy()
            p = ph[ii]
            flo = F[ii, kk]
            for _ in range(iters):
                mid = 0.5 * (lo + hi)
                fm = evaluate(cr, s_of(cr, mid, p), use_E)[t]["f"]
                same = np.sign(fm) == np.sign(flo)
                lo = np.where(same, mid, lo)
                flo = np.where(same, fm, flo)
                hi = np.where(same, hi, mid)
            r = 0.5 * (lo + hi)
            e0 = evaluate(cr, s_of(cr, r, p), use_E)[t]
            fp = evaluate(cr, s_of(cr, r + h, p), use_E)[t]["f"]
            fmn = evaluate(cr, s_of(cr, r - h, p), use_E)[t]["f"]
            dfdth = (fp - fmn) / (2 * h)
            roots[t].append(np.stack([p, r, dfdth, e0["d"], e0["d_im"], e0["inv_nnn"]], axis=1))
    dphi = 2.0 * math.pi / nphi
    out = {}
    for t in ("I", "II"):
        if not roots[t]:
            out[t] = dict(n_roots=0, J=0.0, A=0.0, D=0.0, Jc=0.0, KP68=None, table=[], max_abs_d=None)
            continue
        R = np.concatenate(roots[t])
        p, r, g, dd, di, inn = R.T
        jac = np.sin(r) / np.abs(g)
        A = float(np.sum(jac) * dphi / (4 * math.pi))
        J = float(np.sum(jac * dd ** 2 * inn) * dphi / (4 * math.pi))
        Jc = float(np.sum(jac * (dd ** 2 + di ** 2) * inn) * dphi / (4 * math.pi))
        D = float(np.sum(jac * dd ** 2) * dphi / (4 * math.pi)) / A
        up = r <= 0.5 * math.pi
        # KP68 quasi-uniaxial variant (type I only is quoted): mean over phi of d^2 and of theta, upper hemisphere
        d2m = float(np.mean(dd[up] ** 2)) if up.any() else 0.0
        thm = float(np.mean(r[up])) if up.any() else float("nan")
        dn2 = 0.5 * (cr["n2"][1] + cr["n2"][2]) - cr["n2"][0]
        kp68 = dict(d_PM2_mean_phi=d2m, theta_pm_mean_deg=math.degrees(thm), delta_n_2w_quasi_uniaxial=dn2,
                    theta_pm_spread_deg=[float(np.degrees(r[up].min())), float(np.degrees(r[up].max()))]
                    if up.any() else None,
                    roots_per_meridian_upper=sorted(set(np.bincount(np.round(p[up] / dphi).astype(int)).tolist()) - {0}),
                    F=d2m / (dn2 * math.sin(2 * thm)) if up.any() else 0.0)
        table = []
        for deg in range(0, 360, 30):
            sel = np.nonzero(np.isclose(p, math.radians(deg), atol=1e-9) & up)[0]
            for q in sel:
                s = s_of(cr, np.array([r[q]]), np.array([p[q]]))[0]
                table.append(dict(phi_deg=deg, theta_deg=float(math.degrees(r[q])), d_eff=float(dd[q]),
                                  s_calc_frame=[round(float(x), 5) for x in s]))
        k = int(np.argmax(np.abs(dd)))
        smax = s_of(cr, np.array([r[k]]), np.array([p[k]]))[0]
        out[t] = dict(n_roots=int(R.shape[0]), J=J, A=A, D=D, Jc=Jc, KP68=kp68, table=table,
                      max_abs_d=dict(value=float(abs(dd[k])), theta_deg=float(math.degrees(r[k])),
                                     phi_deg=float(math.degrees(p[k])), s_calc_frame=[round(float(x), 5) for x in smax]),
                      min_abs_d_on_locus=float(np.min(np.abs(dd))))
    return out


def selftest(nfib, chunk):
    no1, ne1 = zernike(1.064)
    no2, ne2 = zernike(0.532)
    d = d_from_voigt({"d14": 1.0, "d25": 1.0, "d36": 1.0})
    cr = crystal("selftest", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]), np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]), d)
    # uniaxial closed forms (D vectors): type I d = sin(th) sin(2 phi); type II d = sin(2 th) cos(2 phi)
    s2 = (1 / no1 ** 2 - 1 / no2 ** 2) / (1 / ne2 ** 2 - 1 / no2 ** 2)
    thI = math.asin(math.sqrt(s2))
    JI = (no2 ** 2 * ne2 ** 2 / (no1 ** 6 * math.cos(thI) * (no2 ** 2 - ne2 ** 2))) * math.sin(thI) ** 2 / 2
    nFactI = 0.5 * no2 ** 2 * ne2 ** 2 / (math.cos(thI) * no1 ** 6 * (no2 ** 2 - ne2 ** 2))

    def ne_t(no, ne, t):
        return 1.0 / math.sqrt(math.cos(t) ** 2 / no ** 2 + math.sin(t) ** 2 / ne ** 2)

    a, b = 1e-6, 0.5 * math.pi - 1e-6
    fa = ne_t(no2, ne2, a) - 0.5 * (no1 + ne_t(no1, ne1, a))
    for _ in range(80):
        m = 0.5 * (a + b)
        fm = ne_t(no2, ne2, m) - 0.5 * (no1 + ne_t(no1, ne1, m))
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    thII = 0.5 * (a + b)
    n2e, n1e = ne_t(no2, ne2, thII), ne_t(no1, ne1, thII)
    X2, X1 = 1 / ne2 ** 2 - 1 / no2 ** 2, 1 / ne1 ** 2 - 1 / no1 ** 2
    JII = (math.sin(2 * thII) ** 2 / 2) / (math.cos(thII) * no1 * n1e * n2e * abs(n2e ** 3 * X2 - 0.5 * n1e ** 3 * X1))
    fib = fib_integrals(cr, nfib, chunk, use_E=False)
    mer = meridian(cr, nphi=720, nth=1801, use_E=False)
    out = dict(n_1064=[no1, ne1], n_532=[no2, ne2], theta_I_deg=math.degrees(thI), theta_II_deg=math.degrees(thII),
               J_I_analytic=JI, J_I_fib=fib["I"]["J"], J_I_meridian=mer["I"]["J"],
               J_II_analytic=JII, J_II_fib=fib["II"]["J"], J_II_meridian=mer["II"]["J"],
               aramburu_nFact_I=nFactI, J_I_over_2nFact_meanD=JI / (2 * nFactI * math.sin(thI) ** 2 / 2))
    devs = [abs(out["J_I_fib"] / JI - 1), abs(out["J_I_meridian"] / JI - 1),
            abs(out["J_II_fib"] / JII - 1), abs(out["J_II_meridian"] / JII - 1)]
    out["max_rel_dev"] = max(devs)
    out["ok"] = out["max_rel_dev"] < 5e-3
    return out


def load(path, want):
    r = json.load(open(path))["results"][0]
    c = r["chi2"]
    if r["system"]["name"] != want or c["route"] != "(R+AR)/2" or c["chi_scale"] != 0.5:
        raise SystemExit(f"{path}: not the {want} (R+AR)/2 analysis")
    L = r["linear"]["at"]
    if abs(L["532"]["E_eV"] - 2 * L["1064"]["E_eV"]) > 1e-6 or abs(c["at"]["1064"]["E_eV"] - L["1064"]["E_eV"]) > 1e-6:
        raise SystemExit(f"{path}: 532/1064 energies not w/2w")
    return r


def fresnel(n):
    return 1.0 - ((n - 1.0) / (n + 1.0)) ** 2


def summary(cr, fib, mer, fibD):
    S = {}
    for t in ("I", "II"):
        S[t] = dict(pm=fib[t]["pm"], J=fib[t]["J"], A=fib[t]["A"],
                    D=fib[t]["D"] / fib[t]["A"] if fib[t]["A"] else 0.0,
                    d_PM_rms=math.sqrt(fib[t]["D"] / fib[t]["A"]) if fib[t]["A"] else 0.0,
                    inv_nnn_eff=fib[t]["J"] / fib[t]["D"] if fib[t]["D"] else 0.0,
                    Jc=fib[t]["Jc"], J_half_delta=fib[t]["check_half_delta"].get("J"),
                    J_meridian=mer[t]["J"], J_D_vectors=fibD[t]["J"], n_band=fib[t]["n_band"],
                    max_abs_d=mer[t]["max_abs_d"], min_abs_d_on_locus=mer[t].get("min_abs_d_on_locus"),
                    KP68=mer[t]["KP68"], directions=mer[t]["table"])
    S["S_PM"] = POLFACT["I"] * S["I"]["J"] + POLFACT["II"] * S["II"]["J"]
    S["S_PM_complex"] = POLFACT["I"] * S["I"]["Jc"] + POLFACT["II"] * S["II"]["Jc"]
    S["S_PM_meridian"] = POLFACT["I"] * S["I"]["J_meridian"] + POLFACT["II"] * S["II"]["J_meridian"]
    S["S_PM_D_vectors"] = POLFACT["I"] * S["I"]["J_D_vectors"] + POLFACT["II"] * S["II"]["J_D_vectors"]
    n1m, n2m = float(np.mean(cr["n1"])), float(np.mean(cr["n2"]))
    S["fresnel_T1sq_T2"] = fresnel(n1m) ** 2 * fresnel(n2m)
    S["n_principal_1064"] = cr["n1"].tolist()
    S["n_principal_532"] = cr["n2"].tolist()
    S["delta_n_1064"] = float(cr["n1"][2] - cr["n1"][0])
    S["two_VX_deg_1064"] = cr["two_VX_deg"]
    S["X_axis_calc_frame"] = [round(float(x), 5) for x in cr["X"]]
    S["combos_f_range"] = fib["combos_f_range"]
    S["frame"] = cr["frame"]
    S["note"] = cr["note"]
    return S


def ratio(a, b):
    def q(x, y):
        return x / y if y else float("nan")
    r = dict(total=q(a["S_PM"], b["S_PM"]), type_I=q(a["I"]["J"], b["I"]["J"]),
             type_II=q(a["II"]["J"], b["II"]["J"]),
             total_with_Im=q(a["S_PM_complex"], b["S_PM_complex"]),
             total_meridian=q(a["S_PM_meridian"], b["S_PM_meridian"]),
             total_D_vectors=q(a["S_PM_D_vectors"], b["S_PM_D_vectors"]),
             total_x_fresnel=q(a["S_PM"] * a["fresnel_T1sq_T2"], b["S_PM"] * b["fresnel_T1sq_T2"]),
             KP68_type_I=(q(a["I"]["KP68"]["F"], b["I"]["KP68"]["F"])
                          if a["I"]["KP68"] and b["I"]["KP68"] and a["I"]["KP68"]["roots_per_meridian_upper"] == [1]
                          and b["I"]["KP68"]["roots_per_meridian_upper"] == [1] else None),
             factors_type_I=dict(d_PM2=q(a["I"]["D"], b["I"]["D"]), acceptance=q(a["I"]["A"], b["I"]["A"]),
                                 inv_nnn=q(a["I"]["inv_nnn_eff"], b["I"]["inv_nnn_eff"])),
             factors_type_II=dict(d_PM2=q(a["II"]["D"], b["II"]["D"]), acceptance=q(a["II"]["A"], b["II"]["A"]),
                                  inv_nnn=q(a["II"]["inv_nnn_eff"], b["II"]["inv_nnn_eff"])),
             type_I_share=dict(sample=POLFACT["I"] * a["I"]["J"] / a["S_PM"] if a["S_PM"] else None,
                               reference=POLFACT["I"] * b["I"]["J"] / b["S_PM"] if b["S_PM"] else None))
    r["vs_measured"] = r["total"] / MEASURED
    r["within_factor_2"] = MEASURED / FACTOR <= r["total"] <= MEASURED * FACTOR
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--san", required=True)
    ap.add_argument("--kdp", required=True)
    ap.add_argument("--nonpm", default=None)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    ap.add_argument("--nfib", type=int, default=2000000)
    ap.add_argument("--chunk", type=int, default=100000)
    ap.add_argument("--nphi", type=int, default=2880)
    A = ap.parse_args()
    t0 = time.time()
    st = selftest(min(A.nfib, 1000000), A.chunk)
    if not st["ok"]:
        print(json.dumps(st, indent=1))
        raise SystemExit("self-test failed")
    S = load(A.san, "SA_NO3")
    K = load(A.kdp, "KDP_a_Fdd2")
    SL, KL = S["linear"]["at"], K["linear"]["at"]
    dS = S["chi2"]["at"]["1064"]["d_pm_V"]
    dK = K["chi2"]["at"]["1064"]["d_pm_V"]
    kt = K["chi2"]["at"]["1064"]["kdp"]
    no1, ne1 = zernike(1.064)
    no2, ne2 = zernike(0.532)
    epsS1, epsS2 = eps_matrix(SL["1064"]["re_eps"]), eps_matrix(SL["532"]["re_eps"])
    epsK1, epsK2 = eps_matrix(KL["1064"]["re_eps"]), eps_matrix(KL["532"]["re_eps"])
    d42 = d_from_voigt({"d14": kt["d14_t"][0], "d25": kt["d25_t"][0], "d36": kt["d36_t"][0]})
    d42i = d_from_voigt({"d14": kt["d14_t"][1], "d25": kt["d25_t"][1], "d36": kt["d36_t"][1]})

    def uni(e):
        o = 0.5 * (e[0, 0] + e[1, 1])
        return np.diag([o, o, e[2, 2]])

    def aniso(e, k):
        m = np.trace(e) / 3.0
        return m * np.eye(3) + k * (e - m * np.eye(3))

    crs = {
        "SA_NO3": crystal("SA_NO3", epsS1, epsS2, d_from_voigt({k: v[0] for k, v in dS.items()}),
                          d_from_voigt({k: v[1] for k, v in dS.items()}),
                          frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m)",
                          note="computed Re eps(1064), Re eps(532), d(1064) (HSE scissor, nband_sum 924)"),
        "KDP_a_Fdd2": crystal("KDP_a_Fdd2", epsK1, epsK2, d_from_voigt({k: v[0] for k, v in dK.items()}),
                              d_from_voigt({k: v[1] for k, v in dK.items()}),
                              frame="Fdd2 calculation frame x || a_o, y || b_o, z || c",
                              note="as computed: mm2, biaxial n, full d incl. ordering components"),
        "KDP_a_42m": crystal("KDP_a_42m", uni(epsK1), uni(epsK2), d42, d42i,
                             frame="KDP tetragonal frame x_t || a_t, y_t || b_t, z || c",
                             note="KDP_a projected on -42m: eps_o = (eps_xx+eps_yy)/2, eps_e = eps_zz; d36_t, d14_t = d25_t "
                                  "only (ordering components d31_t, d15_t, d33_t dropped)"),
        "KDP_a_42m_nexp": crystal("KDP_a_42m_nexp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]),
                                  np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]), d42, d42i,
                                  frame="KDP tetragonal frame", note="computed -42m d (d36_t, d14_t) with Zernike n"),
        "KDP_exp": crystal("KDP_exp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]), np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]),
                           d_from_voigt({"d14": KDP_D36_EXP, "d25": KDP_D36_EXP, "d36": KDP_D36_EXP}),
                           frame="KDP tetragonal frame",
                           note="experimental: d36 = d14 = 0.39 pm/V (Shoji 1997; Kleinman), Zernike n"),
    }
    for k in (0.8, 0.6):
        crs[f"SA_NO3_aniso{k}"] = crystal(f"SA_NO3_aniso{k}", aniso(epsS1, k), aniso(epsS2, k),
                                          crs["SA_NO3"]["d"], crs["SA_NO3"]["d_im"], frame=crs["SA_NO3"]["frame"],
                                          note=f"sensitivity: eps anisotropy scaled by {k} at 1064 and 532 nm, d unchanged")
    res = {}
    for name, cr in crs.items():
        fib = fib_integrals(cr, A.nfib, A.chunk, use_E=True)
        fibD = fib_integrals(cr, A.nfib // 4, A.chunk, use_E=False)
        mer = meridian(cr, nphi=A.nphi, use_E=True)
        res[name] = summary(cr, fib, mer, fibD)
        print(f"{name}: done ({time.time() - t0:.0f} s)", flush=True)
    pairs = [("SA_NO3", "KDP_a_Fdd2"), ("SA_NO3", "KDP_a_42m"), ("SA_NO3", "KDP_a_42m_nexp"), ("SA_NO3", "KDP_exp"),
             ("SA_NO3_aniso0.8", "KDP_a_Fdd2"), ("SA_NO3_aniso0.8", "KDP_a_42m"),
             ("SA_NO3_aniso0.6", "KDP_a_Fdd2"), ("SA_NO3_aniso0.6", "KDP_a_42m")]
    ratios = {f"{a}/{b}": ratio(res[a], res[b]) for a, b in pairs}
    nonpm = None
    if A.nonpm and os.path.exists(A.nonpm):
        nonpm = json.load(open(A.nonpm))["points"]["1064"]["powder_ratio"]
    out = dict(script="validation/optic1083/s18/san_phase_matched.py",
               status="information only; the acceptance criterion stays the non-PM <d_par^2> ratio (PLAN.md 6.6)",
               formula=("S_PM = 3/8 J_I + 1/2 J_II, J_t = (1/4pi) Int d_eff,t^2/(n1 n2 n3) delta(f_t) dOmega "
                        "(large-particle PM limit, Kurtz & Perry J. Appl. Phys. 39, 3798 (1968); Aramburu et al. "
                        "Appl. Phys. B 116, 211 (2014) PolFact/nFact, generalized to biaxial); ratio = "
                        "S_PM(SA_NO3)/S_PM(KDP)"),
               sources=dict(kurtz_perry="Kurtz & Perry, J. Appl. Phys. 39, 3798 (1968), doi:10.1063/1.1656857",
                            aramburu="Aramburu, Ortega, Folcia & Etxebarria, Appl. Phys. B 116, 211-233 (2014), "
                                     "doi:10.1007/s00340-013-5678-9; formulas as reproduced in Sun, Wang & Yao, Molecules 28, "
                                     "1116 (2023), doi:10.3390/molecules28031116, eqs. 5-9 and Table 3",
                            d_eff_convention="Roberts, IEEE JQE 28, 2057 (1992), doi:10.1109/3.159516",
                            kdp_n=ZERNIKE_SRC, kdp_d36="Shoji et al., JOSA B 14, 2268 (1997), Table 10: 0.39 pm/V",
                            measured="Zhang et al., Chem. Sci. 2026, 17, 9930, doi:10.1039/d5sc09306f, Fig. 5c"),
               inputs=dict(SA_NO3=dict(json=A.san, md5=md5(A.san), scissor_Ha=S["optic_parameters"]["scissor"],
                                       nband_sum=S["optic_parameters"]["nband_sum"]),
                           KDP_a=dict(json=A.kdp, md5=md5(A.kdp), scissor_Ha=K["optic_parameters"]["scissor"],
                                      nband_sum=K["optic_parameters"]["nband_sum"]),
                           E_eV_1064=SL["1064"]["E_eV"], E_eV_532=SL["532"]["E_eV"],
                           zernike=dict(n_o_1064=no1, n_e_1064=ne1, n_o_532=no2, n_e_532=ne2)),
               numerics=dict(nfib=A.nfib, nfib_D_vectors=A.nfib // 4, nphi=A.nphi, nth=1801, delta_frac_of_f_range=0.04,
                             host=platform.node(), python=sys.version.split()[0], numpy=np.__version__,
                             runtime_s=None),
               selftest=st, measured=MEASURED, nonpm_ratio_1064=nonpm, crystals=res, ratios=ratios)
    out["numerics"]["runtime_s"] = round(time.time() - t0, 1)
    json.dump(out, open(A.out_json, "w"), indent=1)
    L = ["SAN phase-matched powder SHG vs KDP at 1064 nm (INFORMATION ONLY; acceptance stays the non-PM <d_par^2> ratio, "
         "PLAN 6.6)",
         "formula: " + out["formula"],
         "  J_t: d_eff with unit E vectors; acceptance 1/|grad f| on the unit sphere (uniform solid-angle orientations); "
         "1/(n1 n2 n3); PolFact 3/8 (I), 1/2 (II). Not in the main ratio: Fresnel (shown separately), scattering, "
         "non-PM terms.",
         f"self-test (KDP Zernike n, d14=d36=1, D vectors, uniaxial closed forms): theta_I {st['theta_I_deg']:.2f} deg, "
         f"theta_II {st['theta_II_deg']:.2f} deg; J_I analytic {st['J_I_analytic']:.6f} fib {st['J_I_fib']:.6f} "
         f"meridian {st['J_I_meridian']:.6f}; J_II analytic {st['J_II_analytic']:.6f} fib {st['J_II_fib']:.6f} "
         f"meridian {st['J_II_meridian']:.6f}; max dev {st['max_rel_dev']:.1e}: {'PASS' if st['ok'] else 'FAIL'}",
         f"inputs: {A.san} (md5 {out['inputs']['SA_NO3']['md5']}); {A.kdp} (md5 {out['inputs']['KDP_a']['md5']})",
         f"Zernike KDP: n_o/n_e 1064 {no1:.5f}/{ne1:.5f}, 532 {no2:.5f}/{ne2:.5f}",
         f"numerics: Fibonacci N {A.nfib}, meridian nphi {A.nphi} x nth 1801; host {platform.node()}; "
         f"{out['numerics']['runtime_s']} s", ""]
    for name, r in res.items():
        L.append(f"== {name}: {r['note']}")
        L.append(f"   frame: {r['frame']}; principal n 1064 {', '.join(f'{x:.4f}' for x in r['n_principal_1064'])}; "
                 f"532 {', '.join(f'{x:.4f}' for x in r['n_principal_532'])}; dn(1064) {r['delta_n_1064']:.4f}; "
                 f"2V_X {r['two_VX_deg_1064']:.1f} deg; X axis {r['X_axis_calc_frame']}")
        L.append("   sign changes over the sphere: " + ", ".join(
            f"{k} {'yes' if v['sign_change'] else 'no'}" for k, v in r["combos_f_range"].items()))
        for t in ("I", "II"):
            q = r[t]
            if not q["pm"] or not q["J"]:
                L.append(f"   type {t}: no phase matching")
                continue
            kp = q["KP68"]
            L.append(f"   type {t}: J {q['J']:.5e} (delta/2 {q['J_half_delta']:.5e}, meridian {q['J_meridian']:.5e}, "
                     f"D vectors {q['J_D_vectors']:.5e}); acceptance A {q['A']:.4f}; d_PM rms {q['d_PM_rms']:.4f} pm/V; "
                     f"max|d_eff| {q['max_abs_d']['value']:.4f} pm/V at theta {q['max_abs_d']['theta_deg']:.1f}, "
                     f"phi {q['max_abs_d']['phi_deg']:.1f} (s = {q['max_abs_d']['s_calc_frame']}); min|d_eff| on locus "
                     f"{q['min_abs_d_on_locus']:.4f}; 1/(n1n2n3) {q['inv_nnn_eff']:.4f}")
            L.append(f"      theta from X: {kp['theta_pm_spread_deg'][0]:.1f}-{kp['theta_pm_spread_deg'][1]:.1f} deg "
                     f"(mean {kp['theta_pm_mean_deg']:.1f}); roots per meridian (upper) {kp['roots_per_meridian_upper']}; "
                     f"KP68 F = <d^2>_phi/(dn2w sin 2theta) = {kp['d_PM2_mean_phi']:.4f}/({kp['delta_n_2w_quasi_uniaxial']:.4f} "
                     f"sin {2 * kp['theta_pm_mean_deg']:.1f}) = {kp['F']:.3f}")
            if kp["roots_per_meridian_upper"] != [1]:
                L.append("      NOTE: locus is not one cone around X (loops around the optic axes / several roots per "
                         "meridian): meridian estimate has tangent-meridian singularities; KP68 not applicable")
            dirs = [x for x in q["directions"] if x["phi_deg"] % 60 == 0] or q["directions"][:6]
            L.append("      PM directions (phi from Y toward Z, theta from X; d_eff pm/V; s in calc frame): " + "; ".join(
                f"phi {x['phi_deg']}: th {x['theta_deg']:.1f} d {x['d_eff']:+.3f} s {x['s_calc_frame']}" for x in dirs))
        L.append(f"   S_PM = 3/8 J_I + 1/2 J_II = {r['S_PM']:.5e} (with Im {r['S_PM_complex']:.5e}); Fresnel T1^2 T2 "
                 f"{r['fresnel_T1sq_T2']:.4f}")
        L.append("")
    L.append("Ratios SA_NO3/KDP (PM, large-particle limit) vs measured 2.5 x KDP:")
    for k, r in ratios.items():
        fI, fII = r["factors_type_I"], r["factors_type_II"]
        L.append(f"  {k}: total {r['total']:.3f} (x{r['vs_measured']:.2f} of 2.5; within x/2: "
                 f"{'yes' if r['within_factor_2'] else 'NO'}); type I {r['type_I']:.3f}; type II {r['type_II']:.3f}; "
                 f"meridian {r['total_meridian']:.3f}; D vectors {r['total_D_vectors']:.3f}; with Im {r['total_with_Im']:.3f}; "
                 f"x Fresnel {r['total_x_fresnel']:.3f}; KP68 type I "
                 + (f"{r['KP68_type_I']:.3f}" if r['KP68_type_I'] is not None else "n/a"))
        L.append(f"      type I factors: d_PM^2 {fI['d_PM2']:.3f} x acceptance {fI['acceptance']:.3f} x 1/nnn "
                 f"{fI['inv_nnn']:.3f}; type II factors: d_PM^2 {fII['d_PM2']:.3f} x acceptance {fII['acceptance']:.3f} "
                 f"x 1/nnn {fII['inv_nnn']:.3f}; type-I share of S_PM: sample {r['type_I_share']['sample']:.2f}, "
                 f"reference {r['type_I_share']['reference']:.2f}")
    if nonpm is not None:
        L.append(f"Context: non-PM <d_par^2> ratio at 1064 nm (san_powder_benchmark.json, the plan criterion) = {nonpm:.3f}")
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
