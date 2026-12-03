#!/usr/bin/env python3
"""D2 optics-route comparisons (reference/plan_research_2026-11-14/efficiencies.md section 4; limits approved by
Anantha 14 Nov 2026). Runs in msi's conda env 'py' (numpy, h5py; ABINIT netCDF-4 files are HDF5).

  python cmp_routes.py evk  REF_PATTERN TEST_PATTERN [--nbs N] [--match] [--json OUT]
      REF/TEST_PATTERN contain '{i}' for the reduced direction 1..3 (e.g. 'A2/t0_a2o_{i}_EVK.nc'), or are three
      comma-separated file names (directions 1, 2, 3).
      Default: element-by-element comparison of h1_matrix_elements on identical k lists (same states, e.g. A2 vs
      DFPT on the same WFK): max|dh1|/max|h1| (all bands and bands <= N), eigenvalues.
      --match: the k lists may differ in order and by reciprocal-lattice vectors (A1 unfolds the IBZ). Each test k
      is matched to the reference k with k_t - k_r integer; eigenvalues compared for bands <= N; matrix elements
      compared through the gauge-invariant block norms ||h1[I,J]||_F over degenerate groups I, J (groups from the
      reference eigenvalues, |de| < 1e-5 Ha, only groups that lie wholly within bands <= N).
  python cmp_routes.py optic REF_INPUT TEST_INPUT [--json OUT]
      Optic outputs <stem>_*-linopt.out, <stem>_*-Chi*.out and <stem>_OPTIC.nc next to each input.
      Text files: per block (linopt) or column (Chi*), max|d|/max|y_ref|; components whose |eps| or |chi_tot| stays
      below 1e-6 of the largest component (zero by symmetry, only noise printed) are listed with their largest |value|
      instead. OPTIC.nc: every array, max|d|/max|ref|.
      Derived (hbar omega = 1239.84198 eV nm / lambda, linear interpolation on the printed omega grid, as
      scripts/optic_analysis.py): principal n (eigenvalues of the symmetric Re eps tensor; only the computed
      components) and Delta n = n_max - n_min at 532/1064/1550 nm and at the lowest omega; d_ijk = Re chi_ijk / 2
      (ChiTotRe column 3, pm/V) at 1064/1550 nm and at the lowest omega, relative to max|d| at that frequency (and
      per component where |d| > 1e-3 max|d|); powder <d_par^2> of the full Re d tensor (scripts/optics_tools.py
      powder, 40,000 directions) at 1064 nm and at the lowest omega. The same derived values are also computed
      from the OPTIC.nc arrays at full precision (wmesh, linopt_epsilon, shg_chi2tot; checks *_nc). OPTIC.nc
      spectra are also compared per component (components above 1e-3 of the array's max).
Limits: linear spectra max|d| <= 1e-6 max|y|; SHG (total, inter, intra) <= 1e-5 max|y|; n, Delta n |d| < 1e-5;
d_ij relative < 1e-4; powder <d^2> relative < 1e-4; eigenvalues (bands <= nband_sum) <= 1e-10 Ha.
"""
import argparse
import glob
import json
import os
import re
import sys

import h5py
import numpy as np

HC = 1239.84198
LIM = dict(linear=1e-6, shg=1e-5, n=1e-5, d=1e-4, powder=1e-4, eig=1e-10)
VOIGT_JK = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


# ------------------------------------------------------------------ EVK
def read_evk(pattern):
    h, eig, kp = [], None, None
    names = pattern.split(",") if "," in pattern else [pattern.format(i=i) for i in (1, 2, 3)]
    for name in names:
        with h5py.File(name, "r") as f:
            a = f["h1_matrix_elements"][...]
            h.append(a[..., 0] + 1j * a[..., 1])              # (nsppol, nk, nb, nb)
            if eig is None:
                eig = f["eigenvalues"][...]                   # (nsppol, nk, nb)
                kp = f["reduced_coordinates_of_kpoints"][...]
    return np.array(h), eig, kp


def groups(e, tol=1e-5):
    g, cur = [], [0]
    for b in range(1, len(e)):
        if abs(e[b] - e[cur[-1]]) < tol:
            cur.append(b)
        else:
            g.append(cur); cur = [b]
    g.append(cur)
    return g


def cmp_evk(a):
    hr, er, kr = read_evk(a.ref)
    ht, et, kt = read_evk(a.test)
    nb = hr.shape[-1]
    nbs = a.nbs or nb
    out = dict(ref=a.ref, test=a.test, nband=int(nb), nbs=int(nbs), nk_ref=int(kr.shape[0]), nk_test=int(kt.shape[0]))
    if not a.match:
        assert hr.shape == ht.shape, (hr.shape, ht.shape)
        out["max_dk"] = float(np.abs(kr - kt).max())
        d = np.abs(ht - hr)
        out["h1_rel_all_bands"] = float(d.max() / np.abs(hr).max())
        out["h1_rel_nbs"] = float(d[..., :nbs, :nbs].max() / np.abs(hr[..., :nbs, :nbs]).max())
        out["h1_rel_per_dir"] = [float(d[i].max() / np.abs(hr[i]).max()) for i in range(3)]
        out["h1_max_abs"] = float(np.abs(hr).max())
        out["eig_max_abs_diff_all"] = float(np.abs(et - er).max())
        out["eig_max_abs_diff_nbs"] = float(np.abs(et[..., :nbs] - er[..., :nbs]).max())
    else:
        idx, shifted, resid = [], 0, 0.0
        for k in kt:
            dd = kr - k
            r = np.abs(dd - np.round(dd)).sum(1)
            j = int(np.argmin(r))
            assert r[j] < 1e-6, f"test k {k} has no reference partner"
            resid = max(resid, float(r[j]))
            shifted += int(np.abs(dd[j]).max() > 1e-6)
            idx.append(j)
        assert len(set(idx)) == len(idx) == len(kr), "k lists are not the same set"
        out.update(k_match_residual=resid, k_points_differing_by_G=shifted,
                   k_order_identical=bool(idx == list(range(len(kr)))))
        de = np.abs(et[:, :, :nbs] - er[:, idx, :nbs])
        out["eig_max_abs_diff_nbs"] = float(de.max())
        out["eig_max_abs_diff_all"] = float(np.abs(et - er[:, idx]).max())
        num = den = 0.0
        worst = None
        for s in range(er.shape[0]):
            for it, ir in enumerate(idx):
                gs = [g for g in groups(er[s, ir]) if g[-1] < nbs]
                for I in gs:
                    for J in gs:
                        fr = np.array([np.linalg.norm(hr[c, s, ir][np.ix_(I, J)]) for c in range(3)])
                        ft = np.array([np.linalg.norm(ht[c, s, it][np.ix_(I, J)]) for c in range(3)])
                        dmax = float(np.abs(ft - fr).max())
                        if dmax > num:
                            num, worst = dmax, dict(k=kt[it].tolist(), I=[I[0] + 1, I[-1] + 1], J=[J[0] + 1, J[-1] + 1])
                        den = max(den, float(fr.max()))
        out["blocknorm_rel_nbs"] = num / den
        out["blocknorm_worst"] = worst
        ngroups = [len(groups(er[0, i])) for i in range(len(kr))]
        out["degenerate_groups_per_k_min_max"] = [min(ngroups), max(ngroups)]
    return out


# ------------------------------------------------------------------ optic
def blocks(path):
    """numeric blocks of an optic text file, split at comment lines: list of (header, array)"""
    res, cur, hdr = [], [], ""
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            if cur:
                res.append((hdr, np.array(cur))); cur = []
            hdr = s
            continue
        cur.append([float(x) for x in s.split()])
    if cur:
        res.append((hdr, np.array(cur)))
    return res


def outputs(inp):
    d = os.path.dirname(os.path.abspath(inp))
    stem = os.path.splitext(os.path.basename(inp))[0]
    files = {}
    for p in glob.glob(os.path.join(d, stem + "_*")):
        m = re.match(re.escape(stem) + r"_(\d{4}_\d{4}(?:_\d{4})?-\w+\.out|OPTIC\.nc)$", os.path.basename(p))
        if m:
            files[m.group(1)] = p
    return files


def lin_interp(x, y, x0):
    return float(np.interp(x0, x, y))


def linear_tensor(files, energies):
    """Re eps_ij at the given energies (eV) from the linopt files; None entries where a component is missing"""
    comps = {}
    for key, p in files.items():
        m = re.match(r"(\d{4})_(\d{4})-linopt\.out$", key)
        if not m:
            continue
        i, j = int(m.group(1)) - 1, int(m.group(2)) - 1
        for hdr, arr in blocks(p):
            if "Re(eps(w))" in hdr:
                comps[(i, j)] = arr
    res = {}
    for name, e in energies.items():
        t = np.full((3, 3), np.nan)
        for (i, j), arr in comps.items():
            v = arr[0, 1] if e is None else lin_interp(arr[:, 0], arr[:, 1], e)
            t[i, j] = t[j, i] = v
        res[name] = t
    return res, sorted(comps)


def n_from_eps(t):
    have = ~np.isnan(t)
    if have.all():
        w = np.linalg.eigvalsh(t)
        n = np.sqrt(w)
        return n.tolist(), float(n[-1] - n[0])
    diag = [float(np.sqrt(t[i, i])) for i in range(3) if have[i, i]]
    return diag, None                                   # only diagonal components computed: no principal axes


def d_tensor(files, energies):
    comps = {}
    for key, p in files.items():
        m = re.match(r"(\d{4})_(\d{4})_(\d{4})-ChiTotRe\.out$", key)
        if m:
            comps[tuple(int(x) - 1 for x in m.groups())] = blocks(p)[-1][1]
    res = {}
    for name, e in energies.items():
        d = np.zeros((3, 3, 3)); got = {}
        for (i, j, k), arr in comps.items():
            v = (arr[0, 2] if e is None else lin_interp(arr[:, 0], arr[:, 2], e)) / 2.0
            d[i, j, k] = d[i, k, j] = v
            got[f"{i + 1}{j + 1}{k + 1}"] = v
        res[name] = (d, got)
    return res, sorted(comps)


def powder(d, n=40000):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n); th = np.pi * (1 + 5 ** 0.5) * k
    e = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    P = np.einsum("ijk,nj,nk->ni", d, e, e)
    par = np.einsum("ni,ni->n", P, e)
    return float((par ** 2).mean())


def nc_arrays(path):
    with h5py.File(path, "r") as f:
        r = dict(w=f["wmesh"][1:])
        if "linopt_epsilon" in f and f["linopt_epsilon"].size:
            r["lc"] = [str(int(c)) for c in f["linopt_components"][...]]
            r["eps"] = f["linopt_epsilon"][0, :, 1:, 0]               # Re eps, (ncomp, nomega-1)
        if "shg_chi2tot" in f and f["shg_chi2tot"].size:
            r["sc"] = [str(int(c)) for c in f["shg_components"][...]]
            r["chi"] = f["shg_chi2tot"][0, :, 1:, 0]                  # Re chi(2) in esu
    return r


def nc_eps(r, e):
    if "eps" not in r:
        return None
    t = np.full((3, 3), np.nan)
    for c, row in zip(r["lc"], r["eps"]):
        i, j = int(c[0]) - 1, int(c[1]) - 1
        t[i, j] = t[j, i] = row[0] if e is None else np.interp(e, r["w"], row)
    return t


def nc_d(r, e):
    if "chi" not in r:
        return {}, None
    d = np.zeros((3, 3, 3)); got = {}
    for c, row in zip(r["sc"], r["chi"]):
        i, j, k = (int(x) - 1 for x in c)
        v = (row[0] if e is None else np.interp(e, r["w"], row)) / 2.0
        d[i, j, k] = d[i, k, j] = v
        got[c] = v
    return got, d


def cmp_optic(a):
    fr, ft = outputs(a.ref), outputs(a.test)
    out = dict(ref=a.ref, test=a.test, n_ref_files=len(fr), n_test_files=len(ft),
               missing=sorted(k for k in fr if k not in ft and k != "OPTIC.nc"))
    text = {}
    vanishing = {}
    worst = dict(linear=(0.0, None), shg=(0.0, None))

    def comp_of(key):
        return key.split("-")[0]

    def eps_or_chi_max(key):
        """largest |Re/Im eps| (linopt) or |Re/Im chi_tot| (SHG) of one component, from the reference files"""
        c = comp_of(key)
        if key.endswith("linopt.out"):
            return max(np.abs(arr[:, 1]).max() for h, arr in blocks(fr[key]) if "eps(w))" in h and "abs" not in h)
        return max(np.abs(blocks(fr[f"{c}-{t}.out"])[-1][1][:, 1]).max() for t in ("ChiTotRe", "ChiTotIm")
                   if f"{c}-{t}.out" in fr)

    comp_max = {}
    for key in fr:
        if key != "OPTIC.nc" and (key.endswith("linopt.out") or key.endswith("ChiTotRe.out")):
            comp_max[comp_of(key)] = eps_or_chi_max(key)
    kind_max = dict(linear=max([v for k, v in comp_max.items() if k.count("_") == 1] or [0.0]),
                    shg=max([v for k, v in comp_max.items() if k.count("_") == 2] or [0.0]))
    for key in sorted(fr):
        if key == "OPTIC.nc" or key not in ft:
            continue
        kind = "linear" if key.endswith("linopt.out") else "shg"
        br, bt = blocks(fr[key]), blocks(ft[key])
        assert len(br) == len(bt), key
        if comp_max.get(comp_of(key), 0.0) < 1e-6 * kind_max[kind]:
            # component that vanishes by symmetry (|eps| or |chi| below 1e-6 of the largest component): only noise
            # is printed, so a relative difference is meaningless; record the largest |value| of either file
            vanishing[key] = max(max(np.abs(x[:, 1:]).max(), np.abs(y[:, 1:]).max()) for (h, x), (_, y) in zip(br, bt)
                                 if kind == "shg" or ("eps(w))" in h and "abs" not in h))
            continue
        rels = []
        for (h1, x), (h2, y) in zip(br, bt):
            assert x.shape == y.shape, (key, x.shape, y.shape)
            assert np.abs(x[:, 0] - y[:, 0]).max() < 1e-9, f"{key}: energy grids differ"
            for c in range(1, x.shape[1]):
                m = np.abs(x[:, c]).max()
                rels.append(float(np.abs(x[:, c] - y[:, c]).max() / m) if m > 0 else 0.0)
        text[key] = max(rels)
        if max(rels) > worst[kind][0]:
            worst[kind] = (max(rels), key)
    out["text_max_rel"] = text
    out["text_vanishing_components_max_abs"] = vanishing
    out["text_worst"] = {k: dict(rel=v[0], file=v[1]) for k, v in worst.items()}
    # OPTIC.nc
    nc = {}
    if "OPTIC.nc" in fr and "OPTIC.nc" in ft:
        with h5py.File(fr["OPTIC.nc"], "r") as A, h5py.File(ft["OPTIC.nc"], "r") as B:
            for name in A:
                if name not in B or not isinstance(A[name], h5py.Dataset):
                    continue
                x, y = A[name][...], B[name][...]
                if x.dtype.kind not in "fiu" or x.shape != y.shape or x.size == 0:
                    continue
                x = x.astype(float); y = y.astype(float)
                m = np.abs(x).max()
                dmax = float(np.abs(x - y).max())
                nc[name] = dict(max_abs_diff=dmax, rel=(dmax / m if m > 0 else dmax))
                if (name == "linopt_epsilon" or name.startswith("shg_")) and x.ndim == 4:
                    # per component (ntemp, ncomp, nomega, 2): components above 1e-3 of the array's max; the
                    # others vanish by symmetry and are reported by their largest |value| only
                    pc, small = [], []
                    for c in range(x.shape[1]):
                        mc = np.abs(x[:, c]).max()
                        if mc > 1e-3 * m:
                            pc.append(float(np.abs(x[:, c] - y[:, c]).max() / mc))
                        else:
                            small.append(float(max(mc, np.abs(y[:, c]).max())))
                    nc[name].update(rel_per_component_max=max(pc) if pc else 0.0, n_components_checked=len(pc),
                                    vanishing_components_max_abs=(max(small) if small else None))
    out["optic_nc"] = nc
    # derived
    energies = {"532nm": HC / 532.0, "1064nm": HC / 1064.0, "1550nm": HC / 1550.0, "lowest_omega": None}
    lr, comps_l = linear_tensor(fr, energies)
    lt, _ = linear_tensor(ft, energies)
    der = dict(linear_components=[f"{i + 1}{j + 1}" for i, j in comps_l])
    nmax = 0.0; dnmax = 0.0
    for name in energies:
        nr, dnr = n_from_eps(lr[name]); nt, dnt = n_from_eps(lt[name])
        dn_n = float(np.abs(np.array(nr) - np.array(nt)).max()) if nr else None
        dd = abs(dnr - dnt) if dnr is not None else None
        der[f"n_{name}"] = dict(ref=nr, test=nt, max_abs_diff=dn_n, dn_ref=dnr, dn_test=dnt, dn_abs_diff=dd)
        nmax = max(nmax, dn_n or 0.0); dnmax = max(dnmax, dd or 0.0)
    der["n_max_abs_diff"] = nmax
    der["dn_max_abs_diff"] = dnmax
    dr, comps_s = d_tensor(fr, {k: v for k, v in energies.items() if k != "532nm"})
    dt, _ = d_tensor(ft, {k: v for k, v in energies.items() if k != "532nm"})
    if comps_s:
        drel = 0.0; prel = 0.0
        for name in dr:
            (Dr, gr), (Dt, gt) = dr[name], dt[name]
            m = max(abs(v) for v in gr.values())
            rel_max = max(abs(gt[c] - gr[c]) for c in gr) / m
            per = {c: abs(gt[c] - gr[c]) / abs(gr[c]) for c in gr if abs(gr[c]) > 1e-3 * m}
            pr, pt = powder(Dr), powder(Dt)
            der[f"d_{name}"] = dict(ref={c: round(v, 9) for c, v in gr.items()}, max_abs_d=m,
                                    rel_to_max=rel_max, per_component_rel_max=max(per.values()) if per else None,
                                    powder_ref=pr, powder_test=pt, powder_rel=abs(pt - pr) / pr if pr else None)
            drel = max(drel, rel_max, max(per.values()) if per else 0.0)
            prel = max(prel, abs(pt - pr) / pr if pr else 0.0)
        der["d_rel_max"] = drel
        der["powder_rel_max"] = prel
    out["derived"] = der
    # derived values again from OPTIC.nc at full precision (wmesh in eV; index 0 = omega 0 is not computed)
    dnc = {}
    if "OPTIC.nc" in fr and "OPTIC.nc" in ft:
        R_, T_ = nc_arrays(fr["OPTIC.nc"]), nc_arrays(ft["OPTIC.nc"])
        nmax_nc = dnmax_nc = drel_nc = prel_nc = 0.0
        for name, e in energies.items():
            tr, tt = nc_eps(R_, e), nc_eps(T_, e)
            if tr is not None:
                nr, dnr = n_from_eps(tr); nt, dnt = n_from_eps(tt)
                nmax_nc = max(nmax_nc, float(np.abs(np.array(nr) - np.array(nt)).max()))
                if dnr is not None:
                    dnmax_nc = max(dnmax_nc, abs(dnr - dnt))
                dnc[f"n_{name}"] = dict(ref=nr, test=nt, dn_ref=dnr, dn_test=dnt)
            if name == "532nm":
                continue
            gr, Dr = nc_d(R_, e); gt, Dt = nc_d(T_, e)
            if gr:
                m = max(abs(v) for v in gr.values())
                rel = max(abs(gt[c] - gr[c]) for c in gr) / m
                per = [abs(gt[c] - gr[c]) / abs(gr[c]) for c in gr if abs(gr[c]) > 1e-3 * m]
                pr, pt = powder(Dr), powder(Dt)
                dnc[f"d_{name}"] = dict(rel_to_max=rel, per_component_rel_max=max(per) if per else None,
                                        powder_rel=abs(pt - pr) / pr)
                drel_nc = max(drel_nc, rel, max(per) if per else 0.0)
                prel_nc = max(prel_nc, abs(pt - pr) / pr)
        dnc.update(n_max_abs_diff=nmax_nc, dn_max_abs_diff=dnmax_nc, d_rel_max=drel_nc, powder_rel_max=prel_nc)
    out["derived_nc"] = dnc
    # verdict
    lin_text = max([v for k, v in text.items() if k.endswith("linopt.out")] or [0.0])
    shg_text = max([v for k, v in text.items() if not k.endswith("linopt.out")] or [0.0])
    lin_nc = max([max(v["rel"], v.get("rel_per_component_max", 0.0)) for k, v in nc.items()
                  if k == "linopt_epsilon"] or [0.0])
    shg_nc = max([max(v["rel"], v.get("rel_per_component_max", 0.0)) for k, v in nc.items()
                  if k.startswith("shg_") and "rel_per_component_max" in v] or [0.0])
    checks = dict(linear_text=(lin_text, LIM["linear"]), linear_nc=(lin_nc, LIM["linear"]),
                  n=(nmax, LIM["n"]), dn=(dnmax, LIM["n"]))
    if dnc:
        checks.update(n_nc=(dnc["n_max_abs_diff"], LIM["n"]), dn_nc=(dnc["dn_max_abs_diff"], LIM["n"]))
    if comps_s:
        checks.update(shg_text=(shg_text, LIM["shg"]), shg_nc=(shg_nc, LIM["shg"]), d=(der["d_rel_max"], LIM["d"]),
                      powder=(der["powder_rel_max"], LIM["powder"]))
        if dnc:
            checks.update(d_nc=(dnc["d_rel_max"], LIM["d"]), powder_nc=(dnc["powder_rel_max"], LIM["powder"]))
    out["checks"] = {k: dict(value=v, limit=l, pass_=bool(v <= l)) for k, (v, l) in checks.items()}
    out["missing_ok"] = not out["missing"]
    out["verdict"] = "PASS" if all(c["pass_"] for c in out["checks"].values()) and not out["missing"] else "FAIL"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["evk", "optic"])
    ap.add_argument("ref"); ap.add_argument("test")
    ap.add_argument("--nbs", type=int)
    ap.add_argument("--match", action="store_true")
    ap.add_argument("--json")
    a = ap.parse_args()
    out = cmp_evk(a) if a.mode == "evk" else cmp_optic(a)
    s = json.dumps(out, indent=1, default=float)
    if a.json:
        open(a.json, "w").write(s + "\n")
    if a.mode == "optic":
        print(json.dumps(dict(ref=out["ref"], test=out["test"], verdict=out["verdict"], missing=out["missing"],
                              checks={k: f"{v['value']:.3e} (limit {v['limit']:.0e}) {'ok' if v['pass_'] else 'FAIL'}"
                                      for k, v in out["checks"].items()},
                              text_worst=out["text_worst"]), indent=1))
    else:
        print(s)


if __name__ == "__main__":
    sys.exit(main())
