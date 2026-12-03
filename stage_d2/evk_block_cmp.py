#!/usr/bin/env python3
"""evk_block_cmp.py -- EVK-level checks of the SA_ClO4 D2-A2 route (reports/plan_a_2026-11-17/G1_DRAFT.md §G1.5).

The same definitions as validation/optic_wfk_route/cmp_routes.py `evk` (md5 84f6187e), but read k by k with sliced,
vectorised reads of the <= nbs block, so files with different nband (D2: 2228 bands, 6.67 GB per direction; r1 DFPT:
1116 bands, 1.69 GB) never have to be loaded whole.

  python -I evk_block_cmp.py match REF TEST --nbs N [--expect-nk K] [--tol-eig 1e-6] [--tol-block 1e-6] [--json OUT]
      Check E (G1.5): REF = the archived r1 DFPT EVKs, TEST = the D2 EVKs. Each test k is matched to the reference k
      with k_t - k_r integer (k+G); eigenvalues compared for bands <= N; matrix elements through the gauge-invariant
      block norms ||h1[I,J]||_F over degenerate groups I, J (groups from the REFERENCE eigenvalues of all its bands,
      |de| < 1e-5 Ha, chained as cmp_routes.groups(); only groups lying wholly within bands <= N).
      blocknorm_rel = max over k, directions, (I, J) of | ||T[I,J]|| - ||R[I,J]|| | / max ||R[I,J]||.
      PASS = every k matched one to one (and nk = K if given), eig_max_abs_diff_nbs <= tol-eig, blocknorm_rel <= tol-block.
  python -I evk_block_cmp.py exact REF TEST [--nbs N] [--tol 1e-12] [--json OUT]
      P1 rank check (G1.5): the same states (identical k lists and nband); element by element
      h1_rel = max|dh1| / max|h1_ref| (complex modulus, per direction and overall, bands <= N or all) and
      eig_rel = max|de| / max|e_ref|. PASS = both <= tol (2-rank vs 1-rank wfk_ddk: expected exactly 0).
  python -I evk_block_cmp.py selftest
      Synthetic tests (numpy only; with h5py also the file reader and a number-by-number cross-check against
      cmp_routes.py cmp_evk on the same synthetic files). Last line SELFTEST PASS n/n or SELFTEST FAIL.

REF/TEST: a pattern with '{i}' for the reduced direction 1..3 (e.g. 'a2o_{i}_EVK.nc'), or three comma-separated names
(directions 1, 2, 3; e.g. 'ddk_xo_EVK.nc,ddk_yo_EVK.nc,ddk_zo_EVK.nc': DFPT rfdir 1 0 0 / 0 1 0 / 0 0 1 = reduced
directions 1 / 2 / 3, T2's mapping a2o_1/2/3 <-> ddk_x/y/z). ABINIT 10.0.3 EVK layout (h5py view of the netCDF-4 file):
h1_matrix_elements (nsppol, nkpt, mband, mband, 2) float64, eigenvalues (nsppol, nkpt, mband), reduced_coordinates_of_
kpoints (nkpt, 3). The last stdout line is 'EVK_MATCH PASS|FAIL ...' or 'EVK_EXACT PASS|FAIL ...'; exit 0 on PASS,
1 on FAIL, 2 on a usage or read error. Needs numpy and h5py (the VM env py; on the Pi a venv with h5py).
"""
import argparse
import json
import os
import sys
import time

import numpy as np

GROUP_TOL = 1e-5          # Ha, cmp_routes.groups()
K_TOL = 1e-6              # cmp_routes: sum |dd - round(dd)| < 1e-6


# ------------------------------------------------------------------ readers
class FileEVK:
    """Three EVK files (reduced directions 1, 2, 3) of one route, read slice by slice."""

    def __init__(self, spec):
        import h5py                     # noqa: PLC0415  (only the file reader needs it)
        names = spec.split(",") if "," in spec else [spec.format(i=i) for i in (1, 2, 3)]
        if len(names) != 3:
            raise ValueError(f"{spec}: need 3 files (directions 1, 2, 3), got {len(names)}")
        self.names = names
        self.f = [h5py.File(n, "r") for n in names]
        self.h = [f["h1_matrix_elements"] for f in self.f]
        shp = self.h[0].shape
        if len(shp) != 5 or shp[-1] != 2 or shp[2] != shp[3]:
            raise ValueError(f"{names[0]}: h1_matrix_elements shape {shp}, expected (nsppol, nk, nb, nb, 2)")
        for n, d in zip(names, self.h):
            if d.shape != shp:
                raise ValueError(f"{n}: h1 shape {d.shape} != {shp} of {names[0]}")
        self.eig = self.f[0]["eigenvalues"][...]
        self.kpts = self.f[0]["reduced_coordinates_of_kpoints"][...]
        for n, f in zip(names[1:], self.f[1:]):        # one WFK behind all three files: same k list and eigenvalues
            if not (np.array_equal(f["eigenvalues"][...], self.eig) and
                    np.array_equal(f["reduced_coordinates_of_kpoints"][...], self.kpts)):
                raise ValueError(f"{n}: eigenvalues or k list differ from {names[0]}")
        self.nsppol, self.nk, self.nb = shp[0], shp[1], shp[2]

    def block(self, c, s, k, nb):
        a = self.h[c][s, k, :nb, :nb, :]
        return a[..., 0] + 1j * a[..., 1]

    def close(self):
        for f in self.f:
            f.close()


class ArrayEVK:
    """The same interface over in-memory arrays (self-test): h (3, nsppol, nk, nb, nb) complex."""

    def __init__(self, h, eig, kpts, names=("array",) * 3):
        self.hc, self.eig, self.kpts, self.names = np.asarray(h), np.asarray(eig), np.asarray(kpts), list(names)
        self.nsppol, self.nk, self.nb = self.hc.shape[1], self.hc.shape[2], self.hc.shape[3]

    def block(self, c, s, k, nb):
        return self.hc[c, s, k, :nb, :nb]

    def close(self):
        pass


# ------------------------------------------------------------------ definitions shared with cmp_routes.py
def groups(e, tol=GROUP_TOL):
    """cmp_routes.groups(): consecutive bands chained while |e[b] - e[last of the current group]| < tol"""
    g, cur = [], [0]
    for b in range(1, len(e)):
        if abs(e[b] - e[cur[-1]]) < tol:
            cur.append(b)
        else:
            g.append(cur)
            cur = [b]
    g.append(cur)
    return g


def match_k(kr, kt):
    """index of the reference partner of every test k (k_t - k_r integer), number shifted by G, worst residual"""
    idx, shifted, resid, missing = [], 0, 0.0, []
    for it, k in enumerate(kt):
        dd = kr - k
        r = np.abs(dd - np.round(dd)).sum(1)
        j = int(np.argmin(r))
        if r[j] >= K_TOL:
            missing.append(it)
            idx.append(-1)
            continue
        resid = max(resid, float(r[j]))
        shifted += int(np.abs(dd[j]).max() > 1e-6)
        idx.append(j)
    return idx, shifted, resid, missing


def block_norms(m, starts):
    """Frobenius norms of the (group x group) blocks of the square matrix m (bands 0..starts-defined end)"""
    p = np.abs(m) ** 2
    return np.sqrt(np.add.reduceat(np.add.reduceat(p, starts, axis=0), starts, axis=1))


# ------------------------------------------------------------------ comparisons
def cmp_match(R, T, nbs, expect_nk=None, tol_eig=1e-6, tol_block=1e-6):
    t0 = time.time()
    nbs = nbs or min(R.nb, T.nb)
    out = dict(mode="match", ref=R.names, test=T.names, nband_ref=int(R.nb), nband_test=int(T.nb), nbs=int(nbs),
               nk_ref=int(R.nk), nk_test=int(T.nk), nsppol=int(R.nsppol),
               definitions="cmp_routes.py evk --match (k+G matching; eigenvalues bands <= nbs; block norms over "
                           "reference degenerate groups |de| < 1e-5 Ha wholly within bands <= nbs)",
               tol_eig_Ha=tol_eig, tol_block=tol_block, expect_nk=expect_nk)
    problems = []
    if nbs > min(R.nb, T.nb):
        problems.append(f"nbs {nbs} > min(nband) {min(R.nb, T.nb)}")
    if R.nsppol != T.nsppol:
        problems.append(f"nsppol {R.nsppol} vs {T.nsppol}")
    idx, shifted, resid, missing = match_k(R.kpts, T.kpts)
    good = [j for j in idx if j >= 0]
    one_to_one = len(set(good)) == len(good) == R.nk == T.nk and not missing
    out.update(k_matched=len(good), k_unmatched_test_indices=missing, k_one_to_one=bool(one_to_one),
               k_match_residual=resid, k_points_differing_by_G=shifted,
               k_order_identical=bool(idx == list(range(R.nk))))
    if not one_to_one:
        problems.append(f"k lists are not the same set: {len(good)} of {T.nk} test k matched, "
                        f"{len(set(good))} distinct, reference nk {R.nk}")
    if expect_nk is not None and not (R.nk == T.nk == expect_nk):
        problems.append(f"nk ref {R.nk} / test {T.nk}, expected {expect_nk}")
    if problems and (missing or nbs > min(R.nb, T.nb) or R.nsppol != T.nsppol):
        out.update(problems=problems, verdict="FAIL")
        return out
    nmin = min(R.nb, T.nb)
    de_nbs = de_all = 0.0
    worst_e = None
    num = den = 0.0
    worst = None
    ngroups, nblocks = [], 0
    for s in range(R.nsppol):
        for it, ir in enumerate(idx):
            er, et = R.eig[s, ir], T.eig[s, it]
            d = np.abs(et[:nbs] - er[:nbs])
            if d.max() > de_nbs:
                de_nbs = float(d.max())
                worst_e = dict(k=T.kpts[it].tolist(), band=int(np.argmax(d)) + 1)
            de_all = max(de_all, float(np.abs(et[:nmin] - er[:nmin]).max()))
            g_all = groups(er)
            if s == 0:
                ngroups.append(len(g_all))
            gs = [g for g in g_all if g[-1] < nbs]
            if not gs:
                continue
            end = gs[-1][-1] + 1
            starts = np.array([g[0] for g in gs])
            nblocks += len(gs) ** 2
            for c in range(3):
                fr = block_norms(R.block(c, s, ir, end), starts)
                ft = block_norms(T.block(c, s, it, end), starts)
                dif = np.abs(ft - fr)
                m = float(dif.max())
                if m > num:
                    i, j = np.unravel_index(int(np.argmax(dif)), dif.shape)
                    num = m
                    worst = dict(k=T.kpts[it].tolist(), direction=c + 1, I=[gs[i][0] + 1, gs[i][-1] + 1],
                                 J=[gs[j][0] + 1, gs[j][-1] + 1], ref_norm=float(fr[i, j]), test_norm=float(ft[i, j]))
                den = max(den, float(fr.max()))
    out.update(eig_max_abs_diff_nbs=de_nbs, eig_worst=worst_e, eig_max_abs_diff_min_nband=de_all,
               blocknorm_rel_nbs=(num / den if den > 0 else 0.0), blocknorm_max_abs_diff=num, blocknorm_ref_max=den,
               blocknorm_worst=worst, blocks_compared_per_direction=nblocks,
               degenerate_groups_per_k_min_max=[min(ngroups), max(ngroups)] if ngroups else None,
               seconds=round(time.time() - t0, 1))
    if de_nbs > tol_eig:
        problems.append(f"eigenvalues: max |de| {de_nbs:.3e} Ha > {tol_eig:g}")
    if out["blocknorm_rel_nbs"] > tol_block:
        problems.append(f"block norms: {out['blocknorm_rel_nbs']:.3e} > {tol_block:g}")
    out["problems"] = problems
    out["verdict"] = "PASS" if not problems else "FAIL"
    return out


def cmp_exact(R, T, nbs=None, tol=1e-12):
    t0 = time.time()
    out = dict(mode="exact", ref=R.names, test=T.names, nband_ref=int(R.nb), nband_test=int(T.nb), nk_ref=int(R.nk),
               nk_test=int(T.nk), tol=tol,
               definitions="cmp_routes.py evk default mode: same states, element by element; h1_rel = max|dh1| / "
                           "max|h1_ref| (complex modulus), eig_rel = max|de| / max|e_ref|")
    problems = []
    if (R.nsppol, R.nk) != (T.nsppol, T.nk) or (nbs is None and R.nb != T.nb):
        out.update(problems=[f"shapes differ: ref (nsppol, nk, nb) {(R.nsppol, R.nk, R.nb)}, "
                             f"test {(T.nsppol, T.nk, T.nb)}"], verdict="FAIL")
        return out
    nb = nbs or R.nb
    if nb > min(R.nb, T.nb):
        out.update(problems=[f"nbs {nb} > min(nband)"], verdict="FAIL")
        return out
    out["nbs"] = int(nb)
    dk = float(np.abs(R.kpts - T.kpts).max())
    out["max_dk"] = dk
    if dk > 1e-12:
        problems.append(f"k lists differ (max |dk| {dk:.3e})")
    dmax = [0.0] * 3
    hmax = [0.0] * 3
    for s in range(R.nsppol):
        for k in range(R.nk):
            for c in range(3):
                a, b = R.block(c, s, k, nb), T.block(c, s, k, nb)
                dmax[c] = max(dmax[c], float(np.abs(b - a).max()))
                hmax[c] = max(hmax[c], float(np.abs(a).max()))
    de = float(np.abs(T.eig[..., :nb] - R.eig[..., :nb]).max())
    emax = float(np.abs(R.eig[..., :nb]).max())
    out.update(h1_rel_per_dir=[d / h if h > 0 else d for d, h in zip(dmax, hmax)],
               h1_rel=(max(dmax) / max(hmax) if max(hmax) > 0 else max(dmax)), h1_max_abs=max(hmax),
               h1_max_abs_diff=max(dmax), eig_max_abs_diff=de, eig_rel=(de / emax if emax > 0 else de),
               identical=bool(max(dmax) == 0.0 and de == 0.0), seconds=round(time.time() - t0, 1))
    if out["h1_rel"] > tol:
        problems.append(f"h1: {out['h1_rel']:.3e} > {tol:g}")
    if out["eig_rel"] > tol:
        problems.append(f"eigenvalues: {out['eig_rel']:.3e} > {tol:g}")
    out["problems"] = problems
    out["verdict"] = "PASS" if not problems else "FAIL"
    return out


def summary_line(out):
    if out["mode"] == "match":
        return (f"EVK_MATCH {out['verdict']} k {out.get('k_matched')}/{out['nk_test']} (ref {out['nk_ref']}), nbs "
                f"{out['nbs']}, eig {out.get('eig_max_abs_diff_nbs', float('nan')):.3e} Ha (tol {out['tol_eig_Ha']:g}), "
                f"block norms {out.get('blocknorm_rel_nbs', float('nan')):.3e} (tol {out['tol_block']:g})"
                + (f"; {'; '.join(out['problems'])}" if out.get("problems") else ""))
    return (f"EVK_EXACT {out['verdict']} h1_rel {out.get('h1_rel', float('nan')):.3e}, eig_rel "
            f"{out.get('eig_rel', float('nan')):.3e} (tol {out['tol']:g}), identical {out.get('identical')}"
            + (f"; {'; '.join(out['problems'])}" if out.get("problems") else ""))


# ------------------------------------------------------------------ self-test
def _unitary(n, rng):
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return q * (np.diag(r) / np.abs(np.diag(r)))


def _synthetic(rng, nk=6, nb_full=18, nb_ref=12, nb_test=18):
    """'True' states: eigenvalues with degeneracies and Hermitian h1 per (direction, k) on nb_full bands. ref = the
    first nb_ref bands in one gauge, test = the first nb_test bands in another (random unitary inside each degenerate
    group, random phases otherwise), the test k list permuted and shifted by reciprocal-lattice vectors."""
    base = np.sort(rng.uniform(-1.0, 1.0, nb_full))
    # degenerate groups (0-based): 2-3, 5-7 (triplet), 8-9 (straddles nbs = 9), 13-14
    for a, b in ((2, 3), (5, 7), (8, 9), (13, 14)):
        if b < nb_full:
            base[a:b + 1] = base[a] + np.arange(b - a + 1) * 2e-7
    base = np.sort(base)
    kr = np.array([[i / nk, (i % 2) / 2, 0.0] for i in range(nk)])
    eig = np.array([base + 0.01 * i for i in range(nk)])[None]            # (1, nk, nb_full)
    H = rng.normal(size=(3, 1, nk, nb_full, nb_full)) + 1j * rng.normal(size=(3, 1, nk, nb_full, nb_full))
    H = H + np.conj(np.swapaxes(H, -1, -2))
    gauge = []
    for _ in range(2):
        U = np.zeros((nk, nb_full, nb_full), complex)
        for k in range(nk):
            for g in groups(eig[0, k]):
                U[k][np.ix_(g, g)] = _unitary(len(g), rng)
        gauge.append(U)

    def rot(U, nb):
        out = np.empty((3, 1, nk, nb, nb), complex)
        for c in range(3):
            for k in range(nk):
                u = U[k][:nb, :nb]
                out[c, 0, k] = np.conj(u.T) @ H[c, 0, k][:nb, :nb] @ u
        return out

    # the gauge must not mix across the ref's top band: groups are wholly inside the first nb_ref bands by
    # construction (no degenerate group crosses index nb_ref - 1 / nb_ref)
    href = rot(gauge[0], nb_ref)
    htst = rot(gauge[1], nb_test)
    perm = rng.permutation(nk)
    G = rng.integers(-1, 2, size=(nk, 3))
    kt = kr[perm] + G
    ref = ArrayEVK(href, eig[..., :nb_ref], kr, ["ref"] * 3)
    tst = ArrayEVK(htst[:, :, perm], eig[:, perm, :nb_test], kt, ["test"] * 3)
    return ref, tst, perm


def _naive_blocknorm(R, T, nbs):
    """cmp_routes.cmp_evk's loop (per group pair, np.linalg.norm), on the reader interface"""
    idx, _, _, _ = match_k(R.kpts, T.kpts)
    num = den = 0.0
    for it, ir in enumerate(idx):
        gs = [g for g in groups(R.eig[0, ir]) if g[-1] < nbs]
        hr = [R.block(c, 0, ir, R.nb) for c in range(3)]
        ht = [T.block(c, 0, it, T.nb) for c in range(3)]
        for I in gs:
            for J in gs:
                fr = np.array([np.linalg.norm(hr[c][np.ix_(I, J)]) for c in range(3)])
                ft = np.array([np.linalg.norm(ht[c][np.ix_(I, J)]) for c in range(3)])
                num = max(num, float(np.abs(ft - fr).max()))
                den = max(den, float(fr.max()))
    return num / den


def _write_h5(path_pattern, E):
    import h5py                         # noqa: PLC0415
    for c in range(3):
        with h5py.File(path_pattern.format(i=c + 1), "w") as f:
            a = np.stack([E.hc[c].real, E.hc[c].imag], axis=-1)
            f.create_dataset("h1_matrix_elements", data=a)
            f.create_dataset("eigenvalues", data=E.eig)
            f.create_dataset("reduced_coordinates_of_kpoints", data=E.kpts)


def selftest():
    rng = np.random.default_rng(20261124)
    res = []

    def check(name, ok, info=""):
        res.append(bool(ok))
        print(f"{'ok  ' if ok else 'FAIL'} {name}{': ' + info if info else ''}")

    R, T, perm = _synthetic(rng)
    nbs = 9                                         # group 8-9 straddles nbs -> excluded
    # 1 identical
    o = cmp_match(R, R, nbs, expect_nk=6)
    check("match identical", o["verdict"] == "PASS" and o["blocknorm_rel_nbs"] == 0 and o["eig_max_abs_diff_nbs"] == 0)
    o = cmp_exact(R, R)
    check("exact identical", o["verdict"] == "PASS" and o["identical"])
    # 2 regauged, permuted, G-shifted, different nband
    o = cmp_match(R, T, nbs, expect_nk=6)
    check("match regauged+permuted+G-shifted, nband 12 vs 18", o["verdict"] == "PASS" and o["blocknorm_rel_nbs"] < 1e-13
          and o["k_points_differing_by_G"] > 0 and not o["k_order_identical"],
          f"block {o['blocknorm_rel_nbs']:.2e}, G-shifted {o['k_points_differing_by_G']}")
    o = cmp_exact(R, T)
    check("exact refuses different k lists / nband", o["verdict"] == "FAIL")
    # 3 vectorised block norms = cmp_routes' per-group loop, on a perturbed test set
    Tp = ArrayEVK(T.hc.copy(), T.eig, T.kpts)
    Tp.hc[1, 0, 2, 0, 4] *= 1 + 3e-6
    Tp.hc[1, 0, 2, 4, 0] = np.conj(Tp.hc[1, 0, 2, 0, 4])
    o = cmp_match(R, Tp, nbs)
    nv = _naive_blocknorm(R, Tp, nbs)
    check("vectorised = per-group loop (perturbed)", abs(o["blocknorm_rel_nbs"] - nv) <= 1e-12 * max(nv, 1e-300),
          f"{o['blocknorm_rel_nbs']:.6e} vs {nv:.6e}")
    # 4 perturbation detection: 1e-5 FAIL, 1e-8 PASS (relative to the largest block norm)
    for amp, want in ((1e-5, "FAIL"), (1e-8, "PASS")):
        Tq = ArrayEVK(T.hc.copy(), T.eig, T.kpts)
        k = int(np.where(perm == 1)[0][0])         # test index of reference k 1
        Tq.hc[0, 0, k, 0, 1] += amp * o["blocknorm_ref_max"]
        Tq.hc[0, 0, k, 1, 0] += amp * o["blocknorm_ref_max"]
        oq = cmp_match(R, Tq, nbs)
        check(f"block perturbation {amp:g} -> {want}", oq["verdict"] == want, f"{oq['blocknorm_rel_nbs']:.2e}")
    # 5 a perturbation inside the straddling group (bands 9-10, 1-based) is outside the check
    Ts = ArrayEVK(T.hc.copy(), T.eig, T.kpts)
    Ts.hc[2, 0, 0, 8, 9] += 1.0
    Ts.hc[2, 0, 0, 9, 8] += 1.0
    os_ = cmp_match(R, Ts, nbs)
    check("straddling group excluded (as cmp_routes)", os_["verdict"] == "PASS" and os_["blocknorm_rel_nbs"] < 1e-13)
    # 6 eigenvalues: 2e-6 FAIL, 5e-7 PASS (band 1, nondegenerate)
    for de, want in ((2e-6, "FAIL"), (5e-7, "PASS")):
        e = T.eig.copy()
        e[0, 3, 0] += de
        oe = cmp_match(R, ArrayEVK(T.hc, e, T.kpts), nbs)
        check(f"eigenvalue shift {de:g} Ha -> {want}", oe["verdict"] == want, f"{oe['eig_max_abs_diff_nbs']:.2e}")
    # 7 a missing k
    Tm = ArrayEVK(T.hc[:, :, 1:], T.eig[:, 1:], T.kpts[1:])
    check("missing k -> FAIL", cmp_match(R, Tm, nbs)["verdict"] == "FAIL")
    om = cmp_match(R, R, nbs, expect_nk=84)
    check("expect_nk mismatch -> FAIL", om["verdict"] == "FAIL")
    # 8 exact mode thresholds
    for rel, want in ((1e-11, "FAIL"), (1e-13, "PASS")):
        Rx = ArrayEVK(R.hc.copy(), R.eig, R.kpts)
        mx = float(np.abs(R.hc).max())
        Rx.hc[2, 0, 4, 3, 7] += rel * mx
        ox = cmp_exact(R, Rx, tol=1e-12)
        check(f"exact h1 perturbation {rel:g} -> {want}", ox["verdict"] == want, f"{ox['h1_rel']:.2e}")
    e = R.eig.copy()
    e[0, 0, 5] *= 1 + 1e-11
    check("exact eigenvalue perturbation 1e-11 -> FAIL", cmp_exact(R, ArrayEVK(R.hc, e, R.kpts))["verdict"] == "FAIL")
    # 9 files: the h5py reader and cmp_routes.py on the same files
    try:
        import h5py  # noqa: F401,PLC0415
        have_h5 = True
    except ImportError:
        have_h5 = False
        print("skip file tests: h5py not importable here (the VM env py has it)")
    if have_h5:
        import importlib.util                          # noqa: PLC0415
        import tempfile                                # noqa: PLC0415
        here = os.path.dirname(os.path.abspath(__file__))
        cr_path = os.path.join(here, "..", "validation", "optic_wfk_route", "cmp_routes.py")
        spec = importlib.util.spec_from_file_location("cmp_routes", cr_path)
        cr = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cr)
        with tempfile.TemporaryDirectory() as d:
            # same nband in both sets (cmp_routes' eig_max_abs_diff_all needs it), regauged and G-shifted
            R2, T2, _ = _synthetic(np.random.default_rng(7), nb_full=14, nb_ref=12, nb_test=12)
            T2.hc[0, 0, 1, 0, 1] += 2e-6
            T2.hc[0, 0, 1, 1, 0] += 2e-6
            T2.eig = T2.eig.copy()
            T2.eig[0, 2, 1] += 3e-9
            _write_h5(os.path.join(d, "r_{i}_EVK.nc"), R2)
            _write_h5(os.path.join(d, "t_{i}_EVK.nc"), T2)
            FR, FT = FileEVK(os.path.join(d, "r_{i}_EVK.nc")), FileEVK(os.path.join(d, "t_{i}_EVK.nc"))
            mine = cmp_match(FR, FT, 9)
            ns = argparse.Namespace(ref=os.path.join(d, "r_{i}_EVK.nc"), test=os.path.join(d, "t_{i}_EVK.nc"), nbs=9,
                                    match=True)
            theirs = cr.cmp_evk(ns)
            keys = ("eig_max_abs_diff_nbs", "blocknorm_rel_nbs", "k_points_differing_by_G", "k_order_identical",
                    "k_match_residual", "degenerate_groups_per_k_min_max")
            # numbers agree to rounding: the block-norm figure is a difference of nearly equal norms, so it is
            # compared on the scale of the largest norm (1e-13), the rest to 1e-12 relative
            tol = {"blocknorm_rel_nbs": dict(rtol=1e-6, atol=1e-13)}
            same = all(np.allclose(mine[k], theirs[k], **tol.get(k, dict(rtol=1e-12, atol=0)))
                       if not isinstance(theirs[k], bool) else mine[k] == theirs[k] for k in keys)
            check("file reader: match = cmp_routes.cmp_evk --match", same,
                  ", ".join(f"{k} {mine[k]} / {theirs[k]}" for k in keys[:2]))
            # different nband through files
            _write_h5(os.path.join(d, "t18_{i}_EVK.nc"), T)
            _write_h5(os.path.join(d, "r12_{i}_EVK.nc"), R)
            o18 = cmp_match(FileEVK(os.path.join(d, "r12_{i}_EVK.nc")), FileEVK(os.path.join(d, "t18_{i}_EVK.nc")), 9,
                            expect_nk=6)
            check("file reader: nband 12 vs 18 regauged -> PASS", o18["verdict"] == "PASS" and
                  o18["blocknorm_rel_nbs"] < 1e-13, f"{o18['blocknorm_rel_nbs']:.2e}")
            # exact mode vs cmp_routes default mode
            Rx = ArrayEVK(R2.hc.copy(), R2.eig.copy(), R2.kpts)
            Rx.hc[1, 0, 3, 2, 5] += 1e-9
            Rx.eig[0, 4, 6] += 1e-10
            _write_h5(os.path.join(d, "x_{i}_EVK.nc"), Rx)
            mx = cmp_exact(FR, FileEVK(os.path.join(d, "x_{i}_EVK.nc")))
            tx = cr.cmp_evk(argparse.Namespace(ref=os.path.join(d, "r_{i}_EVK.nc"), test=os.path.join(d, "x_{i}_EVK.nc"),
                                               nbs=None, match=False))
            ok = (np.isclose(mx["h1_rel"], tx["h1_rel_all_bands"], rtol=1e-12, atol=0) and
                  np.isclose(mx["eig_max_abs_diff"], tx["eig_max_abs_diff_all"], rtol=1e-12, atol=0))
            check("file reader: exact = cmp_routes.cmp_evk default", ok,
                  f"h1 {mx['h1_rel']:.6e} / {tx['h1_rel_all_bands']:.6e}, eig {mx['eig_max_abs_diff']:.3e} / "
                  f"{tx['eig_max_abs_diff_all']:.3e}")
            # a direction file with another k list is refused
            bad = ArrayEVK(R2.hc, R2.eig, R2.kpts + 0.5)
            _write_h5(os.path.join(d, "b_{i}_EVK.nc"), bad)
            names = ",".join([os.path.join(d, "r_1_EVK.nc"), os.path.join(d, "b_2_EVK.nc"), os.path.join(d, "r_3_EVK.nc")])
            try:
                FileEVK(names)
                refused = False
            except ValueError:
                refused = True
            check("file reader: mixed k lists across directions refused", refused)
    n_ok = sum(res)
    print(f"SELFTEST {'PASS' if all(res) else 'FAIL'} {n_ok}/{len(res)}")
    return 0 if all(res) else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="mode", required=True)
    m = sub.add_parser("match")
    m.add_argument("ref")
    m.add_argument("test")
    m.add_argument("--nbs", type=int, required=True)
    m.add_argument("--expect-nk", type=int)
    m.add_argument("--tol-eig", type=float, default=1e-6)
    m.add_argument("--tol-block", type=float, default=1e-6)
    m.add_argument("--json")
    x = sub.add_parser("exact")
    x.add_argument("ref")
    x.add_argument("test")
    x.add_argument("--nbs", type=int)
    x.add_argument("--tol", type=float, default=1e-12)
    x.add_argument("--json")
    sub.add_parser("selftest")
    a = ap.parse_args(argv)
    if a.mode == "selftest":
        return selftest()
    try:
        R, T = FileEVK(a.ref), FileEVK(a.test)
    except (OSError, ValueError, KeyError) as e:
        print(f"EVK_{a.mode.upper()} FAIL read error: {e}")
        return 2
    out = (cmp_match(R, T, a.nbs, a.expect_nk, a.tol_eig, a.tol_block) if a.mode == "match"
           else cmp_exact(R, T, a.nbs, a.tol))
    R.close()
    T.close()
    s = json.dumps(out, indent=1, default=float)
    if a.json:
        with open(a.json, "w") as f:
            f.write(s + "\n")
    print(s)
    print(summary_line(out))
    return 0 if out["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
