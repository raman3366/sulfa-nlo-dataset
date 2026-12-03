#!/usr/bin/env python3
"""cpks_prod.py = the gate script analysis/pyscf_cpks_validation_20261120/cpks_ff_validate.py (md5 0693a55d) plus three
opt-in flags for the production design analysis/pyscf_prod_20261126/DESIGN.md (sections 5, 9, 11; tests T6, T7, TD-4):
  --mm-radius R   Gaussian-smeared MM charges of radius R (A) via pyscf.qmmm.mm_charge(..., radii=R) (T7, M8);
                  charge density exp(-r^2/R^2) (PySCF zeta = 1/R^2); 0 = point charges (default, = the gate)
  --no-df         conventional 4-index integrals instead of density fitting (T6, M9); default off (= the gate)
  --auxbasis X    DF auxiliary basis: a PySCF basis name, or 'etb' = pyscf.df.addons.aug_etb(mol) (the even-tempered set
                  PySCF generates when no JKFIT exists; TD-4 control); default none (= the gate: PySCF default)
With all three off the code path is the gate's, line for line (regression V2). --freqs (dynamic alpha) is not
implemented: OD-11 = D0 (static only).

Gate docstring:
Static alpha/beta of the embedded SA_NO3 cation: CPKS routes vs fully numerical finite field (DESIGN.md 4-7).

Routes (all static, atomic units, crystal Cartesian frame, origin = centre of nuclear charge of the QM cation):
  alpha_CPKS : pyscf-properties 0.1.0 Polarizability.polarizability() (checked against our own CPKS solve + residual)
  beta_A0    : pyscf-properties 0.1.0 hyper_polarizability() = 2n+1 formula WITHOUT the XC third-derivative term
  beta_A     : beta_A0 - E3_xc,  E3_xc = sum_g w k_xc[a,b,c] rho^x_a rho^y_b rho^z_c (GGA: rho, grad rho)
  beta_B     : central finite differences of alpha_CPKS at +-h e_k (h = fd steps), Richardson
  FF         : dipoles in finite fields: axial +-h e_j (axial steps), pairs (+-h e_j +-h e_k) (pair steps), Richardson
Run with the pyscf-properties venv:  /data/venvs/pyscfprop_20261120/bin/python cpks_ff_validate.py --help
"""
import argparse, hashlib, json, os, platform, sys, time, warnings
warnings.filterwarnings("ignore", message=".*under testing.*")
import numpy as np
import pyscf
from pyscf import gto, dft, scf, lib, qmmm
from pyscf.scf import cphf
from pyscf.prop.polarizability import rhf as polrhf          # pyscf-properties 0.1.0

AU2A3 = 0.1481847096          # alpha: a.u. -> A^3
AU2ESU_BETA = 8.639418e-33    # beta: a.u. -> esu
T0 = time.time()


def log(*a):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')} +{time.time() - T0:7.0f}s]", *a, flush=True)


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def floats(s):
    return [float(x) for x in s.split(",") if x.strip()]


# ----------------------------------------------------------------------------------------------- setup
def build(a, cl):
    mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(cl["qm"]["symbols"], cl["qm"]["positions_A"])],
                unit="Angstrom", charge=int(cl["qm"]["charge"]), spin=0, basis=a.basis, verbose=0,
                max_memory=a.max_memory)
    if a.xc.lower() == "hf":
        mf = scf.RHF(mol)
    else:
        mf = dft.RKS(mol)
        mf.xc = a.xc
        mf.grids.level = a.grid_level
    if not a.no_df:
        if a.auxbasis is None:
            mf = mf.density_fit()
        elif a.auxbasis.lower() == "etb":
            from pyscf.df import addons as dfaddons
            mf = mf.density_fit(auxbasis=dfaddons.aug_etb(mol))
        else:
            mf = mf.density_fit(auxbasis=a.auxbasis)
    if a.embed == "pc":
        if a.mm_radius > 0:
            P = np.array(cl["mm"]["positions_A"])
            mf = qmmm.mm_charge(mf, P, np.array(cl["mm"]["charges"]), radii=np.full(len(P), a.mm_radius),
                                unit="Angstrom")
        else:
            mf = qmmm.mm_charge(mf, np.array(cl["mm"]["positions_A"]), np.array(cl["mm"]["charges"]), unit="Angstrom")
    elif a.embed == "pcm":
        mf = mf.PCM()
        mf.with_solvent.method = "IEF-PCM"
        mf.with_solvent.eps = a.pcm_eps
        mf.with_solvent.equilibrium_solvation = True     # static field: solvent fully relaxed, also in the response
    mf.conv_tol = a.conv_tol
    mf.conv_tol_grad = a.conv_tol_grad
    mf.max_cycle = 200
    mf.max_memory = a.max_memory
    mf.verbose = 0
    return mol, mf


def dipole(mol, dm, O, r_ao):
    Z = mol.atom_charges()
    return np.einsum("i,ix->x", Z, mol.atom_coords() - O) - np.einsum("xij,ji->x", r_ao, dm)


def my_cpks(mf, r_ao, tol, max_cycle):
    """CPKS for h1 = r (same equations as pyscf-properties); returns alpha, dm1 (AO, d D / d lambda), residual."""
    mo_e, C, occ = mf.mo_energy, mf.mo_coeff, mf.mo_occ
    o = occ > 0
    orbo = C[:, o]
    nmo, nocc = C.shape[1], orbo.shape[1]
    h1 = lib.einsum("xpq,pi,qj->xij", r_ao, C, orbo)
    pol = polrhf.Polarizability(mf)
    vind = pol.gen_vind(mf, C, occ)
    mo1, e1 = cphf.solve(vind, mo_e, occ, h1, np.zeros_like(h1), max_cycle, tol)
    e2 = np.einsum("xpi,ypi->xy", h1, mo1)
    alpha = -2 * (e2 + e2.T)
    v = vind(mo1).reshape(3, nmo, nocc)
    eai = mo_e[~o][:, None] - mo_e[o][None, :]
    resid = eai[None] * mo1[:, ~o] + v[:, ~o] + h1[:, ~o]
    mo1_ao = lib.einsum("xqi,pq->xpi", mo1, C)
    dm1 = lib.einsum("xpi,qi->xpq", mo1_ao, orbo) * 2
    dm1 = dm1 + dm1.transpose(0, 2, 1)
    return alpha, dm1, float(np.abs(resid).max())


def kxc_term(mf, dm1):
    """E3_xc[x,y,z] = int k_xc rho^x rho^y rho^z (semilocal part of the functional; exact exchange has none)."""
    ni, mol, grids = mf._numint, mf.mol, mf.grids
    xctype = ni._xc_type(mf.xc)
    if xctype not in ("LDA", "GGA"):
        raise SystemExit(f"kxc term implemented for LDA/GGA only, got {xctype}")
    deriv = 0 if xctype == "LDA" else 1
    dm0 = mf.make_rdm1()
    e3 = np.zeros((3, 3, 3))
    for ao, mask, weight, coords in ni.block_loop(mol, grids, mol.nao, deriv, max_memory=0.5 * mf.max_memory):
        rho0 = ni.eval_rho(mol, ao, dm0, mask, xctype, hermi=1)
        kxc = ni.eval_xc_eff(mf.xc, rho0, deriv=3, xctype=xctype)[3]
        r1 = np.array([ni.eval_rho(mol, ao, d, mask, xctype, hermi=1) for d in dm1])
        if xctype == "LDA":
            r1 = r1[:, None, :]
            kxc = kxc.reshape(1, 1, 1, -1)
        e3 += np.einsum("abcg,xag,ybg,zcg->xyz", kxc, r1 * weight, r1, r1, optimize=True)
    return e3


# ----------------------------------------------------------------------------------------------- analysis
def rich(x_h, x_2h):
    return (4 * x_h - x_2h) / 3


def bvec(b):
    return (np.einsum("ijj->i", b) + np.einsum("jij->i", b) + np.einsum("jji->i", b)) / 3


def alpha_summary(al):
    w = np.linalg.eigvalsh(0.5 * (al + al.T))
    return {"tensor_au": al.tolist(), "iso_au": float(np.trace(al) / 3), "iso_A3": float(np.trace(al) / 3 * AU2A3),
            "principal_au": w.tolist(),
            "aniso_au": float(np.sqrt(((w[0] - w[1]) ** 2 + (w[1] - w[2]) ** 2 + (w[2] - w[0]) ** 2) / 2))}


def beta_summary(b, mu0):
    v = bvec(b)
    return {"tensor_au": b.tolist(), "beta_vec_au": v.tolist(), "beta_vec_norm_au": float(np.linalg.norm(v)),
            "beta_vec_norm_esu": float(np.linalg.norm(v) * AU2ESU_BETA), "frobenius_au": float(np.linalg.norm(b)),
            "max_abs_component_au": float(np.abs(b).max()),
            "beta_par_au_info_only_origin_dependent": float(v @ mu0 / np.linalg.norm(mu0))}


def alpha_metrics(x, ref):
    d = x - ref
    m = {"diag_rel_max": float(np.max(np.abs(np.diag(d)) / np.abs(np.diag(ref)))),
         "iso_rel": float(abs(np.trace(d)) / abs(np.trace(ref))),
         "all_abs_max_over_max_ref": float(np.abs(d).max() / np.abs(ref).max())}
    m["pass"] = bool(m["diag_rel_max"] <= 0.005 and m["iso_rel"] <= 0.005 and m["all_abs_max_over_max_ref"] <= 0.005)
    return m


def beta_metrics(x, ref):
    mx = np.abs(ref).max()
    d = x - ref
    vx, vr = bvec(x), bvec(ref)
    key = np.abs(ref) >= 0.1 * mx
    m = {"frob_rel": float(np.linalg.norm(d) / np.linalg.norm(ref)),
         "beta_vec_norm_rel": float(abs(np.linalg.norm(vx) - np.linalg.norm(vr)) / np.linalg.norm(vr)),
         "beta_vec_comp_max_over_norm": float(np.abs(vx - vr).max() / np.linalg.norm(vr)),
         "n_key_components": int(key.sum()),
         "key_rel_max": float((np.abs(d)[key] / np.abs(ref)[key]).max()),
         "other_abs_max_over_max_ref": float(np.abs(d)[~key].max() / mx) if (~key).any() else 0.0}
    m["pass"] = bool(m["frob_rel"] <= 0.02 and m["beta_vec_norm_rel"] <= 0.02 and
                     m["beta_vec_comp_max_over_norm"] <= 0.03 and m["key_rel_max"] <= 0.03 and
                     m["other_abs_max_over_max_ref"] <= 0.01)
    return m


# ----------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cluster", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--basis", default="aug-cc-pvdz")
    ap.add_argument("--xc", default="camb3lyp", help="libxc/PySCF name, or 'hf'")
    ap.add_argument("--grid-level", type=int, default=5)
    ap.add_argument("--embed", choices=["pc", "none", "pcm"], default="pc")
    ap.add_argument("--pcm-eps", type=float, default=0.0)
    ap.add_argument("--uniform-field", default="0,0,0", help="static uniform field (a.u.) added in every SCF")
    ap.add_argument("--ff", action="store_true", help="run the fully numerical finite-field reference")
    ap.add_argument("--cpks-fd", action="store_true", help="beta_B: finite differences of CPKS alpha")
    ap.add_argument("--axial-steps", default="0.0005,0.001,0.002")
    ap.add_argument("--pair-steps", default="0.001,0.002")
    ap.add_argument("--fd-steps", default="0.001,0.002")
    ap.add_argument("--conv-tol", type=float, default=1e-12)
    ap.add_argument("--conv-tol-grad", type=float, default=1e-8)
    ap.add_argument("--cphf-tol", type=float, default=1e-10)
    ap.add_argument("--cphf-max-cycle", type=int, default=100)
    ap.add_argument("--max-memory", type=int, default=4500)
    ap.add_argument("--label", default="")
    ap.add_argument("--mm-radius", type=float, default=0.0, help="Gaussian MM charge radius (A); 0 = point charges")
    ap.add_argument("--no-df", action="store_true", help="conventional integrals instead of density fitting")
    ap.add_argument("--auxbasis", default=None, help="DF auxbasis name, or 'etb' (PySCF even-tempered generator)")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    cl = json.load(open(a.cluster))
    F0 = np.array(floats(a.uniform_field))
    ax_steps, pr_steps, fd_steps = floats(a.axial_steps), floats(a.pair_steps), floats(a.fd_steps)
    is_hf = a.xc.lower() == "hf"

    meta = {"label": a.label, "args": vars(a), "cluster": {"path": a.cluster, "md5": md5(a.cluster)},
            "geometry_source": cl["sources"]["relax_out"], "frame": cl["frame"],
            "script": {"path": os.path.abspath(__file__), "md5": md5(__file__)},
            "versions": {"pyscf": pyscf.__version__, "numpy": np.__version__, "python": platform.python_version(),
                         "pyscf_properties": "0.1.0 (pip --no-deps, venv /data/venvs/pyscfprop_20261120)",
                         "polarizability_module": polrhf.__file__},
            "host": platform.node(), "omp_threads": lib.num_threads(), "start": time.strftime("%Y-%m-%d %H:%M:%S")}
    log("start", json.dumps({k: meta[k] for k in ("label", "versions", "omp_threads")}))
    log("args", json.dumps(vars(a)))

    mol, mf = build(a, cl)
    Z = mol.atom_charges()
    O = Z @ mol.atom_coords() / Z.sum()
    with mol.with_common_orig(O):
        r_ao = mol.intor_symmetric("int1e_r", comp=3)
    log(f"mol: natm {mol.natm} nao {mol.nao} nelec {mol.nelectron} charge {mol.charge}; embed {a.embed} "
        f"({len(cl['mm']['charges']) if a.embed == 'pc' else 0} point charges); xc {a.xc}; basis {a.basis}")

    h0 = mf.get_hcore()

    def set_field(F):
        Ft = F0 + np.asarray(F, float)
        mf.get_hcore = lambda *args, **kw: h0 + np.einsum("x,xij->ij", Ft, r_ao)

    res = {"meta": meta, "origin_bohr": O.tolist(), "uniform_field_au": F0.tolist()}
    out_json = os.path.join(a.outdir, "results.json")

    def dump():
        json.dump(res, open(out_json, "w"), indent=1)

    # --- zero perturbation
    set_field([0, 0, 0])
    t = time.time()
    mf.kernel()
    if not mf.converged:
        raise SystemExit("SCF0 not converged")
    dm0 = mf.make_rdm1()
    mu0 = dipole(mol, dm0, O, r_ao)
    nocc = mol.nelectron // 2
    scf0 = {"e_tot": float(mf.e_tot), "converged": bool(mf.converged), "cycles": getattr(mf, "cycles", None),
            "sec": round(time.time() - t, 1), "mu0_au_about_nuclear_charge_centre": mu0.tolist(),
            "homo_eV": float(mf.mo_energy[nocc - 1] * 27.211386), "lumo_eV": float(mf.mo_energy[nocc] * 27.211386),
            "nao": int(mol.nao)}
    if not is_hf:
        scf0["grid_points"] = int(mf.grids.weights.size)
    if hasattr(mf, "with_df") and getattr(mf.with_df, "auxmol", None) is not None:
        from pyscf.df import addons as dfaddons
        scf0["auxbasis_naux"] = int(mf.with_df.auxmol.nao)
        aux = mf.with_df.auxbasis or dfaddons.make_auxbasis(mol)
        scf0["auxbasis"] = ({k: (v if isinstance(v, str) else "generated") for k, v in aux.items()}
                            if isinstance(aux, dict) else str(aux))
    res["scf0"] = scf0
    log("SCF0", json.dumps(scf0))
    dump()

    t = time.time()
    pol = polrhf.Polarizability(mf)
    pol.conv_tol, pol.max_cycle_cphf, pol.verbose = a.cphf_tol, a.cphf_max_cycle, 0
    alpha_pkg = pol.polarizability()
    t_alpha_pkg = time.time() - t
    t = time.time()
    alpha_my, dm1, resid0 = my_cpks(mf, r_ao, a.cphf_tol, a.cphf_max_cycle)
    t_cpks = time.time() - t
    t = time.time()
    beta_pkg = pol.hyper_polarizability()
    t_beta_pkg = time.time() - t
    t = time.time()
    e3xc = np.zeros((3, 3, 3)) if is_hf else kxc_term(mf, dm1)
    t_kxc = time.time() - t
    beta_A = beta_pkg - e3xc
    res["cpks"] = {"alpha_pkg": alpha_summary(alpha_pkg), "alpha_own_solve_max_abs_diff_vs_pkg": float(
        np.abs(alpha_my - alpha_pkg).max()), "cpks_residual_max_abs": resid0,
        "beta_A0_pkg_no_kxc": beta_summary(beta_pkg, mu0), "E3_xc_tensor_au": e3xc.tolist(),
        "E3_xc_frob_over_beta_A_frob": float(np.linalg.norm(e3xc) / np.linalg.norm(beta_A)),
        "beta_A": beta_summary(beta_A, mu0),
        "beta_A_perm_asym_max_over_max": float(max(np.abs(beta_A - beta_A.transpose(p)).max() for p in
                                                   [(1, 0, 2), (2, 1, 0), (0, 2, 1)]) / np.abs(beta_A).max()),
        "sec": {"alpha_pkg": round(t_alpha_pkg, 1), "own_cpks": round(t_cpks, 1), "beta_pkg": round(t_beta_pkg, 1),
                "kxc": round(t_kxc, 1)}}
    log("CPKS alpha iso %.6f au; |beta_A_vec| %.4f au; |beta_A0_vec| %.4f au; resid %.2e; own-vs-pkg %.2e; sec %s" % (
        res["cpks"]["alpha_pkg"]["iso_au"], res["cpks"]["beta_A"]["beta_vec_norm_au"],
        res["cpks"]["beta_A0_pkg_no_kxc"]["beta_vec_norm_au"], resid0,
        res["cpks"]["alpha_own_solve_max_abs_diff_vs_pkg"], res["cpks"]["sec"]))
    dump()

    # --- field points
    pts = {}
    if a.ff:
        for h in ax_steps:
            for j in range(3):
                for s in (1, -1):
                    pts[f"ax_{j}_{s:+d}_{h:g}"] = (j, s, h, None, None)
        for h in pr_steps:
            for j in range(3):
                for k in range(j + 1, 3):
                    for sj in (1, -1):
                        for sk in (1, -1):
                            pts[f"pr_{j}{k}_{sj:+d}{sk:+d}_{h:g}"] = (j, sj, h, k, sk)
    if a.cpks_fd:
        for h in fd_steps:
            for j in range(3):
                for s in (1, -1):
                    pts.setdefault(f"ax_{j}_{s:+d}_{h:g}", (j, s, h, None, None))
    ck = os.path.join(a.outdir, "points.jsonl")
    done = {}
    if os.path.exists(ck):
        for l in open(ck):
            if l.strip():
                d = json.loads(l)
                done[d["key"]] = d
        log(f"checkpoint: {len(done)} points already done")
    log(f"{len(pts)} field points ({sum(1 for k in pts if k not in done)} to run)")
    for n, (key, (j, s, h, k, sk)) in enumerate(pts.items()):
        need_cpks = a.cpks_fd and k is None and any(abs(h - x) < 1e-12 for x in fd_steps)
        if key in done and (not need_cpks or "alpha_cpks" in done[key]):
            continue
        F = np.zeros(3)
        F[j] = s * h
        if k is not None:
            F[k] = sk * h
        set_field(F)
        t = time.time()
        mf.kernel(dm0=dm0)
        rec = {"key": key, "F": F.tolist(), "converged": bool(mf.converged), "cycles": getattr(mf, "cycles", None),
               "e_tot": float(mf.e_tot), "mu": dipole(mol, mf.make_rdm1(), O, r_ao).tolist(),
               "sec_scf": round(time.time() - t, 1)}
        if need_cpks:
            t = time.time()
            al, _, rr = my_cpks(mf, r_ao, a.cphf_tol, a.cphf_max_cycle)
            rec.update(alpha_cpks=al.tolist(), cpks_resid=rr, sec_cpks=round(time.time() - t, 1))
        with open(ck, "a") as f:
            f.write(json.dumps(rec) + "\n")
        done[key] = rec
        log(f"point {n + 1}/{len(pts)} {key} conv {rec['converged']} cycles {rec['cycles']} "
            f"scf {rec['sec_scf']} s" + (f" cpks {rec['sec_cpks']} s resid {rec['cpks_resid']:.1e}" if need_cpks else ""))
    set_field([0, 0, 0])

    mu = lambda key: np.array(done[key]["mu"])
    res["field_points"] = {"n": len(pts), "all_converged": all(done[k]["converged"] for k in pts),
                           "max_cycles": max([done[k]["cycles"] or 0 for k in pts], default=0),
                           "mean_sec_scf": float(np.mean([done[k]["sec_scf"] for k in pts])) if pts else None}
    if a.cpks_fd:
        al = lambda key: np.array(done[key]["alpha_cpks"])

        def betaB(h):
            b = np.zeros((3, 3, 3))
            for kk in range(3):
                b[:, :, kk] = (al(f"ax_{kk}_+1_{h:g}") - al(f"ax_{kk}_-1_{h:g}")) / (2 * h)
            return b
        bB = {f"{h:g}": betaB(h) for h in fd_steps}
        beta_B = rich(bB[f"{fd_steps[0]:g}"], bB[f"{fd_steps[1]:g}"])
        res["beta_B"] = beta_summary(beta_B, mu0)
        res["beta_B"]["per_step"] = {k: v.tolist() for k, v in bB.items()}
        res["beta_B"]["perm_asym_ik_max_over_max"] = float(np.abs(beta_B - beta_B.transpose(2, 1, 0)).max()
                                                           / np.abs(beta_B).max())
        res["beta_B"]["cpks_resid_max"] = float(max(done[k]["cpks_resid"] for k in done if "cpks_resid" in done[k]))
    if a.ff:
        def alpha_ff(h):
            x = np.zeros((3, 3))
            for jj in range(3):
                x[:, jj] = (mu(f"ax_{jj}_+1_{h:g}") - mu(f"ax_{jj}_-1_{h:g}")) / (2 * h)
            return x

        def beta_ff(h, with_pairs=True):
            b = np.full((3, 3, 3), np.nan)
            for jj in range(3):
                b[:, jj, jj] = (mu(f"ax_{jj}_+1_{h:g}") + mu(f"ax_{jj}_-1_{h:g}") - 2 * mu0) / h ** 2
            if with_pairs:
                for jj in range(3):
                    for kk in range(jj + 1, 3):
                        v = (mu(f"pr_{jj}{kk}_+1+1_{h:g}") - mu(f"pr_{jj}{kk}_+1-1_{h:g}")
                             - mu(f"pr_{jj}{kk}_-1+1_{h:g}") + mu(f"pr_{jj}{kk}_-1-1_{h:g}")) / (4 * h * h)
                        b[:, jj, kk] = b[:, kk, jj] = v
            return b
        h1, h2 = pr_steps
        aFF = rich(alpha_ff(h1), alpha_ff(h2))
        bFF = rich(beta_ff(h1), beta_ff(h2))
        hs = sorted(ax_steps)
        a_small = rich(alpha_ff(hs[0]), alpha_ff(hs[1]))
        b_small = rich(beta_ff(hs[0], False), beta_ff(hs[1], False))
        diag_mask = ~np.isnan(b_small)
        mxb = np.abs(bFF).max()
        g0 = {"G0a_all_scf_converged": res["field_points"]["all_converged"] and scf0["converged"],
              "G0a_cpks_residual_max": max([resid0] + ([res["beta_B"]["cpks_resid_max"]] if a.cpks_fd else [])),
              "G0b_alpha_stencil_diff_over_max": float(np.abs(a_small - aFF).max() / np.abs(aFF).max()),
              "G0b_beta_ijj_stencil_diff_over_max": float(np.abs((b_small - bFF)[diag_mask]).max() / mxb),
              "G0c_ff_perm_asym_ij_over_max": float(np.abs(bFF - bFF.transpose(1, 0, 2)).max() / mxb),
              "G0d_alpha_ff_min_eig_au": float(np.linalg.eigvalsh(0.5 * (aFF + aFF.T)).min())}
        g0["G0a_pass"] = bool(g0["G0a_all_scf_converged"] and g0["G0a_cpks_residual_max"] <= 1e-6)
        g0["G0b_pass"] = bool(g0["G0b_alpha_stencil_diff_over_max"] <= 0.001 and
                              g0["G0b_beta_ijj_stencil_diff_over_max"] <= 0.01)
        g0["G0c_pass"] = bool(g0["G0c_ff_perm_asym_ij_over_max"] <= 0.01)
        g0["G0d_pass"] = bool(g0["G0d_alpha_ff_min_eig_au"] > 0)
        g0["pass"] = all(g0[k] for k in ("G0a_pass", "G0b_pass", "G0c_pass", "G0d_pass"))
        res["ff"] = {"alpha": alpha_summary(aFF), "beta": beta_summary(bFF, mu0),
                     "per_step": {f"{h:g}": {"alpha": alpha_ff(h).tolist(),
                                             "beta": np.nan_to_num(beta_ff(h, h in pr_steps), nan=0).tolist()}
                                  for h in ax_steps},
                     "richardson_small_steps_axial": {"alpha": a_small.tolist(),
                                                      "beta_ijj": np.nan_to_num(b_small, nan=0).tolist()}}
        G1 = alpha_metrics(alpha_pkg, aFF)
        G2A = beta_metrics(beta_A, bFF)
        G2A0 = beta_metrics(beta_pkg, bFF)
        G2B = None
        if a.cpks_fd:
            G2B = beta_metrics(beta_B, bFF)
            G2B["perm_asym_ik_max_over_max"] = res["beta_B"]["perm_asym_ik_max_over_max"]
            G2B["pass"] = bool(G2B["pass"] and G2B["perm_asym_ik_max_over_max"] <= 0.01)
        if not g0["pass"]:
            gate = "INCONCLUSIVE"
        elif G1["pass"] and (G2A["pass"] or (G2B is not None and G2B["pass"])):
            gate = "PASS"
        else:
            gate = "FAIL"
        route = None if gate != "PASS" else ("A (analytic 2n+1 incl. k_xc)" if G2A["pass"] else "B (FD of CPKS alpha)")
        res["verdict"] = {"gate": gate, "production_route": route, "G0": g0, "G1_alpha_cpks_vs_ff": G1,
                          "G2_beta_A_vs_ff": G2A, "G2_beta_B_vs_ff": G2B,
                          "info_beta_A0_pkg_no_kxc_vs_ff": G2A0,
                          "criteria": "DESIGN.md section 7 (fixed before results)",
                          "label": a.label}
        json.dump(res["verdict"], open(os.path.join(a.outdir, "verdict.json"), "w"), indent=1)
        log("VERDICT", gate, route, json.dumps({"G0": g0["pass"], "G1": G1, "G2A": G2A, "G2B": G2B,
                                                "A0(info)": G2A0}))
    res["meta"]["end"] = time.strftime("%Y-%m-%d %H:%M:%S")
    res["meta"]["wall_s"] = round(time.time() - T0, 1)
    dump()
    log("done; wall", res["meta"]["wall_s"], "s ->", out_json)


if __name__ == "__main__":
    main()
