#!/usr/bin/env python3
"""Merz-Kollman-type ESP charge fit (DESIGN.md 6.2, OD-1 = C3, TD-1). numpy only; the PySCF ESP evaluation
(esp_qm) imports PySCF lazily.

TD-1: points on shells at 1.4, 1.6, 1.8, 2.0 x the Bondi radius of each QM atom, ~1 point/A^2 (golden-spiral
spheres), points inside any shell of the same scale of the same ion removed; V_QM from the ion's own nuclei and
density only (int1e_grids in chunks of <= 500 points; MM charges and the uniform field are external and not in V);
least squares with an exact Lagrange constraint sum q = q_formal, no restraint. Reported: ESP RMS and relative RMS on
the fit points, and the QM dipole about the centre of nuclear charge against the fitted-charge dipole (same origin).
Units: positions bohr inside, potentials a.u., charges e.
"""
import math
import numpy as np

BOHR = 0.52917721092
BONDI = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "P": 1.80, "S": 1.80, "Cl": 1.75}   # A (Bondi 1964)
MK_SCALES = (1.4, 1.6, 1.8, 2.0)


def sphere(n):
    """n deterministic, near-uniform unit vectors (golden spiral)."""
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def mk_points(symbols, coords_A, scales=MK_SCALES, density=1.0):
    """MK shell points (A). Points closer than s*r_vdW(b) to any atom b of the ion (strictly inside, 1e-9 A) dropped."""
    coords_A = np.asarray(coords_A, float)
    out = []
    for s in scales:
        radii = np.array([s * BONDI[x] for x in symbols])
        for a in range(len(symbols)):
            n = max(1, int(round(4 * math.pi * radii[a] ** 2 * density)))
            p = coords_A[a] + radii[a] * sphere(n)
            d = np.linalg.norm(p[:, None, :] - coords_A[None, :, :], axis=2)
            keep = (d >= radii[None, :] - 1e-9).all(1)
            out.append(p[keep])
    return np.vstack(out)


def design_matrix(coords_b, pts_b):
    return 1.0 / np.linalg.norm(pts_b[:, None, :] - coords_b[None, :, :], axis=2)


def fit_charges(coords_b, pts_b, V, qtot):
    """Constrained least squares (KKT): min |V - A q|^2 subject to sum q = qtot. Returns q, diagnostics."""
    A = design_matrix(coords_b, pts_b)
    n = A.shape[1]
    M = np.zeros((n + 1, n + 1))
    M[:n, :n] = A.T @ A
    M[:n, n] = M[n, :n] = 1.0
    rhs = np.concatenate([A.T @ V, [qtot]])
    sol = np.linalg.solve(M, rhs)
    q = sol[:n]
    res = V - A @ q
    return q, {"n_points": int(len(V)), "rms_au": float(np.sqrt(np.mean(res ** 2))),
               "rrms": float(np.sqrt(np.mean(res ** 2)) / np.sqrt(np.mean(V ** 2))),
               "charge_sum_error": float(q.sum() - qtot), "cond_ATA": float(np.linalg.cond(M[:n, :n]))}


def fit_charges_nullspace(coords_b, pts_b, V, qtot):
    """Independent route for the same fit (V3 cross-check): q = qtot/n + N z, N an orthonormal basis of sum q = 0,
    z from an SVD least squares of the projected problem."""
    A = design_matrix(coords_b, pts_b)
    n = A.shape[1]
    q0 = np.full(n, qtot / n)
    if n == 1:
        return q0
    _, _, vt = np.linalg.svd(np.ones((1, n)))
    N = vt[1:].T
    z, *_ = np.linalg.lstsq(A @ N, V - A @ q0, rcond=None)
    return q0 + N @ z


def dipole_of_charges(q, coords_b, origin_b):
    return (np.asarray(q)[:, None] * (np.asarray(coords_b) - origin_b)).sum(0)


def esp_qm(mol, dm, pts_b, chunk=500):
    """Potential of the ion's own nuclei + electron density at points (bohr), a.u."""
    Z = mol.atom_charges()
    R = mol.atom_coords()
    v = (Z[None, :] / np.linalg.norm(pts_b[:, None, :] - R[None, :, :], axis=2)).sum(1)
    for i0 in range(0, len(pts_b), chunk):
        ints = mol.intor("int1e_grids", hermi=1, grids=pts_b[i0:i0 + chunk])
        v[i0:i0 + chunk] -= np.einsum("gij,ij->g", ints, dm)
    return v


def esp_charges(mol, dm, symbols, qtot, density=1.0):
    """Full TD-1 fit for a converged SCF: returns dict with charges, fit diagnostics and dipoles (a.u.)."""
    coords_b = mol.atom_coords()
    pts_A = mk_points(symbols, coords_b * BOHR, density=density)
    pts_b = pts_A / BOHR
    V = esp_qm(mol, dm, pts_b)
    q, diag = fit_charges(coords_b, pts_b, V, qtot)
    Z = mol.atom_charges()
    O = Z @ coords_b / Z.sum()
    with mol.with_common_orig(O):
        r = mol.intor_symmetric("int1e_r", comp=3)
    mu_qm = np.einsum("i,ix->x", Z, coords_b - O) - np.einsum("xij,ji->x", r, dm)
    mu_fit = dipole_of_charges(q, coords_b, O)
    diag.update({"mu_qm_au_about_nuclear_charge_centre": mu_qm.tolist(), "mu_fit_au": mu_fit.tolist(),
                 "dipole_rel_diff": float(np.linalg.norm(mu_fit - mu_qm) / np.linalg.norm(mu_qm))
                 if np.linalg.norm(mu_qm) > 1e-8 else None})
    return q, diag, pts_b, V
