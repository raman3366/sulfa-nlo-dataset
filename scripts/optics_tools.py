#!/usr/bin/env python3
"""Optics post-processing for the sulfanilamide-salt NLO study (works with ABINIT 'optic' or any code
that gives eps(w) and chi2(w)).

  python3 optics_tools.py nfromeps  e11 e22 e33 e12 e13 e23
        -> principal refractive indices n1<n2<n3 and birefringence (pass Re eps at one wavelength,
           e.g. 1064 nm = 1.165 eV and 532 nm = 2.330 eV; transparent region only)
  python3 optics_tools.py dij  chi2_pm_per_V [...]
        -> d = chi2/2 (pm/V) and ratio to KDP d36 = 0.39 pm/V
  python3 optics_tools.py pm  n_lo(w) n_hi(w) n_lo(2w) n_hi(2w)
        -> crude type-I phase-matchability test: needs n_hi(w) >= n_lo(2w)
  python3 optics_tools.py powder  d11=.. d12=.. ... d36=..   [--ref d14=..,d25=..,d36=..]
        -> orientational averages <d_par^2> and <d_perp^2> of the full d tensor (Voigt notation, pm/V,
           unspecified components = 0), i.e. what a non-phase-matched powder (Kurtz-Perry) test samples.
           With --ref (e.g. your COMPUTED KDP tensor) it prints the ratio = predicted powder SHG "x KDP".
           Averages are numerical (Fibonacci sphere, 40 000 directions); self-test:  python3 optics_tools.py selftest

Quote SHG as a ratio to KDP computed with THE SAME protocol: absolute IPA+scissor chi(2) values carry
+-30-50 % error, co-computed ratios are far more robust.
"""
import sys, numpy as np

KDP_D36 = 0.39  # pm/V at 1064 nm (standard reference value)
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}

def nfromeps(e11, e22, e33, e12, e13, e23):
    eps = np.array([[e11, e12, e13], [e12, e22, e23], [e13, e23, e33]], float)
    w, v = np.linalg.eigh(eps)
    if (w <= 0).any(): raise SystemExit("non-positive principal eps: use transparent-region wavelengths")
    n = np.sqrt(w)
    return n, n[-1] - n[0], v

def tensor(spec):
    """'d14=0.4' style items -> d_ijk (symmetric in j,k)"""
    d = np.zeros((3, 3, 3))
    for item in spec:
        k, val = item.split("=")
        i, m = int(k[1]) - 1, int(k[2])
        j, l = VOIGT[m]
        d[i, j, l] = d[i, l, j] = float(val)
    return d

def sphere(n=40000):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n); th = np.pi * (1 + 5 ** 0.5) * k
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]

def powder(d, n=40000):
    e = sphere(n)                                     # field direction (lab Z) in crystal frame
    P = np.einsum("ijk,nj,nk->ni", d, e, e)           # induced 2w polarisation per unit E^2
    par = np.einsum("ni,ni->n", P, e)                 # component along the field
    perp2 = (P ** 2).sum(1) - par ** 2                # remaining part (both transverse directions)
    return float((par ** 2).mean()), float(perp2.mean() / 2)

if __name__ == "__main__":
    if len(sys.argv) < 2: sys.exit(__doc__)
    mode = sys.argv[1]
    if mode == "selftest":
        # d14=d25=d36=1 (KDP-type): d_ZZZ = 6 e_x e_y e_z  ->  <d_par^2> = 36 <x^2 y^2 z^2> = 36/105 = 12/35
        p, _ = powder(tensor(["d14=1", "d25=1", "d36=1"]))
        # d33 only: <d_par^2> = <z^6> = 1/7
        q, _ = powder(tensor(["d33=1"]))
        ok = abs(p - 12 / 35) < 1e-3 and abs(q - 1 / 7) < 1e-3
        print(f"KDP-type: {p:.5f} (exact {12/35:.5f}) | d33-only: {q:.5f} (exact {1/7:.5f}) -> {'PASS' if ok else 'FAIL'}")
        sys.exit(0 if ok else 1)
    if mode == "powder":
        args = sys.argv[2:]; ref = None
        if "--ref" in args:
            r = args.index("--ref"); ref = args[r + 1].split(","); args = args[:r] + args[r + 2:]
        par, perp = powder(tensor(args))
        print(f"<d_par^2> = {par:.4f} (pm/V)^2  -> rms {par**0.5:.4f} pm/V | <d_perp^2> = {perp:.4f}")
        if ref:
            rpar, _ = powder(tensor(ref))
            print(f"powder SHG intensity ratio vs reference (parallel): {par/rpar:.2f}")
        sys.exit(0)
    vals = [float(x) for x in sys.argv[2:]]
    if mode == "nfromeps":
        n, dn, v = nfromeps(*vals)
        print("principal n:", " ".join(f"{x:.4f}" for x in n), f"| birefringence = {dn:.4f}")
        print("principal axes (columns, crystal Cartesian frame x||a, y||b for monoclinic):\n", np.round(v, 3))
    elif mode == "dij":
        for c in vals:
            print(f"chi2 = {c:.3f} pm/V -> d = {c/2:.3f} pm/V = {c/2/KDP_D36:.2f} x KDP(d36)")
    elif mode == "pm":
        nlo_w, nhi_w, nlo_2w, nhi_2w = vals
        ok = nhi_w >= nlo_2w
        print(f"Dn(w)={nhi_w-nlo_w:.4f}, dispersion n_lo(2w)-n_lo(w)={nlo_2w-nlo_w:.4f} -> type-I PM {'POSSIBLE' if ok else 'NOT possible'} at this w")
    else:
        sys.exit(__doc__)
