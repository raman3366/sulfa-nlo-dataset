# Norm-conserving UPF files for the QE HSE NC cross-check (PLAN §4.2, §6.2), 15 Nov 2026

**Verdict: the UPF files are the same pseudopotentials as the psp8 files used by the ABINIT optics.** Same
PseudoDojo table, same ONCVPSP generation input, and the same numbers on the radial grid to ≤ 5e-10 (local potential),
≤ 5e-11 (model core charge) and ≤ 3e-11 (valence density). The only difference is the code version that wrote each
format: psp8 ONCVPSP 3.2.3 (May 2017), UPF ONCVPSP 3.3.0 (31 Oct 2017). The 3.3.0 UPFs set each KB projector to zero
0–5 grid points (0.00–0.05 bohr) earlier, at its outer edge, where the psp8 projector is at most 2.6e-5 of its peak.
Because of that, the projector kernel differs by up to 3e-5 relative, at those points only. The ABINIT check below
measures what this does to the physics.

## Source and files

- Table: PseudoDojo "NC SR (ONCVPSP v0.4.1)", PBE, accuracy "standard" (`nc-sr-04_pbe_standard`), official site
  https://www.pseudo-dojo.org (page code `index.html`: per-element files at `pseudos/<table>/<El>.<fmt>.gz`).
- Downloaded 15 Nov 2026 03:11 UTC from the arya Pi (curl, HTTP 200):
  `https://www.pseudo-dojo.org/pseudos/nc-sr-04_pbe_standard/<El>.upf.gz`, and for the check also `<El>.psp8.gz` and
  `<El>.djrepo.gz`, El = H C N O P S Cl K.
- Second, independent source with byte-identical files: GitHub `PseudoDojo/ONCVPSP-PBE-SR` ("Latest version of the NC
  PBE SR pseudopotentials"), commit 823b18f7701b6303e0e69114eaa645173f706600 (2 Sep 2022),
  `https://raw.githubusercontent.com/PseudoDojo/ONCVPSP-PBE-SR/823b18f7701b6303e0e69114eaa645173f706600/<El>/<El>_std.upf`
  (and `_std.psp8`). All 8 UPF and all 8 psp8 files have the same md5 as the site's (`pseudos/MD5SUMS_github_*`).
- The site's psp8 files have the same md5 as ours (`/data/pseudo/dojo_nc_pbe_standard`, from
  `PseudoDojo/ONCVPSP-PBE-PDv0.4` commit 134d757, vm/README.md §2.3). The site's `K` is our `K-sp.psp8`. Each
  `.djrepo` records the same md5 for its psp8.
- Installed on piserver: `/data/pseudo/dojo_nc_pbe_standard_upf/<El>.upf` (mode 0444, `MD5SUMS` there); raw `.upf.gz`
  in `/data/pseudo/raw/pseudodojo_nc-sr-04_pbe_standard_upf/` (0444). QE jobs set
  `ESPRESSO_PSEUDO=/data/pseudo/dojo_nc_pbe_standard_upf`. The inputs name the files `<El>.upf`.

| El | UPF md5 | psp8 md5 (site = ours) | z_val | ONCVPSP psp8 / UPF | Generation input | v_loc | KB kernel, max (l) | NLCC | ρ_val | UPF projector cut earlier by |
|---|---|---|---|---|---|---|---|---|---|---|
| H | e96aa7e3e4a958db16958554ea960e2a | 20698c48a21fe3532638b4d685fd1c8b | 1 | 3.2.3 / 3.3.0 | identical | 5e-10 | 3e-06 (l=0) | none | 1e-11 | 0–2 pts |
| C | 34a24e64c0a39f27c6c36b90a16ac686 | 8af239e6261c16367070328997070877 | 4 | 3.2.3 / 3.3.0 | identical | 8e-11 | 2e-08 (l=1) | 8e-12 | 3e-11 | 0–1 pts |
| N | d34365f73bb0e2ee98afc20ec3e87676 | 01bdf84d59ae6bc236a02b05a98ec0f5 | 5 | 3.2.3 / 3.3.0 | identical | 6e-11 | 5e-06 (l=1) | 3e-11 | 1e-11 | 0–3 pts |
| O | 3e3f909f7470e8921608ab6b1f57bbae | abbcf0645b4a6d69360cd16bcad3e730 | 6 | 3.2.3 / 3.3.0 | identical | 2e-11 | 7e-08 (l=1) | 1e-11 | 1e-11 | 0–1 pts |
| P | c802fd0635a0ed1615482a1b584dae5b | 35592df3bc13b6b759c1537803003316 | 5 | 3.2.3 / 3.3.0 | identical | 5e-11 | 3e-05 (l=2) | 1e-11 | 2e-11 | 0–3 pts |
| S | 6027e7704d67ae28863b2247926ce6f3 | bfa270bf1631b0df1a1d98e9ab044d60 | 6 | 3.2.3 / 3.3.0 | identical | 5e-11 | 9e-08 (l=2) | 5e-11 | 1e-11 | 0–2 pts |
| Cl | 3907b9d6e2fcd34dd737a713d16902d8 | a99ff832005f996c014846e25d8c3f0d | 7 | 3.2.3 / 3.3.0 | identical | 2e-11 | 3e-05 (l=2) | 2e-11 | 1e-11 | 0–5 pts |
| K | 0aa97b2c023445f040759afc9fdb6c80 | 9b4846a554d2721f6419834272679039 | 9 | 3.2.3 / 3.3.0 | identical | 3e-11 | 9e-08 (l=2) | 2e-11 | 7e-12 | 0–1 pts |

Columns: "Generation input" compares the ONCVPSP input embedded in each file (psp8 `<INPUT>`, UPF `<PP_INPUTFILE>`),
every non-comment line except the `psfile` token (psp8 / upf). The numbers are max|Δ| / max|value| on the common
linear grid (psp8 mmax points, spacing 0.01 bohr; the UPF grid is identical there and goes further out):
- v_loc: UPF Ry vs 2 × psp8 Ha. Beyond the psp8 grid the UPF v_loc is −2 Z_val/r within 3e-6.
- KB kernel: Σ_ij β_i(r) D_ij β_j(r) per l (UPF, Ry) vs Σ_i e_KB,i p_i(r)² (psp8, Ha). The UPF β equal the psp8
  projectors (ratio 1 to 1e-10) except at the cut points.
- NLCC: psp8 = 4π × UPF.
- ρ_val: the UPF PP_RHOATOM = r² × the psp8 valence density.
- Header: UPF `pseudo_type` NC, `relativistic` scalar, `functional` PBE (psp8 pspxc 11), `core_correction` T for
  all but H (psp8 fchrg > 0 likewise), the same z_valence and projectors per l (2 per channel).

Made by `pseudos/cmp_upf_psp8.py` (standard library + numpy), per-element output in `pseudos/cmp_<El>.json`.

## ABINIT check: psp8 vs UPF in the same code

`abinit_upf_vs_psp8/RESULT.md`: same input, only psp8 → UPF. Eigenvalues agree to ≤ 1.5e-5 eV. Gaps: KDP_c
5.784014 → 5.784006 eV, SA_H2PO4 Γ 4.233421 → 4.233423 eV. The total energy shifts by a constant ≤ 5.2e-4 Ha. The
projector-edge difference has no measurable effect on band energies, so the UPFs serve as the psp8 set in QE.
