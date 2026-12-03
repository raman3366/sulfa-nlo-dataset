# VERIFY: track pdos (independent verification, 2 Dec 2026)

Verifier for `analysis/s2_20261202/pdos/candidate_rows.csv`: 74 rows, md5 7158245deb23ec856d417d6fe68f7ce9 when checked
(unstamped). I modified nothing in this folder except adding this file. summary.csv is unchanged (md5 15681bccc79c2852baa1471e37f967d2, 624 lines).

## 1. Verdict: READY-WITH-FIXES

- **All 74 values are correct.** I recomputed every value from the cited archived files with my own code: own parsers, own
  bond table, own segment integrator, own route-A parser. I did not import or run the builder's scripts for any value.
  - Every value string is identical to mine.
  - Every number quoted in the notes agrees with my own recomputation (1233 checks, 0 failures).
  - The full-precision fractions agree with `out/pdos_fragments.json` to ≤ 4e-15.
- **One fix is required before append.**
  - `make_pdos_rows.py` pins md5s of two files that the lead re-committed after the rows were generated.
  - Because of that, `--check` and `--commit` now STOP on the Pi.
  - The fix is a re-pin and a regeneration (§3). No value changes.

## 2. What I recomputed and how (msi, `~/s2_20261202_verify/pdos/`, python 3.12.16, numpy 2.5.4)

Inputs: the 176 cited files were staged with rsync from the Pi into `repo/` (the repo-relative layout), and `STAGED.md5`
was checked on msi (all OK). They are:
- the six tarballs;
- the 118 KDP_b/KDP_c loose copies plus `inputs/MD5SUMS`;
- for all 8 systems: `nscf_dos.out`, `band_edges.json`, `scf.out`, `relax_fixedcell.out`, `scf.in` and `nscf_dos.in`;
- summary.csv, the candidate file and the builder's JSON (the JSON was used only to compare diagnostics).

| check | result |
|---|---|
| md5 of every cited source (Pi) | all match the notes. Tarballs b50e419a, 7ad0b2fa, 53de281e, de46f4e3, 1a42b51f, 348b488e; the projwfc.out run-dir copies in `/root/sulfa-nlo-archive/{r1_final,v1_final}/runs/<ID>/02_qe_electronic/` match (cbed04a7, a4ba8c41, 26695104, 3fd7f1b3, 56c770dc, 2b5a3004, 73cb8a71, 17ab9e5b); nscf_dos.out archive = repo for all 8; all 118 `inputs/MD5SUMS` entries equal the archive files in `/root/sulfa-nlo-archive/v1_runs/<ID>/02_qe_electronic/`; relax_fixedcell.out / scf.in / scf.out / band_edges.json / nscf_dos.in all git-tracked and clean, md5 as cited |
| fragments (own method) | Explicit element-pair bond table (C–C/C–N ≤ 1.65, X–H ≤ 1.25, C–S ≤ 1.95, S–O ≤ 1.70, S–N ≤ 1.85, N–O ≤ 1.45, Cl–O ≤ 1.70, P–O ≤ 1.75 Å) on the scf.in coordinates, which are the actual input of the run. Periodic images, union-find. Salts: 2/2/2/8/8 C6H9N2O2S + 2 NO3 / 2 H2PO4 / 2 ClO4 / 8 Cl / 4 SO4; sub-group counts 6 C + 4 H ring, N + 3 H, S + 2 O + N + 2 H per cation. KDP: K vs the rest by element (KDP_a/b graph without K = 2/4 × H2PO4). The classes are identical to the builder's, since the fractions agree to 1e-16. relax final frame = scf.in exactly (max \|dr\| ≤ 6e-16 Å); projwfc state→atom→element header and the pdos_atm names agree with the scf.in order |
| energy zero | DOS-set VBM/CBM of band_edges.json agree with max/min e(nocc)/e(nocc+1) of projwfc.out within 5e-5 eV. **Alignment test:** ∫dos(E) up to E_mid = 2·nocc within 0.03 for all 8 (e.g. SA_SO4 607.975 of 608). The gap interior has dos ≤ 4e-12. So the pdos energies are absolute and the zero is right |
| route B (all 48 cation/anion rows, 10 sub-group rows) | Σ ldos per class, own segment-clipping integral over [VBM − W, E_mid] and [E_mid, CBM + W]: every value string identical; full precision within 2e-6 of the note; window ends, projected/total ratios and the 0.2 / 1.0 eV sensitivity numbers in the notes all agree. Sub-groups sum to the cation share to 1e-12 |
| route A and the A − B rows (8) | own line parser for projwfc.out, wk = first nk `wk =` of nscf_dos.out (max \|dk\| ≤ 5e-8, Σwk = 2 ± 2e-6). Agrees with the notes: state and k counts, A shares, A − B values (full precision within 2e-6), truncation residual mean/max, bound, the "within / exceeds the bound" wording, other-window and sub-group A − B text |
| spilling (8) | printed 'Spilling Parameter' = value. 1 − Σ wk \|psi\|² / (nocc Σ wk) over occupied bands reproduces it (e.g. KDP_a 0.01114 vs 0.0112), as do the all-band numbers and the \|psi\|² ranges in the notes |
| level_of_theory facts | PROJWFC v.7.5, "ngauss,degauss = 0 0.005000" in all 8; DeltaE 0.02 eV grid; ecutwfc/ecutrho 70/560; Γ-centred unshifted meshes (8³, 6³, 8³, 6×6×5, 9×4×4, 9×4×5, 6×6×2, 5×5×3) with tetrahedra; nk and nbnd as stated |
| curve files `out/curves/*.dat` (not rows; figure input) | MD5SUMS OK; every column equals my own fragment sums to ≤ 4e-5 relative (the file's 5 significant digits); cut below min_k e(nbnd) − 0.2 eV |
| format | header = summary.csv L1; 75 lines, all CRLF, no bare LF; 9 fields each; ASCII; git_commit PENDING_COMMIT; date 2026-12-02; (system, quantity) unique in the file and absent from summary.csv; no '[PENDING' in notes; units '%/%', '%/%/%', '-' have precedent (e.g. L74, L411–L413) |
| gap-row pointers | L34, L35, L36, L37, L38, L40, L58, L73 are the E_gap_PBE_band_edges rows of the right systems, with the values quoted |
| scope and defaults | optics only; no energetics; no 'vc-relax'; geometry = fixed-cell PBE+D3(BJ); D-12 met (route B primary, route A check, W = 0.5 with 0.2/1.0, cation/anion + ring/NH3/SO2NH2, KDP K+ vs H2PO4- for a and b, KDP_c by element with "SI only" in all 8 KDP_c rows, DOS-set VBM never the nscf Fermi energy, PBE label, explicit "no link to Delta_HSE"); D-6 (KDP_a and KDP_b both present); scalar, so no frame; no existing PDOS/Löwdin/spilling row to contradict |
| non-row README claim | SA_NO3: the CBM state is anion-majority (route-A cation share 0.167), and the nearest cation-majority CB state is 0.175 eV higher. Confirmed |

## 3. Required fix (before `--commit` and `tools/append_rows.py`)

**F1. Re-pin two md5s in `make_pdos_rows.py` and regenerate.**

The problem:
- Lines 40–41 pin `reports/decisions/2026-12-02_S2_start.md` = 1a436c23… (version of commit 110b628) and
  `reports/s2_20261202/S2_DEFAULTS.md` = cab92b6a… (version of 366ba96).
- Commit ca85475 (22:29 IST, after the rows were generated at 22:03) changed both files. They are now bb411a5f… and fbcb40a4….
- The changes are append-only: S2-9 to S2-17, and a "Settled 2 Dec" paragraph. Decision S2-2 and default D-12, which the
  rows cite, are unchanged.
- Today `python3 -I make_pdos_rows.py --check` exits 1 with
  `STOP: reports/decisions/2026-12-02_S2_start.md md5 bb411a5f… != 1a436c23…`, and `--commit` would stop the same way.
- In a scratch mirror holding the two cited versions, the unchanged generator passes `--check` byte for byte. So this is
  the only reproducibility problem.

The fix:
1. Set `DECISION = (…, "bb411a5fb8c4a46a96aa45eeede8b722")` and `DEFAULTS = (…, "fbcb40a458d1d428dd2aec143f1a62ea")`.
2. Run `python3 -I analysis/s2_20261202/pdos/make_pdos_rows.py`. It rewrites candidate_rows.csv,
   candidate_rows_map.json and README.md.
   - Every note changes only in three md5 prefixes: 1a436c23 → bb411a5f, cab92b6a → fbcb40a4, and the generator's own md5
     294e82e5 → new.
   - No value changes.
3. Run `--check`, commit, then `--commit HASH`.
4. Then do the append. If either file is edited again before the stamp, repeat the fix.

## 4. Minor notes (optional)

1. **The SA_NO3 VB-top 0.5 eV share sits on a steep step.** I recomputed route B at W = 0.48 / 0.50 / 0.52 eV (one 0.02 eV
   grid step either side):

   | system, edge | anion % at W = 0.48 / 0.50 / 0.52 eV |
   |---|---|
   | SA_NO3 VB | 71.6 / 65.9 / 60.9 |
   | SA_H2PO4 VB | 30.5 / 32.9 / 34.9 |
   | SA_NO3 CB | 46.4 / 45.5 / 44.7 |
   | all other system/edge pairs | change ≤ 0.7 points |

   - A cation-rich DOS peak lies right at VBM − 0.5 eV in SA_NO3, so even the first digit of 65.9 % is not robust.
   - While regenerating for F1, consider one clause in the SA_NO3 (and SA_H2PO4) VB 0.5 eV notes, e.g. "anion 71.6 / 60.9 %
     at W = 0.48 / 0.52 eV".
   - The text should never quote a VB-top share without its W.
   - Related: the README "Reading" ("VB top is mixed in every salt, anion 32.9–65.9 %") holds at W = 0.5 eV only:
     - at 0.2 eV the VB top is 72–90 % anion in SA_NO3, SA_Cl and SA_SO4, and 87.5 % cation in SA_H2PO4;
     - the route-A VBM state is anion-majority in SA_NO3, SA_Cl and SA_SO4 and cation-majority in SA_H2PO4 and SA_ClO4,
       with the nearest state of the other majority 0.12–0.46 eV away;
     - edge-state statements need their own rows first, as the README says.
2. **KDP "K-majority CB bottom" (58.5–61.1 %) is almost entirely K Löwdin weight on the valence 4s projector.**
   - wfc#2 carries 48.3 / 50.6 / 51.0 points (KDP_a / b / c), and the diffuse 4p projector (wfc#4) carries 8.3–9.1 points.
   - The 3s/3p semicore projectors carry ≤ 1 point.
   - The share therefore depends on the basis (diffuse K 4s/4p in the SSSP pseudo-atomic set). A text sentence should say
     "Löwdin K share" rather than imply a physical K-cation CB.
3. **The A − B row is in percentage points but its unit is '%/%'.** The note says "percentage points", and L74 uses '%' for
   a signed pair, so this is acceptable as is.
4. **The spilling rows' level_of_theory starts with the mandated label "… band-edge character …".** Spilling is a
   basis-quality number, so this is cosmetic.
5. **The spilling notes say "equal in the independent parse" but do not cite `out/independent_check.json`.** The other 66
   rows cite it. This is cosmetic.
6. **KDP_c note wording.** "The bond graph isolates it (4 x H1, 2 x O4P1)" holds for ASE natural cutoffs × 1.15. With my
   O–H ≤ 1.25 Å table the mid-H bonds, and the P, O, H network is one component (H4O8P2). The element-based classes are
   the same either way.
7. **`out/` and its files are owned by `jupiter:gpio`** (rsync -a from piserver kept the uid). This is harmless for git;
   chown if wanted.
8. **The builder's statement "--check reproduces byte for byte on the Pi"** was true at 22:03. It has been false since
   ca85475; see F1.

## 5. Deviations claimed by the builder: assessment

- **0.2/1.0 eV sensitivity as rows:** consistent with D-1. The 0.2 eV rows correctly carry the "exceeds that bound"
  caveat exactly where my numbers exceed it (KDP_c CB, SA_NO3 CB, SA_ClO4 VB).
- **Windows to E_mid:** stated in every note; the Gaussian tails above the VBM / below the CBM are only intra-band, since
  the gaps are ≥ 3.67 eV. OK.
- **Loose KDP_b/KDP_c inputs with MD5SUMS:** verified against the archive at both ends. OK (22 MB to commit).
- **Anion-only A − B row:** OK; the cation difference is its negative by construction.

## 6. Reproduce

```
# msi, ~/s2_20261202_verify/pdos  (repo/ = staged inputs; STAGED.md5 585fd080 checked)
/data/miniforge3/envs/py/bin/python -I verify_pdos.py repo verify_out.json     # md5 30077906; writes classes_<ID>.json
/data/miniforge3/envs/py/bin/python -I compare_rows.py repo verify_out.json    # md5 44054621 -> {"rows": 74, "checks": 1233, "fails": []}
/data/miniforge3/envs/py/bin/python -I edge_check.py repo verify_out.json      # md5 b76ba0d4 (edge states, minor note 1)
/data/miniforge3/envs/py/bin/python -I wsens.py repo verify_out.json           # md5 2e8e638e (W = 0.48/0.50/0.52)
/data/miniforge3/envs/py/bin/python -I curves_check.py repo verify_out.json    # md5 8e513514 (curve files)
/data/miniforge3/envs/py/bin/python -I k_orbitals.py repo verify_out.json      # md5 cf13c802 (KDP K projectors)
```

Outputs on msi: verify_out.json a6647fd5, compare_out.json 9123f6a6, edge_out.txt 90058ce3, wsens_out.txt 89459b02,
curves_out.txt b8c8bc53, k_orbitals_out.txt f2ffff6e. Copies of the scripts were kept in the scratch folder
`<scratch>/pdos_verify/`. That
folder is not durable; msi holds the reference copies.
