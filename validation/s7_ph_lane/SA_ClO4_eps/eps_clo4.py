"""Parse the QE ph.x dielectric tensor (SA_ClO4 ph_eps_full.out), symmetrise, diagonalise, compare with the ABINIT
DFPT sciss0 row of results/summary.csv. Nothing fitted; prints JSON."""
import json, re, sys, csv, math
import numpy as np
out, summ = sys.argv[1], sys.argv[2]
txt = open(out).read()
blocks = re.findall(r'Dielectric constant in cartesian axis\s*\n\s*\n((?:\s*\(.*\)\s*\n){3})', txt)
assert len(blocks) == 1, len(blocks)
E = np.array([[float(x) for x in re.findall(r'-?\d+\.\d+', ln)] for ln in blocks[0].strip().splitlines()])
asym = float(np.max(np.abs(E - E.T)))
S = 0.5 * (E + E.T)
w, v = np.linalg.eigh(S)
n = np.sqrt(w)
def ang(S):  # angle of the xz-plane principal axis with the largest eps, measured from +x towards +z (deg)
    w, v = np.linalg.eigh(S); e = v[:, np.argmax(w)]
    if e[0] < 0: e = -e
    return math.degrees(math.atan2(e[2], e[0]))
rows = {r['quantity']: r for r in csv.DictReader(open(summ)) if r['system'] == 'SA_ClO4'}
ab = [float(x) for x in rows['eps_inf_DFPT_xx_yy_zz_xz_sciss0']['value'].split('/')]
A = np.array([[ab[0], 0, ab[3]], [0, ab[1], 0], [ab[3], 0, ab[2]]])
wa = np.linalg.eigvalsh(A); na = np.sqrt(wa)
dn_ab_row = float(rows['Delta_n_static_DFPT_sciss0']['value'])
q = [S[0, 0], S[1, 1], S[2, 2], S[0, 2]]
res = dict(
    raw_tensor=E.tolist(), max_asym=asym, sym_tensor_xx_yy_zz_xz=q,
    principal_eps=w.tolist(), principal_n=n.tolist(), delta_n=float(n[-1] - n[0]),
    y_is_principal=bool(np.argmax(np.abs(v[1, :])) == int(np.argmin(np.abs(w - S[1, 1])))),
    xz_axis_angle_deg_qe=ang(S), xz_axis_angle_deg_abinit=ang(A),
    abinit_sciss0=ab, abinit_principal_eps=wa.tolist(), abinit_principal_n=na.tolist(),
    abinit_delta_n=float(na[-1] - na[0]), abinit_delta_n_row=dn_ab_row,
    rel_diff_pct_components=[100 * (a - b) / b for a, b in zip(q, ab)],
    rel_diff_pct_principal=[100 * (a - b) / b for a, b in zip(w, wa)],
    rel_diff_pct_delta_n=100 * (float(n[-1] - n[0]) - dn_ab_row) / dn_ab_row,
    eps_avg_qe=float(np.trace(S) / 3), eps_avg_abinit=float(np.trace(A) / 3))
# angle between the eps_max axis (a line in the ac plane) and c, from the cell in the scf input next to OUT
import os
cp = open(os.path.join(os.path.dirname(out), 'scf_ph.in')).read()
cell = np.array([[float(x) for x in l.split()] for l in re.search(r'CELL_PARAMETERS angstrom\n((?:.*\n){3})', cp).group(1).splitlines()])
c_deg = math.degrees(math.atan2(cell[2, 2], cell[2, 0]))
beta = math.degrees(math.acos(cell[0] @ cell[2] / np.linalg.norm(cell[0]) / np.linalg.norm(cell[2])))
line = lambda t: (t % 180.0)
res.update(c_axis_angle_from_x_deg=c_deg, beta_deg=beta,
           eps_max_axis_to_c_deg_qe=abs(line(res['xz_axis_angle_deg_qe']) - c_deg),
           eps_max_axis_to_c_deg_abinit=abs(line(res['xz_axis_angle_deg_abinit']) - c_deg))
print(json.dumps(res, indent=1))
