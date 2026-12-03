#!/usr/bin/env python3
"""Acoustic-sum-rule violation of the force constants ph.x wrote (the dynG), before dynmat.x's asr (numpy; Pi, light).

  dyng_asr.py DYNG [DYNG ...] [--json F]

Per dynG: max over atoms a and directions i, j of |sum_b Re phi(a i, b j)| (row sums; the matrix dynmat.x's asr='crystal'
corrects), its median, and max |Im phi|. Reader: validation/ph_rescue_20261119/verify_collect.py read_dyng (md5 checked).
Units: Ry/bohr^2.
"""
import argparse
import hashlib
import importlib.util
import json
import os

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
VC = os.path.join(REPO, 'validation', 'ph_rescue_20261119', 'verify_collect.py')
VC_MD5 = '9f0b757a5c01e0bd8783f46f667ba613'


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dyng', nargs='+')
    ap.add_argument('--json')
    a = ap.parse_args()
    assert md5(VC) == VC_MD5
    spec = importlib.util.spec_from_file_location('vc', VC)
    vc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vc)
    out = dict(script_md5=md5(os.path.abspath(__file__)), verify_collect_md5=VC_MD5, results=[])
    for fn in a.dyng:
        dy = vc.read_dyng(fn)
        nat = dy['nat']
        P = dy['phi'].real.reshape(nat, 3, nat, 3)
        rs = np.abs(P.sum(axis=2)).reshape(-1)
        out['results'].append(dict(dynG=fn, md5=md5(fn), nat=nat, rowsum_real_max=float(rs.max()),
                                   rowsum_real_median=float(np.median(rs)), max_abs_phi=float(np.abs(dy['phi']).max()),
                                   max_abs_imag=float(np.abs(dy['phi'].imag).max())))
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


if __name__ == '__main__':
    main()
