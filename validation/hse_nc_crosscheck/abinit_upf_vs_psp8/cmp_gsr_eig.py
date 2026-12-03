#!/usr/bin/env python3
"""Compare eigenvalues dumped from two ABINIT GSR files (ncdump -p 9,17 -v eigenvalues,etotal,e_fermie).
Usage: cmp_gsr_eig.py A_eig.txt B_eig.txt NOCC NBAND_COMPARE"""
import re
import sys

import numpy as np

HA = 27.211386245988


def read(f):
    t = open(f).read()
    def block(name):
        m = re.search(r'\b%s\s*=\s*(.*?);' % name, t, re.S)
        return np.array([float(x) for x in m.group(1).replace(',', ' ').split()])
    return block('eigenvalues'), float(block('etotal')[0])


a, ea = read(sys.argv[1])
b, eb = read(sys.argv[2])
nocc, ncmp = int(sys.argv[3]), int(sys.argv[4])
nband = int(sys.argv[5]) if len(sys.argv) > 5 else None
nb = nband or a.size
A = a.reshape(-1, nb)
B = b.reshape(-1, nb)
d = (B - A) * HA
gA = (A[:, nocc].min() - A[:, nocc - 1].max()) * HA
gB = (B[:, nocc].min() - B[:, nocc - 1].max()) * HA
print('nkpt %d nband %d' % A.shape)
print('etotal A %.10f B %.10f  B-A %.3e Ha' % (ea, eb, eb - ea))
print('max |d eig| occupied (bands 1-%d): %.2e eV; bands 1-%d: %.2e eV' % (nocc, np.abs(d[:, :nocc]).max(), ncmp,
                                                                         np.abs(d[:, :ncmp]).max()))
print('mean shift occupied %.2e eV; spread (max-min) of d over bands 1-%d: %.2e eV' % (
    d[:, :nocc].mean(), ncmp, d[:, :ncmp].max() - d[:, :ncmp].min()))
print('gap A %.6f B %.6f  B-A %.2e eV' % (gA, gB, gB - gA))
