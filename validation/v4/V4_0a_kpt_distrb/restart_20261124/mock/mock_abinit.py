#!/usr/bin/env python3
"""MOCK of ABINIT 10.0.3's k-by-k IBZ NSCF for the Pi dry test of the V4-0a-R jobs (no physics; deterministic).
It reproduces only what the job command, abinit_restart.py and compare_restart.py look at:
  * reads INPUT (getwfk_filepath, nstep, tolwfr, nband, nbdbuf) and the kpt_distrb file in its cwd exactly as ABINIT's
    distrb2 does (nkpt integers, max rank < nproc; else the same two failure modes as the msi dry runs);
  * reads the start WFK (Fortran records; k-blocks as abinit_restart.py checks them) and continues each k from the
    iteration count stored in that WFK (occupation slot 0): fewer bands on disk than nband = a fresh start ("wfconv");
  * per k at most nstep iterations, stopping when the residual <= tolwfr; residual(k, it) = 10^(0.3 - 1.05 it)(1 + k/10);
    converged-band eigenvalues depend only on (k, band, iterations), so a correct restart reproduces the one-shot result
    exactly; the nbdbuf BUFFER bands also carry +1e-4 Ha per run that touched the k (count kept in occupation slot 1),
    as real ABINIT 10.0.3 does (verifier, 24 Nov: chunked vs one-shot KDP_a, 1 Nov: 102 printed buffer values differ, max
    6.9e-4 Ha; converged bands identical): a chunked chain differs from the straight T1 in the buffer bands only, and
    mapped and unmapped chains with the same chunking stay identical;
  * writes nscf_ibzo_WFK (same record layout), the .abo (ABINIT 10 renames an existing .abo to .abo0001, ...), and the
    log lines (input/output file, inwffil, initwf, wfconv, loops, rank-0 "Max resid", residual block, eigenvalue table).
MOCK_FAULT=wrongk (fault injection): the first mapped restart (SULFA_SEGMENT 1) resets rank 0's k to iteration 0, as if
that restart had read the wrong k-blocks; the chain still converges to the same final numbers, one segment later.
compare_restart.py must then report FAIL.
usage: python3 mock_abinit.py NPROC INPUT            (cwd = the run directory; log on stdout)
       python3 mock_abinit.py --make-gs DIR          (writes DIR/gso_WFK with 48 bands per k and DIR/gso_DEN)
"""
import math
import os
import re
import struct
import sys

NKPT, NPW = 8, 3
KPTS = [(0, 0, 0), (1 / 3, 0, 0), (1 / 3, 1 / 3, 0), (-1 / 3, 1 / 3, 0), (1 / 3, 0, 1 / 3), (-1 / 3, 0, 1 / 3),
        (0, 1 / 3, 1 / 3), (-1 / 3, 1 / 3, 1 / 3)]


def resid(k, it):
    return 10 ** (0.3 - 1.05 * it) * (1 + k / 10)


def eig(k, b, it, nconv, nseg=1):
    e = -1.0 + 0.017 * b + 0.0013 * (k + 1)
    return e + 1e-3 * resid(k, it) * (1.0 if b < nconv else 1e6) + (0.0 if b < nconv else 1e-4 * nseg)


def rec(f, payload):
    f.write(struct.pack("<i", len(payload)) + payload + struct.pack("<i", len(payload)))


def write_wfk(path, nband, its, nconv, segs=None):
    with open(path + ".part", "wb") as f:
        rec(f, b"MOCKWFK 10.0.3 header".ljust(40, b" "))
        for k in range(NKPT):
            rec(f, struct.pack("<3i", NPW, 1, nband))
            rec(f, b"\0" * 12 * NPW)
            ns = segs[k] if segs else 0
            ev = [eig(k, b, its[k], nconv, ns) for b in range(nband)]
            occ = [float(its[k]), float(ns)] + [0.0] * (nband - 2)
            rec(f, struct.pack(f"<{nband}d", *ev) + struct.pack(f"<{nband}d", *occ))
            for _ in range(nband):
                rec(f, b"\0" * 16 * NPW)
    os.replace(path + ".part", path)


def read_wfk(path):
    data = open(path, "rb").read()
    recs, pos = [], 0
    while pos < len(data):
        n = struct.unpack("<i", data[pos:pos + 4])[0]
        recs.append(data[pos + 4:pos + 4 + n])
        pos += 8 + n
    out, i = [], 1
    while i < len(recs):
        npw, nspinor, nband = struct.unpack("<3i", recs[i])
        occ = struct.unpack(f"<{nband}d", recs[i + 2][8 * nband:])
        out.append((nband, int(occ[0]), int(occ[1]) if nband > 1 else 0))
        i += 3 + nband
    return out


def main():
    if sys.argv[1] == "--make-gs":
        d = sys.argv[2]
        write_wfk(os.path.join(d, "gso_WFK"), 48, [0] * NKPT, 48)
        open(os.path.join(d, "gso_DEN"), "w").write("mock density\n")
        return 0
    nproc, inp = int(sys.argv[1]), sys.argv[2]
    text = open(inp).read()
    val = lambda key: re.search(rf"^{key}\s+(.+?)\s*(#.*)?$", text, re.M).group(1).strip().strip('"')
    nband, nbdbuf, nstep = int(val("nband")), int(val("nbdbuf")), int(val("nstep"))
    tolwfr = float(val("tolwfr").replace("d", "e"))
    wfk_in, prefix = val("getwfk_filepath"), val("outdata_prefix")
    nconv = nband - nbdbuf
    mapped = os.path.exists("kpt_distrb")
    if mapped:
        vals = open("kpt_distrb").read().split()
        if len(vals) < NKPT:
            print("At line 2373 of file m_mpinfo.F90\nFortran runtime error: End of file")
            return 2
        owner = [int(v) for v in vals[:NKPT]]
        if max(owner) >= nproc:
            print("--- !ERROR\nmessage: The number of processors mentioned in the kpt_distrb file must be lower or "
                  "equal to the actual number of processors")
            return 1
    else:
        nb = -(-NKPT // nproc)
        owner = [k // nb for k in range(NKPT)]
    rank0 = [k for k in range(NKPT) if owner[k] == 0]
    stem = inp.rsplit(".", 1)[0]
    abo = stem + ".abo"
    if os.path.exists(abo):                                   # ABINIT 10: the old file becomes .abo0001, .abo0002, ...
        n = 1
        while os.path.exists(f"{abo}{n:04d}"):
            n += 1
        os.rename(abo, f"{abo}{n:04d}")
    disk = read_wfk(wfk_in)
    its0, segs, log = [], [], []
    log += [".Version 10.0.3 of ABINIT (MOCK)", f"- input  file    -> {inp}", f"- output file    -> {abo}",
            f"-inwffil : will read wavefunctions from disk file {wfk_in}"]
    for k in range(NKPT):
        nb_disk, it, ns = disk[k]
        if nb_disk < nband:
            it, ns = 0, 0
        segs.append(ns + 1)
        if (os.environ.get("MOCK_FAULT") == "wrongk" and mapped and "_prev_" in wfk_in and owner[k] == 0
                and os.environ.get("SULFA_SEGMENT") == "1"):     # one wrong read, in the first restart segment
            it = 0
        its0.append(it)
    for k in rank0:
        log += [f" initwf: disk file gives npw= {NPW} nband= {disk[k][0]} for kpt number= {k + 1}",
                f" initwf: {disk[k][0]} bands have been initialized from disk"]
    for k in rank0:
        if disk[k][0] < nband:
            log.append(f" wfconv:   {nband - disk[k][0]:3d} bands initialized randomly with npw= {NPW:5d}, for ikpt= {k + 1:5d}")
    log.append(f" Max number of non-self-consistent loops: {nstep}")
    its = []
    for k in range(NKPT):
        it, done = its0[k], []
        for _ in range(nstep):
            if resid(k, it) <= tolwfr:
                break
            it += 1
            done.append(resid(k, it))
        its.append(it)
        if k == 0 and owner[0] == 0:
            log.append(f" k-point: [ 1 / {NKPT} ], spin: 1")
            log += [f"   Max resid = {r:.5E}  (exclude nbdbuf bands). One NSCF iteration cpu-time:  0.01 [s]" for r in done]
    residm = max(resid(k, its[k]) for k in range(NKPT))
    log.append(f" Mean square residual over all n,k,spin=   {residm / 3:.3E}; max=  {residm:.3E}")
    for k in range(NKPT):
        r = [resid(k, its[k]) * (1.0 if b < nconv else 1e6) for b in range(nband)]
        log.append("  %7.4f %7.4f %7.4f    1  %.5E kpt; spin; max resid(k); each band:" % (*KPTS[k], max(r)))
        log += [" " + " ".join("%.2E" % x for x in r[i:i + 8]) for i in range(0, nband, 8)]
    log += ["", f"   outwf: writing wavefunctions to: {prefix}_WFK with iomode: IO_MODE_FORTRAN_MASTER",
            f" Eigenvalues (hartree) for nkpt=   {NKPT}  k points:"]
    for k in range(NKPT):
        log.append(" kpt# %3d, nband=%d, wtk=  0.12500, kpt= %7.4f %7.4f %7.4f (reduced coord)" % (k + 1, nband, *KPTS[k]))
        e = [eig(k, b, its[k], nconv, segs[k]) for b in range(nband)]
        log += ["  " + " ".join("%9.5f" % x for x in e[i:i + 8]) for i in range(0, nband, 8)]
    log.append(" Total charge density [el/Bohr^3]")
    write_wfk(f"{prefix}_WFK", nband, its, nconv, segs)
    r1 = [resid(0, its[0]) * (1.0 if b < nconv else 1e6) for b in range(nband)]
    e1 = [eig(0, b, its[0], nconv, segs[0]) for b in range(nband)]
    with open(abo, "w") as f:
        f.write("\n".join([
            ".Version 10.0.3 of ABINIT (MOCK)",
            f"-    mband =         {nband}        mffmem =           1         mkmem =           {len(rank0)}",
            f"            nkpt           {NKPT}", f"            nstep           {nstep}",
            f"           tolwfr      {tolwfr:.8E}", "",
            " Non-SCF case, kpt    1 (  0.00000  0.00000  0.00000), residuals and eigenvalues="]
            + ["  " + " ".join("%.2E" % x for x in r1[i:i + 8]) for i in range(0, nband, 8)]
            + [" " + " ".join("%11.4E" % x for x in e1[i:i + 6]) for i in range(0, nband, 6)]
            + ["", f"convergence: {{deltae:  0.000E+00, res2:  0.000E+00, residm:  {residm:.3E}, diffor:  0.000E+00, }}",
               "- Proc.   0 individual time (sec): cpu=        0.1  wall=        0.1", "", " Calculation completed.", ""]))
    print("\n".join(log))
    return 0


if __name__ == "__main__":
    sys.exit(main())
