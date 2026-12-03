#!/usr/bin/env python3
"""How to resume one ABINIT step of this system. Written by scripts/make_inputs.py; the contract is in
system_info.json abinit.restart and the step table in abinit.restart.steps. Standard library only.

usage: python3 abinit_restart.py STEP_ID [--apply | --clean-stop]
Prints one line "ACTION INPUT DIR" (INPUT relative to DIR, DIR relative to this folder) and the reason on stderr:
  DONE     the newest .abo of the step is complete and converged (or complete, for the optic DDK shortcut)
  START    no output of the step yet, or only outputs older than the input (regenerated inputs): run INPUT
  RESTART  run the *_restart input. With --apply the interrupted output has been renamed to the _prev name (and
           the links for first-order WFs made); without --apply nothing is changed (dry run)
  RERUN    the last segment ended without a clean stop and no usable _prev file exists: run INPUT from scratch
An interrupted output is renamed to _prev only when (1) the newest .abo ends with "Calculation completed." (written
after all files are closed, also after a chkexit stop) while the step is not converged, (2) the file has an intact
Fortran record structure and (3) for a WFK, the number of k-blocks equals nkpt in that .abo. After a hard kill the
last good _prev file, if any, is kept and reused; a _prev file older than INPUT was written for earlier inputs and
is never reused. Nothing is ever deleted. The job (not the runner) calls --apply before every ABINIT run.
--clean-stop changes nothing (reason on stderr only): exit 0 if the newest .abo (not older than INPUT) ends with
"Calculation completed." while the step is not done (a chkexit stop at abinit.exit, or nstep reached), else 1.
"""
import glob
import json
import os
import re
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def nscf_converged(text):
    """Non-SCF runs (iscf < 0, DDK) print no '=>converged.'; they end with the YAML line
    'convergence: {..., residm: X, ...}'. Converged when the last residm <= tolwfr echoed in the .abo."""
    r = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", text, re.M)
    t = re.findall(r"^\s+tolwfr\s+([-+0-9.Ee]+)\s*$", text, re.M)
    if not r or not t or float(t[-1]) <= 0:
        return False
    return float(r[-1]) <= float(t[-1]) * (1 + 1e-9)


def records(path):
    """[(length, payload of 12-byte records or None)] of a Fortran sequential file; None if the markers break"""
    out, size, pos = [], os.path.getsize(path), 0
    with open(path, "rb") as f:
        while pos < size:
            h = f.read(4)
            if len(h) < 4:
                return None
            n = abs(struct.unpack("<i", h)[0])
            if pos + 8 + n > size:
                return None
            if n == 12:
                payload = f.read(12)
            else:
                payload = None
                f.seek(n, 1)
            t = f.read(4)
            if len(t) < 4 or abs(struct.unpack("<i", t)[0]) != n:
                return None
            out.append((n, payload))
            pos += 8 + n
    return out


def kblocks(recs, formeig):
    """number of k-blocks that run exactly to the end of the file, or None. Block: (npw, nspinor, nband), kg(3, npw),
    then formeig 0 (WFK): eigenvalues+occupations and nband wavefunction records; formeig 1 (1WF): nband pairs of
    (first-order eigenvalue row, wavefunction)"""
    for start in range(len(recs)):
        i, nk = start, 0
        while i < len(recs):
            n, p = recs[i]
            if n != 12 or p is None:
                break
            npw, nspinor, nband = struct.unpack("<3i", p)
            if npw <= 0 or nband <= 0 or nspinor not in (1, 2):
                break
            end = i + 3 + nband if formeig == 0 else i + 2 + 2 * nband
            if end > len(recs) or recs[i + 1][0] != 12 * npw:
                break
            cg = 16 * npw * nspinor
            if formeig == 0:
                ok = all(recs[j][0] == cg for j in range(i + 3, end))
            else:
                ok = all(recs[i + 2 + 2 * b][0] == 16 * nband and recs[i + 3 + 2 * b][0] == cg for b in range(nband))
            if not ok:
                break
            i, nk = end, nk + 1
        if nk and i == len(recs):
            return nk
    return None


def usable(path, kind, abo_text):
    if not os.path.isfile(path):
        return False, "missing"
    recs = records(path)
    if recs is None:
        return False, "Fortran record markers broken (truncated?)"
    nk = kblocks(recs, 0 if kind == "WFK" else 1)
    if nk is None:
        return False, "k-block structure not recognised"
    m = re.search(r"^\s+nkpt\s+(\d+)\s*$", abo_text or "", re.M)
    if kind == "WFK" and m and int(m.group(1)) != nk:
        return False, "%d k-blocks but nkpt %s in the .abo" % (nk, m.group(1))
    return True, "%d k-blocks%s" % (nk, ", = nkpt" if (kind == "WFK" and m) else "")


def make_links(d, links):
    for name, target in sorted(links.items()):
        p = os.path.join(d, name)
        if os.path.islink(p):
            os.remove(p)
        elif os.path.exists(p):
            sys.exit("[abinit_restart] %s exists and is not a link; not touching it" % p)
        os.symlink(target, p)


def main():
    argv = sys.argv[1:]
    apply_ = "--apply" in argv
    clean_q = "--clean-stop" in argv
    ids = [a for a in argv if not a.startswith("--")]
    if len(ids) != 1 or (apply_ and clean_q) or any(a not in ("--apply", "--clean-stop") for a in argv
                                                    if a.startswith("--")):
        sys.exit(__doc__)
    table = json.load(open(os.path.join(HERE, "system_info.json")))["abinit"]["restart"]["steps"]
    sid = ids[0]
    if sid not in table:
        sys.exit("[abinit_restart] unknown step %s; known: %s" % (sid, " ".join(sorted(table))))
    s = table[sid]
    d = os.path.join(HERE, s["dir"])
    inp, rin = s["input"], s.get("restart_input")

    def say(action, f, why):
        print("%s %s %s" % (action, f or "-", s["dir"]))
        sys.stderr.write("[abinit_restart] %s: %s %s (%s)\n" % (sid, action, f or "", why))
        sys.exit(0)

    stems = [inp.rsplit(".", 1)[0]] + ([rin.rsplit(".", 1)[0]] if rin else [])
    abos = [p for st in stems for p in glob.glob(os.path.join(d, st + ".abo*"))]
    abo = max(abos, key=os.path.getmtime) if abos else None
    t_inp = os.path.getmtime(os.path.join(d, inp))
    fresh = abo is not None and os.path.getmtime(abo) >= t_inp
    text = open(abo, errors="ignore").read() if fresh else ""
    completed = "Calculation completed." in text
    converged = "=>converged." in text or nscf_converged(text)
    done = completed and (converged or s.get("done_if") == "completed")
    if clean_q:
        ok = completed and not done
        sys.stderr.write("[abinit_restart] %s: %s (%s)\n" % (
            sid, "clean stop before convergence" if ok else "no clean stop",
            "no current .abo" if not fresh else "%s: completed %s, done %s" % (os.path.basename(abo), completed, done)))
        sys.exit(0 if ok else 1)
    if abo is None:
        say("START", inp, "no .abo yet")
    if not fresh:
        say("START", inp, "%s is older than %s (inputs regenerated)" % (os.path.basename(abo), inp))
    if done:
        say("DONE", None, "%s complete%s" % (os.path.basename(abo), ", converged" if converged else ""))
    if not rin:
        say("RERUN", inp, "%s not finished and the step has no restart input" % os.path.basename(abo))
    outp, prevp = os.path.join(d, s["output"]), os.path.join(d, s["prev"])
    if completed:
        ok, why = usable(outp, s["kind"], text)
        if ok:
            if apply_:
                os.replace(outp, prevp)
                make_links(d, s.get("links") or {})
            say("RESTART", rin, "clean stop before convergence in %s; %s: %s -> %s%s" % (
                os.path.basename(abo), why, s["output"], s["prev"], "" if apply_ else " (dry run: not renamed)"))
        reason = "clean stop, but %s is not usable: %s" % (s["output"], why)
    else:
        reason = "%s has no 'Calculation completed.' (hard kill or crash): %s is not used" % (
            os.path.basename(abo), s["output"])
    if os.path.exists(prevp) and os.path.getmtime(prevp) < t_inp:
        reason += "; %s is older than %s (written for earlier inputs), not used" % (s["prev"], inp)
    elif os.path.exists(prevp):
        ok, why = usable(prevp, s["kind"], None)
        if ok:
            if apply_:
                make_links(d, s.get("links") or {})
            say("RESTART", rin, "%s; reusing the last good %s (%s)" % (reason, s["prev"], why))
        reason += "; %s not usable either (%s)" % (s["prev"], why)
    say("RERUN", inp, reason)


if __name__ == "__main__":
    main()
