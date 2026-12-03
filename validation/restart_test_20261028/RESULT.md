# QE restart test on a production run (28 Oct 2026, snlo-v1) — PASS

Job `KDP_c_midH-qe_relax` (production fixed-cell relax, `vm/submit_system.py`, 16 ranks, -nk 4) was interrupted three ways:

| Segment | How it ended | Next segment started with |
|---|---|---|
| seg0 | clean stop: `KDP_c_midH.EXIT` created after 3+ BFGS steps ("Program stopped by user request") | checkpoint of `tmp/KDP_c_midH.*`, then `relax_fixedcell.restart.in` |
| seg1 | SIGKILL of pw.x (job marked failed, as for a crash) | `sulfa-queue retry --resume`: restore snapshot, restart |
| seg2 | forced hard reboot of the VM (`systemctl reboot --force --force`) | runner on boot: "was running before a reboot/crash; charged 40 s" -> restore snapshot, restart |
| seg3 | converged ("End final coordinates") | — |

Comparison with the uninterrupted reference (`cal-r1-kdpc-relax-ref`, same input, same VM):

| | reference | interrupted production |
|---|---|---|
| BFGS | converged in 12 scf cycles and 11 bfgs steps | same |
| Final energy | -593.2488528416 Ry | -593.2488528416 Ry |
| Total force | 0.000255 Ry/bohr | 0.000255 Ry/bohr |
| Final positions (crystal) | — | max abs difference 7e-10 |

Files: `production/relax_fixedcell.seg{0..3}.out`, `reference/relax.out`, `runner_logs/` (wrapper logs and status.json).
