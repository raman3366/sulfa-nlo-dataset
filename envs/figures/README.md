# Figure environment

The figures of the article were rendered by the scripts in `paper/figures/scripts/` on the authors' control computer
(label `arya`): Ubuntu 24.04 LTS, aarch64, with the distribution's packages, not a virtual environment. The lock of
this stack, with an install line and a version check, is `envs/figures_lock.txt`; the files here are its sources.

- `apt-packages.tsv`: the Ubuntu packages and versions used (`dpkg-query`), among them `python3` 3.12.3,
  `python3-matplotlib` 3.6.3-1ubuntu5, `python3-numpy` 1:1.26.4+ds-6ubuntu1 and `libfreetype6` 2.13.2.
- `fonts-md5.txt`: the md5 of the Arial font files, from `ttf-mscorefonts-installer` 3.8.1ubuntu1.
  `figcommon.setup_style` registers them from `/usr/share/fonts/truetype/msttcorefonts/`. `fig5_local_fields`
  (Fig. 1 of the article) also uses matplotlib's bundled STIXGeneral for one sign.
- `fig1_geometry.py` (step 1 of `fig1_packing`, Fig. 4 of the article) ran on `piserver` in the Python environment of
  `envs/analysis/`
  (`requirements-pi.txt`: ASE 3.29.0, numpy 2.5.4).

**What reproduces where.** With this stack, the scripts reproduce the rendered PDF and PNG files byte for byte (their
md5 values are in `paper/figures/README.md` and the `TRACE_*.md` files). In any other environment, for example
another matplotlib version or a system without Arial, every plotted and checked number is the same (the check JSON
files in `paper/figures/scripts/out/`), but the rendered bytes differ, and so does the label line pitch recorded in
`fig2_check.json` (`klabel_layout/line_pitch_pt`), which depends on the font metrics.
