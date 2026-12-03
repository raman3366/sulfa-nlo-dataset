# Columns of `summary.csv` and `printed_values_index.csv`

## `summary.csv`

`summary.csv` is a comma-separated table with a header line. Fields that contain commas are quoted.

| column | meaning |
|---|---|
| `system` | system ID: `SA_Cl`, `SA_SO4`, `SA_NO3`, `SA_H2PO4`, `SA_ClO4`, `KDP_a_Fdd2`, `KDP_b_ice` or `KDP_c_midH` (see `README.md`). Some rows use `all`, a group label, or the label of a literature source. |
| `quantity` | name of the quantity. Tensor or multi-value quantities list their components in the name (for example `..._d11_d12_d15_...`), in the same order as the values. Suffixes name the protocol or run: `production_ar1083`, `1064nm`, `HSE`, `sciss0`, `LF`, `IPA` and so on. |
| `value` | the value as computed or as reported. Several values are separated by `/`. A few values are text (for example the verdict of a geometry check) or add a second unit in parentheses. |
| `unit` | unit of the value. For several values, the units are separated by `/`. `-` means dimensionless. `x KDP` means a ratio to KDP computed with the same protocol. |
| `level_of_theory` | method and settings: code and version, functional, pseudopotentials, cutoffs, k-points, bands, scissor, broadening, Cartesian frame of tensors. For literature values, the kind of experiment or calculation and the source. |
| `source_file` | the file(s) the value was read from, usually with md5, the machine label and run folder of the run, and the archive path. Paths resolve inside this dataset by the rule in `README.md`. |
| `date` | date the row was written (YYYY-MM-DD). |
| `git_commit` | commit of the authors' private working repository when the row was written (a timestamp of the record, not a commit of this dataset). |
| `note` | further detail: how the value was derived, cross-checks, caveats, and the rows it depends on (`L<n>` = line n of this file). |

- Rows are append-only. Corrections to notes are in `ERRATA.md`.
- Lines 1–120 end in LF and later lines in CRLF. Line 118 holds a stray quote (see `ERRATA.md`).
- Line numbers (`L<n>`) count the header as line 1, as `printed_values_index.csv` does.

## `printed_values_index.csv`

One entry per number printed in the article or its supplementary information.

| column | meaning |
|---|---|
| `summary_line` | line of `summary.csv` (header = line 1) |
| `system`, `quantity` | as in that line |
| `row_value` | the `value` field of that line |
| `part` | 0-based position of the printed component in a `/`-separated value; empty if the whole value is used |
| `transform` | what was applied before printing: `round:N` (N decimals), `abs` (absolute value), or empty (printed as in the row) |
| `printed` | the number as printed |
| `unit` | the unit of the row |
| `where` | `table: <table id>` for tables (ids beginning `tableS` are in the supplementary information), or the part of the text |
