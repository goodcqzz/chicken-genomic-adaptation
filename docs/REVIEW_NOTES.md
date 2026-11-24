# Review notes

Record of what was changed while assembling the repository, and the known limitations
of the released code.

## 1. Changes applied to the code

| Change | Files | Reason |
|---|---|---|
| Absolute Windows paths replaced by `PROJ` / `DATA` / `DERIVED` | 8 Python, 9 R | the code could not run outside the original machine |
| WSL `cd /mnt/d/...` replaced by `${PROJ_ROOT}` | 2 shell scripts | same |
| Personal desktop path replaced by `00.raw_data/Pop.mean.2.Q.txt` | `01_structure/08_mtdna_regional.py` | same |
| Hard-coded Beagle jar path replaced by `${BEAGLE_JAR:-beagle.jar}` | `03_selection/01_selection_signals.sh` | same |
| `PROJ` header inserted at the top of each script | 8 Python, 9 R | single definition of the root |

After the rewrite, no absolute path remains in the repository. Python files compile and
R files parse without error.

## 2. Scripts that were deliberately excluded

| Excluded | Reason |
|---|---|
| `debug2.py` to `debug6.py`, `dbg_decode.R`, `debug_decode.py` | interactive debugging leftovers |

## 3. Known limitations of the released code

1. **Two runtimes.** Steps that call `bcftools`, `plink`, `selscan` or `tabix` were run
   under WSL with a conda environment named `mybios`; the R and Python steps were run on
   Windows. `03_selection/01_selection_signals.sh` and `03_selection/02_xpnsl.sh` still
   call `conda activate mybios`. This is documented in the README but not parameterised.
2. **The data tree must mirror the original layout.** Several scripts address siblings
   with `../01.vcf_qc` style paths, so `DATA_ROOT` cannot be reorganised.
3. **Scripts write into the data tree.** `02.gea/`, `03.candidate_annotation/` and
   `05.future_offset/` receive outputs, so `DATA_ROOT` must be writable.
4. **`theme_R.R` reads two tables at load time** (`integration_breeds_full_1_33.tsv` and
   `pop_region_abbr.csv`). Sourcing it therefore requires the offset integration to have
   been run once.
5. **Chinese text remains in seven files** (`01_structure/02_nj_tree.R`,
   `01_structure/08_mtdna_regional.py`, `03_selection/01_selection_signals.sh`,
   `03_selection/02_xpnsl.sh`, `03_selection/03_merge_selection_gea.py`,
   `04_offset/02_cross_validation.R`, `04_offset/03_integrate_offset.py`). Most of it is
   comments and console messages. In `08_mtdna_regional.py` and `03_integrate_offset.py`
   the region and province names are data labels that must match the input data and must
   not be translated.
6. **No unit tests.** Verification so far is limited to syntax checks and the fact that
   the scripts produced the result tables of the original analysis.
