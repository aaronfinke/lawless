# lawless task for ccp4i

A ccp4i (classic CCP4 interface) task for lawless. It installs into your own
`~/.CCP4` area. Nothing is written into the CCP4 installation, and CCP4 does
not need rebuilding: ccp4i looks in `~/.CCP4/CCP4I_TOP` before its own
directories and reads `~/.CCP4/unix/modules.def` after its own menu file.

## Install

Build lawless first, then:

```sh
gui/ccp4i/install.sh --pointless ~/pointless/pointless
```

| option | default | |
|---|---|---|
| `--lawless PATH` | `build/lawless` in this tree | lawless executable, stored as an absolute path |
| `--pointless PATH` | `pointless` on ccp4i's PATH | POINTLESS used when "Run POINTLESS first" is ticked |
| `--uninstall` | | removes everything the script installed |

Restart ccp4i. The task is **Scale Laue or Neutron Data (Lawless)** under
*Data Reduction and Analysis*, and **Lawless** in the *Program List*. The help
button opens `lawless.html`.

It installs:

```
~/.CCP4/CCP4I_TOP/tasks/lawless.tcl       GUI layout and input checks
~/.CCP4/CCP4I_TOP/tasks/lawless.def       parameters and defaults (exe paths filled in)
~/.CCP4/CCP4I_TOP/templates/lawless.com   keyword template
~/.CCP4/CCP4I_TOP/scripts/lawless.script  run script
~/.CCP4/CCP4I_HELP/programs/lawless.html  help
~/.CCP4/unix/modules.def                  menu entries
```

If you already have a `~/.CCP4/unix/modules.def` that this script did not
write, it is left alone. Merge the entries from `modules.def.in` into it by
hand: renumber `MODULE_*` and `TASK_*`, and update `N_MODULES` and `N_TASKS`.

Rerun `install.sh` after rebuilding lawless at a different path, or after
editing any file here. ccp4i reads the installed copies, not these.

### POINTLESS version

Use a POINTLESS newer than 1.13.6. The 1.13.6 that ships with CCP4 9 drops the
wavelength column, and lawless then refuses to run any `LAUE` normalisation.
1.16.1 keeps it.

## What the task runs

```
[POINTLESS]  ->  lawless  ->  [ctruncate on each merged file]
```

- **POINTLESS** (optional). Choose *copy* to keep the space group in the file,
  or *symmetry* to have POINTLESS determine it.
- **lawless**. The keywords come from `templates/lawless.com`.
- **ctruncate** (on by default) runs when merged output is wanted. It adds
  `F`/`SIGF`, and anomalous columns when Friedel pairs are kept. They are kept
  unless `ANOMALOUS OFF` is set, and `PROBE NEUTRON` sets that by default.

### Output files

Output file names start with the job's file root, `<PROJECT>_<jobid>`.

| file | |
|---|---|
| HKLOUT | merged data (through ctruncate if ticked). Several datasets give `<HKLOUT root>_<dataset>.mtz` |
| `<HKLOUT root>_unmerged.mtz` | scaled unmerged data, when *unmerged* or *both* is chosen |
| `<root>_LAMBDANORM.plt` etc. | gnuplot scripts, view with `gnuplot -p <file>` |
| `<root>_normplot.xmgr` etc. | xmgrace/loggraph plots |
| `<root>.scales`, `<root>_rogues.log` | scale factors, rejected outliers |
| `<root>_lawless.xml`, `<root>_ctruncate.xml`, `<root>_pointless.xml` | XMLOUT |

lawless writes its `.plt` files under fixed names in the current directory.
The script therefore runs lawless in a scratch directory under the CCP4i
TEMPORARY area, then moves the files into the project directory.

## Checks before running

The task refuses to run, with a message, if:

- the lawless executable is missing, or an absolute POINTLESS path is not
  executable;
- a wavelength normalisation is chosen without `NORMLAMREF`;
- Chebyshev ranges are incomplete, overlap, have `min >= max` or a negative
  degree, or there are more than 5 of them;
- the GP range has `min >= max`;
- *Wavelength normalisation only* (`LAMBDAONLY`) or `SDLAMBDA` is chosen
  without a normalisation;
- a batch exclusion is incomplete.

A reference wavelength outside every Chebyshev range is only a warning, as it
is in lawless.

## Continuation lines

The template writes every keyword on one line. The aimless keyword reader does
not join `-` continuation lines:

- `resolution -` followed by `high 2` silently drops the limit;
- `exclude batch -` is a syntax error.

CCP4's own aimless ccp4i template uses both forms, so its batch exclusions fail
with CCP4 9 aimless too.

## Tested

All six jobs below were run end to end through `ccp4ish -r <jobdef>`, in a
throwaway `HOME`, on `test_data/ca_thio`. Each finished with status 1. The
Chebyshev job gives the same statistics as the same deck run directly.

| job | settings |
|---|---|
| 1 | two-range Chebyshev, resolution limits, `SCALES BATCH`, ctruncate, merged + unmerged |
| 2 | `PROBE NEUTRON TOF`, GP (Matérn, 40 bins), `LORENTZ 0`, batch exclusions (list and range), `SDLAMBDA`, unmerged only |
| 3 | POINTLESS 1.16.1 *copy*, `SCALES CONSTANT`, anomalous on, merged only, no ctruncate |
| 4 | Chebyshev with default anomalous, ctruncate with anomalous columns |
| 5 | `LAMBDAONLY` with GP |
| 6 | `ONLYMERGE` of job 5's unmerged output |

ccp4i2 is not covered yet.
