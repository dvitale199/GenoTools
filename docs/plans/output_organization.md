# Plan: organize run outputs

Tracking issue: #341.

## Problem

An ancestry-split run writes every file flat beside `--out`, with names that differ only by suffix. A real long-read run (AD and PD phenotypes, about 10 ancestry groups each, written to one folder) produced 267 entries:

| What | Count | Needed? |
|---|---|---|
| Per-step logs, `{out}_{ANCESTRY}_{step}.log` | 159 | No: duplicated in `{out}_all_logs.log` |
| Final genotypes, `{out}_{ANCESTRY}.pgen/.pvar/.psam` | 57 | Yes |
| PCA, `.eigenval/.eigenvec` | 20 | Yes |
| Leftover HWE `{out}_{ANCESTRY}_bfile/` folders | 9 | No: a bug |
| `.related`, report, sample fate, plots, ancestry model, other logs | ~22 | Mostly yes |

Nothing in the folder says which files are final, which are safe to delete, or why a group (CAS, in that run) has logs but no genotypes.

## Goals

- A user can tell which files are the result of a run without reading code.
- Nothing GenoTools writes is left behind by accident.
- Existing pipelines that read the flat `{out}_*` names keep working until a major release.

## Target layout

Opt-in at first, written under a folder rather than a prefix:

```
{out}/
  README.txt  {name}.json  {name}_sample_fate.tsv
  final/      {ANCESTRY}.pgen/.pvar/.psam      ← the QC'd genotypes
  qc/         {ANCESTRY}.related
  pcs/        {ANCESTRY}.eigenvec/.eigenval
  model/      ancestry_model/  grid_search.txt  decisions.txt
  logs/       all_logs.log  ancestry_prediction.log  {ANCESTRY}/{step}.log
  plot_data/
  plots/
```

## Work items, in order

One sub-issue and one PR each. Each PR also updates `docs/output_files.md`, so that doc always matches the code and ends up describing the final layout. Ordered so nothing is done twice: output paths are settled before anything records them.

1. #342 Add `docs/output_files.md` describing current outputs
2. #343 Leftover `{out}_bfile/` folders (PR #340)
3. #344 Doubled `ancestry` in trained model file names
4. #345 Move per-step logs into `{out}_logs/`
5. #346 Opt-in nested layout
6. #347 `README.txt` and end-of-run summary
7. #278 JSON report records temp paths (last: steps 4–5 change the paths it would record; JSON contract change, so goldens are regenerated once)

## Open questions

- Name of the nested-layout flag (`--layout nested`, `--out-dir`, …).
- Should per-step logs also become opt-in rather than only moved?
- VCF and bfile input is converted beside the input file and never deleted. Should conversion move into the run's temporary folder? (Not yet an item.)
- Should a run warn about a stale `.{random}_tmp/` folder left by a killed run?
