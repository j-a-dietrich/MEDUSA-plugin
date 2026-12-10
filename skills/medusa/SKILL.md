---
name: medusa
description: Run the MEDUSA nontarget screening workflow on LC-HRMS/MS data, which chains spectral alert screening (optionally with new patterns from EvoSub), SubLibMatching against the WFSR library and MS2Fingerprint + MLinvitroTox toxicity predictions into one prioritized feature table. Use when the user wants to prioritize features of a (food) sample for toxicological relevance, run "the whole workflow" or MEDUSA, or combine several of the evosub, spectral-alerts, sublibmatching and ms2fingerprint skills on one dataset.
---

# MEDUSA workflow

MEDUSA is a marimo notebook (`MEDUSA.py`) in https://github.com/j-a-dietrich/MEDUSA. It runs:

1. **Spectral alerts**: the published alerts file, plus optional new patterns mined with EvoSub
2. **Screening**: features whose MS/MS spectrum contains all fragments and losses of an alert are prioritized
3. **SubLibMatching** of the selected features against the WFSR library, with the shared substructures
4. **MS2Fingerprint** (SIRIUS/CSI mass model) → **MLinvitroTox** assay predictions

Steps 3 and 4 run on the prioritized features by default.

## Setup

All tools share one environment (Python 3.11). Check with:

```bash
python -c "from spectral_alerts import load_alerts; import EvoSub, SubLibMatching, MS2FP, mlinvitrotox, marimo"
```

If that fails, from the MEDUSA folder:

```bash
pip install -r requirements.txt
pip install --no-deps -r requirements-medusa.txt
```

The resource files (alerts JSON, `WFSR-LIBRARY.mgf`, `WFSR_SubLib.json`, `ms2fp_mass_csi.pt`, `mlinvitrotox_model.itox`, `csi_version.csv`) are listed with download links in the MEDUSA README. Check they exist before running; never substitute other files.

## Run

Headless (preferred for agents):

```bash
python MEDUSA.py --sample sample.mgf --outdir results --autorun
```

Other options: `--alerts`, `--library`, `--sublib`, `--ms2fp_model`, `--itox_model`, `--csi_bits` (paths) and `--n_max_peaks` (default 50). Expect a few minutes; MLinvitroTox takes about 3 s per prioritized feature. Mining new alerts with EvoSub is only available interactively (`marimo edit MEDUSA.py`) or through the `evosub` skill; pass the saved alerts file with `--alerts`.

The sample must be positive-mode MS/MS with precursor m/z (`.mgf`, `.mzML`, `.msp` or matchms `.json`). Features without a charge are skipped by MS2Fingerprint unless the user agrees to treat them as 1+ (interactive option).

## Outputs (in `--outdir`)

| File | Content |
|---|---|
| `medusa_summary.csv` | one row per prioritized feature: `alerts`, `sublib_score`, `sublib_best_match`, `sublib_substructures`, `assays_active`, `top_targets` |
| `screening_hits.csv` | every feature–alert hit |
| `sublibmatching.csv` | all library matches above the score threshold (default 0.5) |
| `mlinvitrotox_predictions.csv` | all assay predictions |
| `prioritized_pints.json` | all sample spectra with PINTS prioritization fields |
| `alerts_used.json` | the alerts that were used |

## Reporting

- Start with the counts: features in the sample, prioritized features, features with a library match.
- Rank features by combining the evidence: an alert hit plus a high-scoring library match sharing the alert's substructure is the strongest; tox predictions add a hazard dimension.
- Every result is a prioritization, not an identification or a toxicity finding: alerts flag substructures, library substructures are MS2X approximations, and MLinvitroTox works on predicted fingerprints. Recommend confirmation with reference standards.
- No alert hit does not mean the feature is harmless: alerts cover a limited set of substructures.
