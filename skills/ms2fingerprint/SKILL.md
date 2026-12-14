---
name: ms2fingerprint
description: Predict molecular fingerprints (SIRIUS/CSI, MACCS, Morgan) from tandem mass spectrometry (MS2) spectra with the MS2Fingerprint package, and optionally predict in vitro toxicity from them with MLinvitroTox. Use whenever the user wants fingerprints from MS/MS data or .mgf files, asks to install or run MS2Fingerprint, wants toxicity/hazard predictions for unknown features, or is working on small-molecule annotation where structural fingerprints from spectra would help, even if they don't name the tool.
---

# MS2Fingerprint

MS2Fingerprint predicts chemical fingerprints from MS2 spectra, using substructure and subformula prediction as an intermediate step. It handles both positive and negative mode.

Repository: https://github.com/j-a-dietrich/MS2Fingerprint

## Setup

Check first whether it is installed (it is in the shared MEDUSA environment):

```bash
python -c "from MS2FP import load_model, predict"
```

Otherwise:

```bash
git clone https://github.com/j-a-dietrich/MS2Fingerprint
pip install -e MS2Fingerprint
```

Model weights are not part of the install. Download the needed model from https://zenodo.org/records/24970820 and place it in `ms2_models/`.

## Choose a model

First, the fingerprint type:

| Fingerprint | Model name on Zenodo | `fp_size` |
|---|---|---|
| SIRIUS (CSI) | `csi` | 5000 (default) |
| MACCS | `tox21` | 167 |
| Morgan (radius 2) | `massspecgym` or `spectraverse` | 2048 |

Second, the input type:

| Model | Input | `cond_dim` |
|---|---|---|
| Mass | peaks, precursor m/z, charge | 2 |
| Formula | peaks, precursor m/z, charge, neutral molecular formula | 3 |

Use the formula model when a molecular formula is available for the spectrum (e.g. from SIRIUS, MSBuddy, MIST-CF, or the user). Otherwise use the mass model. Never make up a formula.

The CSI files are `ms2fp_mass_csi.pt` and `ms2fp_formula_csi.pt`. For other types, list `ms2_models/` to get the exact file name instead of guessing it, and pass the matching `fp_size` to `load_model`.

## Usage

### Load spectra

Every spectrum needs a precursor m/z and a charge. The examples key results by `feature_id`, so it must be present and unique; otherwise results silently overwrite each other.

```python
import torch
from matchms.importing import load_from_mgf
from MS2FP import load_model, predict

device = "cuda" if torch.cuda.is_available() else "cpu"
spectra = list(load_from_mgf("my_spectra.mgf"))

ids = [s.get("feature_id") for s in spectra]
assert None not in ids and len(ids) == len(set(ids)), "feature_id missing or duplicated"
assert all(s.get("precursor_mz") and s.get("charge") for s in spectra), "precursor m/z or charge missing"
```

If values are missing, tell the user which spectra are affected. Don't fill in a charge without their confirmation.

### Mass model

```python
mass_model = load_model("ms2_models/ms2fp_mass_csi.pt", cond_dim=2, device=device)

mass_probs = {
    spec.get("feature_id"): predict(mass_model, spec, device=device)
    for spec in spectra
}
```

### Formula model

```python
formula_model = load_model("ms2_models/ms2fp_formula_csi.pt", cond_dim=3, device=device)

# feature_id -> neutral molecular formula
formulas = {"1": "C8H10N4O2", "2": "C9H10ClN5O2"}  # replace with real formulas

formula_probs = {
    spec.get("feature_id"): predict(formula_model, spec, formulas[spec.get("feature_id")], device=device)
    for spec in spectra
    if spec.get("feature_id") in formulas
}
```

Spectra without a formula are skipped, so report how many were left out.

### Binary fingerprints

`predict` returns one probability per bit (only the 60 most intense peaks are used). Threshold at 0.5 for binary fingerprints:

```python
mass_fps = {fid: probs >= 0.5 for fid, probs in mass_probs.items()}
```

## Toxicity predictions with MLinvitroTox (CSI fingerprints only)

MLinvitroTox predicts activity in 300 ToxCast/Tox21 assays from SIRIUS/CSI fingerprints. It needs the `.itox` model (`models_v3.itox`, [Zenodo](https://zenodo.org/records/23262638)) and the CSI bit definitions (`csi_version.csv`, column `absoluteIndex`); `pip install MLinvitroTox toml` if it is not installed.

MLinvitroTox 0.3.5, the latest release, cannot load `models_v3.itox` with `Model().load()`: the v3 archive uses different file and folder names, so it fails with `There is no item named 'training_true-fps.parquet'`. Load it with this function instead. It also loads the older `mlinvitrotox_model.itox` (490 assays):

```python
import zipfile
from pathlib import Path

import numpy as np, pandas as pd
from mlinvitrotox.utils.model import Model


def load_itox(path):
    """Load an MLinvitroTox .itox model, in the layout of MLinvitroTox 0.3.5 or in the v3 layout."""
    path = Path(path)
    zf = zipfile.ZipFile(path)
    if "training_true-fps.parquet" in zf.namelist():  # old layout: the package reads it itself
        zf.close()
        model = Model()
        model.load(path)
        return model

    # v3: classifiers in class/<aeid>/FS_RandomForest/, true fingerprints in ToxCast_True_FPS.csv
    def get_path(sub_path):
        name = Path(sub_path).as_posix().replace("Feature_Selection_RandomForestClassifier", "FS_RandomForest")
        try:
            return zf.open(name)
        except KeyError as e:
            raise FileNotFoundError(e)

    model = Model(target_variable="class", ml_algorithm="")
    model.model_path, model.get_path = path, get_path
    truefps = pd.read_csv(get_path("ToxCast_True_FPS.csv"))
    bits = [c for c in truefps.columns if c.isdigit()]
    model.df_truefps = truefps[["DTXSID"] + bits].astype({b: int for b in bits})
    model.df_assay_info = pd.read_csv(get_path("selected_aeids.csv")).astype({"aeid": str})
    model.df_metrics = pd.read_csv(get_path("modeltraining_metrics.csv")).astype({"aeid": int}).sort_values("aeid")
    return model


tox = load_itox("models_v3.itox")
csi_bits = pd.read_csv("csi_version.csv", sep="\t")["absoluteIndex"].astype(int)
# training bits are named "21" in v3 and "0021" in the old model: match them by number
train_cols = [c for c in tox.df_truefps.columns if c != "DTXSID"]

fps = pd.DataFrame(np.array([p >= 0.5 for p in mass_probs.values()]).astype(int), columns=csi_bits)
fps = fps.reindex(columns=[int(c) for c in train_cols], fill_value=0)   # column order of the training data
fps.columns = train_cols
fps.index = [str(fid) for fid in mass_probs]

pred = tox.predict(fps)    # one row per feature x assay: aeid, chem_id, prediction, probability, MechanisticTarget, ...
```

This takes about 3 s per feature. Summarize per feature (number of active assays, most frequent `MechanisticTarget`). The predictions are made from *predicted* fingerprints of unidentified features: use them to rank features, not as toxicity findings.
