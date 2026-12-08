---
name: spectral-alerts
description: Screen MS/MS (MS2) spectra against Spectral Alerts, fragmentation patterns linked to pesticide and contaminant substructures. Use whenever the user has an MS/MS spectrum or peak list (pasted m/z values, MGF, mzML, matchms JSON, Thermo RAW) and pesticides, agrochemicals, residues, food or environmental contaminants, or nontarget/suspect screening are of interest, even if they don't mention "Spectral Alerts". Also use for questions such as "does this fragmentation pattern look like a pesticide?" Also the matcihng algorithm can be used if the users ask for screening MS/MS patterns against a dataset. Not for MS1-only data.
---

# Spectral Alerts screening

Source: https://github.com/j-a-dietrich/Spectral-Alerts (Apache-2.0). The alerts were mined with MS2LDA 2.0. Each is a small set of fragment m/z values, sometimes with neutral losses, linked to a substructure.

A hit is a **prioritization flag for a substructure**. It is not a compound identification, a concentration, or evidence of toxicity.

## What you need

- MS2 fragment m/z values with at least 2 decimals. Unit-resolution data is not suitable.
- The precursor m/z. Without it, alerts that require neutral losses cannot match.
- Positive-mode, singly charged spectra. The alerts are all charge 1+. If the data is negative mode or multiply charged, say the library does not apply.

If precursor or polarity is unknown, ask, or run anyway and state the limitation.

## Run

```bash
git clone https://github.com/j-a-dietrich/Spectral-Alerts.git
```

Save the script below as `screen.py`. It needs only numpy.

```python
import argparse, csv, json, sys
import numpy as np

def read_mgf(path):
    spec = None
    for line in open(path, encoding="utf-8", errors="replace"):
        line = line.strip()
        if line == "BEGIN IONS":
            spec = {"meta": {}, "peaks": []}
        elif line == "END IONS":
            yield spec
            spec = None
        elif spec is None or not line:
            continue
        elif "=" in line:
            k, v = line.split("=", 1)
            spec["meta"][k.upper()] = v
        else:
            p = line.split()
            spec["peaks"].append((float(p[0]), float(p[1]) if len(p) > 1 else 1.0))

def values(xs):
    a = np.array(xs, dtype=float)
    return np.round(a[~np.isnan(a)], 2)

def contained(need, have, tol):
    return all(np.any(np.abs(have - x) <= tol + 1e-9) for x in need)

ap = argparse.ArgumentParser()
ap.add_argument("spectra", help="MGF file")
ap.add_argument("--alerts", default="Spectral-Alerts/spectral_alerts.json")
ap.add_argument("--tol", type=float, default=0.0, help="0 = repository behaviour")
args = ap.parse_args()

alerts = json.load(open(args.alerts))["ms2"]
out = csv.writer(sys.stdout)
out.writerow(["spectrum", "title", "precursor_mz", "alert", "motif_id", "score",
              "substructure_smiles", "fragments", "losses", "min_rel_intensity"])
n = no_precursor = 0
for i, s in enumerate(read_mgf(args.spectra)):
    n += 1
    meta = s["meta"]
    prec = float((meta.get("PRECURSOR_MZ") or meta.get("PEPMASS") or "0").split()[0])
    no_precursor += not prec
    if not s["peaks"]:
        continue
    mz, inten = np.array(s["peaks"], dtype=float).T
    frags = np.round(mz, 2)
    losses = prec - mz
    losses = np.round(losses[(losses >= 0) & (losses <= prec)], 2) if prec else np.array([])
    for a in alerts:
        f, l = values(a["frag_mz"]), values(a["loss_mz"])
        if contained(f, frags, args.tol) and contained(l, losses, args.tol):
            rel = [inten[np.abs(frags - x) <= args.tol + 1e-9].max() / max(inten.max(), 1e-12) for x in f]
            out.writerow([i, meta.get("COMPOUND_NAME") or meta.get("TITLE", ""), prec or "",
                          a["scientific_name"], a["motif_id"], a["matching_score"],
                          a["short_annotation"], " ".join(map(str, f)), " ".join(map(str, l)),
                          f"{min(rel, default=0):.3f}"])
print(f"screened {n} spectra; {no_precursor} without precursor m/z", file=sys.stderr)
```

```bash
python screen.py sample.mgf > matches.csv
```

### Other inputs

- **Pasted peak list:** write it to an MGF file, using the values exactly as given. Never invent intensities or a precursor; a missing intensity defaults to 1, so ignore `min_rel_intensity` in that case.

  ```
  BEGIN IONS
  PEPMASS=<precursor m/z>
  <m/z> <intensity>
  END IONS
  ```
- **mzML or matchms JSON:** convert to MGF with matchms (`load_from_mzml` or `load_from_json`, then `save_as_mgf`). Keep MS2 spectra only.
- **Thermo RAW:** convert to mzML first with [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser).
- **Interactive viewer** (for users who want the GUI): in the repository, run `pip install -r requirements.txt`, then `streamlit run spectral_alerts.py`, and upload `spectral_alerts.json` plus the spectra.

## Matching rule

An alert matches only if **all** its fragments **and all** its losses are present, after rounding both sides to 2 decimals. Intensities are not used.

- Keep `--tol 0` by default. Rounding can split nearly identical masses (e.g. 99.0049 and 99.0051). If a near miss matters, rerun with `--tol 0.01` and label the extra hits as relaxed matches.
- No noise filter is applied. A low `min_rel_intensity` (below about 0.01, a rule of thumb) means the hit may rest on noise.

## Reporting results

For each hit give the alert name, substructure SMILES, matched fragments and losses, score, and weakest matched peak. For large files, summarize counts per alert and show the top spectra.

- `matching_score` is the library's per-alert value (the app calls it "Certainty"). It is not a probability for this particular spectrum. Flag low-scoring alerts as weak.
- Alert names are substructure classes. Several (e.g. cephalosporins, chlorobenzene) occur in non-pesticides too.
- To propose candidate compounds, use the precursor mass and say that confirmation needs a reference standard or library match.
- The JSON also has assay-like fields (`nr_ahr`, `sr_p53`, etc.). The repository README does not define them, so do not report them as toxicity findings.
- **No match does not mean no pesticide.** Coverage is limited to the substructures in the library, and a single collision energy may not produce every required fragment.
