---
name: evosub
description: Mine MS/MS fragmentation patterns (fragments and neutral losses) that are characteristic of a substructure with EvoSub, an evolutionary algorithm run on an annotated spectral library (MGF/MSP with SMILES). Use when the user wants an MS/MS pattern, motif or "spectral alert" for a substructure, compound class, SMILES/SMARTS, compound names, CAS numbers or InChIKeys, or wants to know which fragments or losses are specific for a substructure, even if they don't name EvoSub.
---

# EvoSub

EvoSub searches an annotated MS/MS library for a small set of fragments and losses that occurs in the spectra of compounds containing a query substructure and as rarely as possible in the other spectra. The result can be used as a spectral alert for screening (see the `spectral-alerts` skill).

Source: https://github.com/j-a-dietrich/EvoSub

## Setup

Check first whether it is installed (it is in the shared MEDUSA environment):

```bash
python -c "import EvoSub"
```

Otherwise:

```bash
git clone https://github.com/j-a-dietrich/EvoSub
pip install -e EvoSub
```

## Run (headless)

Never launch the Streamlit app (`streamlit run EvoSub/app.py`) unless the user asks for the GUI.

```python
from EvoSub import run_evolution

specs, motifs, n_rounds, stop_reason, best_fitnesses = run_evolution(
    "library.mgf",               # .mgf/.msp path or list of matchms spectra; needs smiles + precursor_mz
    ["N1=C(NC(=O)NS(=O)=O)N=C(C)N=C1(OC)"],   # one or more queries; a spectrum matches if ANY matches
    input_type="smarts",         # "smarts": substructure search with the given SMILES
    n_generations=500,
    n_motifs=100,
    max_iterations=1,
    min_compounds=1,
    tp_base=27,
    fp_penalty=4,
    motif_weight=0.001,
    frag_input=True,
    loss_input=True,
    min_weight=50,
    max_weight=250,
    precision=2,
    count_threshold=1,
    n_elites=2,
)
print(stop_reason)
```

- `motifs` has one entry per captured spectrum (the pattern of the round that captured it), each a list of tokens such as `"frag@121.07"` and `"loss@46.01"`. Deduplicate with `list(dict.fromkeys(map(tuple, motifs)))`.
- `specs` are the library spectra each pattern captured; report their compound names/SMILES so the user can judge the pattern.
- `best_fitnesses` has the best fitness of each round; `stop_reason` says why the search ended. If no pattern was found, report the stop reason instead of retrying blindly.
- The library spectra are filtered first: spectra without precursor m/z are dropped and peaks below 1 % relative intensity removed.

## Parameter guidance

- `input_type`: `"smarts"` (substructure; give it as SMILES), `"smiles"` (exact SMILES string), `"compounds"` (names, case-insensitive), `"cas"`, `"inchikey"`.
- Fitness = `TP * tp_base + TP * n_tokens * motif_weight - FP * fp_penalty` (TP/FP: matching/non-matching library spectra that contain the whole pattern). Raise `fp_penalty` (or lower `tp_base`) for more specific patterns, the reverse for more sensitive ones. `mass_weight` is currently not used.
- `max_iterations`: number of rounds. After each round the captured spectra are removed and a new pattern is searched for the rest, giving several patterns for structurally diverse classes.
- `min_compounds`: stop when no more than this many matching spectra are left.
- `count_threshold`: a token is only used if it occurs in more than this many matching spectra.
- `min_weight`/`max_weight`: fragment m/z window (exclusive); losses are not filtered by it. `precision`: decimals used for rounding (keep 2 to be compatible with spectral alert screening).
- The algorithm is stochastic: runs can give different patterns. Run it two or three times when the result matters, and compare.

## Use the pattern for screening

```python
from spectral_alerts import alert_from_motif, save_alerts, screen_spectra

alerts = [alert_from_motif(m, "sulfonylurea", "N1=C(NC(=O)NS(=O)=O)N=C(C)N=C1(OC)", motif_id=f"evo_{k}")
          for k, m in enumerate(dict.fromkeys(map(tuple, motifs)))]
save_alerts(alerts, "evosub_alerts.json")       # MotifDB format, readable by MS2LDA and the Spectral Alerts viewer
hits = screen_spectra(alerts, sample_spectra)
```

Patterns come from library spectra: they are only as good as the library annotation and its collision energies (garbage in, garbage out). Report how many library spectra a pattern captures (TP) and how many it wrongly captures (FP), e.g. by screening the library itself with `screen_spectra(alerts, library_spectra)`.
