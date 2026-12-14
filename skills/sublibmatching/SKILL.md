---
name: sublibmatching
description: Run SubLibMatching, MS/MS (MS2) library matching that suggests which substructure a query spectrum shares with an annotated reference spectrum. Use for .mgf or .msp spectra when the user wants substructure-level library matches, analogue or partial matches, fragment importance, matches against the WFSR food-contaminant library, or to build a substructure library (SubLib JSON), even if they don't name SubLibMatching.
---

# SubLibMatching

Source: https://github.com/j-a-dietrich/SubLibMatching (Apache-2.0)

For each query/reference pair it computes the NapkinSimilarity score, ranks the shared fragments by their contribution, and looks up the precomputed substructure (from MS2X) of the top fragments of the reference spectrum. Substructures are approximations (graph search plus BertzCT ranking), not confirmed identifications. Say so when reporting them.

## Setup

Check first whether it is installed (it is in the shared MEDUSA environment):

```bash
python -c "from SubLibMatching import SubLibMatching"
```

Otherwise (also installs MS2X and NapkinSimilarity):

```bash
pip install git+https://github.com/j-a-dietrich/SubLibMatching
```

## Resources

- WFSR food-contaminant library (6993 spectra, positive mode): https://gnps.ucsd.edu/ProteoSAFe/gnpslibrary.jsp?library=WFSR-LIBRARY
- Its precomputed substructure library `WFSR_SubLib.json`: https://zenodo.org/records/24744937

A SubLib only works with the library it was built from (it is keyed by `spectrum_id` and reference m/z).

## Match queries

Reference spectra need `spectrum_id`; all spectra need `precursor_mz` (for the losses).

```python
from matchms.importing import load_from_mgf
from rdkit import Chem
from SubLibMatching import SubLibMatching

matcher = SubLibMatching("WFSR-LIBRARY.mgf")      # REFERENCE spectra: path or list of matchms spectra
matcher.init_ref_library("WFSR_SubLib.json")
queries = list(load_from_mgf("queries.mgf"))

df = matcher.predict(queries, threshold=0.5, top_X=3, ppm=10, progress=True)
df["ref_name"] = [matcher.ref_spectra[i].get("compound_name") for i in df["ref_idx"]]
df["match_substructure"] = [[Chem.MolToSmiles(m) if m is not None else None for m in mols]
                            for mols in df["match_substructure"]]
df.to_csv("matches.csv", index=False)
```

- One row per pair with `score > threshold` and at least one shared fragment: `query_idx`, `ref_idx` (list positions), `score`, `match_mz` and `match_score` of the top `top_X` fragments, `certainty_score`, `match_substructure` (`None` where the library has no substructure for that fragment).
- Matching takes a few milliseconds per query against the full WFSR library (the first call also compiles the scoring and packs the references, ~1 s); loading the library and SubLib takes longer, so reuse one matcher for many queries.
- `symmetric=True` skips pairs with equal indices, for matching a list against itself.
- Every matched reference `spectrum_id` must be in the SubLib, or you get a `KeyError`.

## Reporting

Per query, report the best few references (name, score) and the substructures of the top fragments. A high score suggests a close analogue or the same compound; a lower score with a meaningful shared substructure suggests a related compound. Neither is an identification without a reference standard.

## Build a SubLib for another library

Each reference spectrum needs `spectrum_id` and `smiles`. The author reports about 8.5 hours for the WFSR library, so try a small subset first.

```python
from SubLibMatching import SubLibMatching

SubLibMatching([]).create_ref_library("my_library.mgf", outfile_name="my_SubLib")   # writes my_SubLib.json
```

The JSON is written only at the end, so split large libraries into chunks and merge the dictionaries. `metakey`/`metavalue` restrict the build to spectra whose metadata field contains a value (e.g. `metakey="compound_name", metavalue="CE45"`).

## Citation

The repo lists its citation as "coming soon". When using the WFSR library, also cite https://doi.org/10.1021/acs.analchem.5c03020.
