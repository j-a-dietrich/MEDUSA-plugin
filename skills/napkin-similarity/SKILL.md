---
name: napkin-similarity
description: Compute the NapkinSimilarity score between MS/MS spectra, a simple compression-style similarity on fragments and neutral losses that also reports which shared fragments drive the score. Use when the user wants to compare MS/MS spectra, build a similarity matrix, cluster spectra or do plain spectral library matching. If the user wants to know which substructure a query shares with a library hit, use the sublibmatching skill instead.
---

# NapkinSimilarity

Source: https://github.com/j-a-dietrich/NapkinSimilarity

Matching fragments (within `ppm`) and matching neutral losses each contribute the mean of their two intensities. The fragment and loss similarities are `2 * shared / (total of spectrum 1 + total of spectrum 2)`, and the final score is their average (0 = nothing shared, 1 = identical).

## Setup

Check first whether it is installed (it is in the shared MEDUSA environment):

```bash
python -c "import NapkinSimilarity"
```

Otherwise:

```bash
pip install git+https://github.com/j-a-dietrich/NapkinSimilarity.git matchms
```

## Usage

```python
from matchms.importing import load_from_mgf
from NapkinSimilarity import score_spectra

spectra = list(load_from_mgf("spectra.mgf"))     # needs precursor_mz for the losses
score, match_mz, match_score, certainty = score_spectra(spectra[0], spectra[1], ppm=10)
```

- `score`: 0–1 similarity.
- `match_mz`: m/z of the shared fragments, taken from the second spectrum; `match_score`: their contribution (mean intensity). Sort by `match_score` to find the fragments that drive the match.
- `certainty`: `k / (k + |n1 - n2|)` with k shared peaks, averaged over fragments and losses; low when the spectra have very different peak counts.

Normalize intensities consistently (e.g. to the base peak) before comparing spectra from different sources.

### Many comparisons

`score_spectra` extracts the peaks on every call. For a library search, pack the library once and score each query against all of it in one compiled, parallel call (much faster than a Python loop over pairs):

```python
from NapkinSimilarity import prepare_library, prepare_spectrum, score_against_library, score_prepared

library = prepare_library([prepare_spectrum(s) for s in references])
scores, certainty, n_peak_matches = score_against_library(prepare_spectrum(query), library, ppm=10)
hits = scores.argsort()[::-1][:10]
# matched fragments of one hit: score_prepared(prepare_spectrum(query), prepare_spectrum(references[k]))
```

For matrices, prepare each spectrum once:

```python
import numpy as np
from NapkinSimilarity import prepare_spectrum, score_prepared

prepared = [prepare_spectrum(s) for s in spectra]
n = len(prepared)
matrix = np.zeros((n, n))
for i in range(n):
    for j in range(i, n):
        matrix[i, j] = matrix[j, i] = score_prepared(prepared[i], prepared[j], ppm=10)[0]
```

The score is nearly but not exactly symmetric (the ppm window is taken from the first spectrum).
