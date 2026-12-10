# MEDUSA-plugin

![Medusa](assets/Logo.jpg)

A skill set that lets AI agents run nontarget screening of MS/MS data with the MEDUSA tools: mining and screening spectral alerts, substructure-aware library matching, fingerprint prediction and toxicity prioritization.

---

# 🧰 Skills

| Skill | Tool | Use it to |
|---|---|---|
| [`medusa`](skills/medusa/SKILL.md) | [MEDUSA](https://github.com/j-a-dietrich/MEDUSA) | run the whole workflow on a sample and get one prioritized feature table |
| [`spectral-alerts`](skills/spectral-alerts/SKILL.md) | [SpectralAlertViewer](https://github.com/j-a-dietrich/SpectralAlertViewer) | screen MS/MS spectra for fragmentation patterns of pesticide and contaminant substructures |
| [`evosub`](skills/evosub/SKILL.md) | [EvoSub](https://github.com/j-a-dietrich/EvoSub) | mine a new MS/MS pattern (alert) for any substructure from an annotated library |
| [`sublibmatching`](skills/sublibmatching/SKILL.md) | [SubLibMatching](https://github.com/j-a-dietrich/SubLibMatching) | library matching that shows which substructure a query shares with the reference |
| [`napkin-similarity`](skills/napkin-similarity/SKILL.md) | [NapkinSimilarity](https://github.com/j-a-dietrich/NapkinSimilarity) | compare MS/MS spectra, build similarity matrices |
| [`ms2x`](skills/ms2x/SKILL.md) | [MS2X](https://github.com/j-a-dietrich/MS2X) | annotate the fragments of spectra of known compounds with substructures |
| [`ms2fingerprint`](skills/ms2fingerprint/SKILL.md) | [MS2Fingerprint](https://github.com/j-a-dietrich/MS2Fingerprint) + MLinvitroTox | predict SIRIUS/CSI, MACCS or Morgan fingerprints from MS/MS, and assay-level toxicity from them |

Each skill tells the agent how to check for and install its tool, how to run it, and how to report the results without overclaiming (alert hits and library substructures are prioritization flags, not identifications).

# 🛠 Environment

All tools run in one Python 3.11 environment. Agents check for it first and install only what is missing. To set it up yourself:

```bash
git clone https://github.com/j-a-dietrich/MEDUSA
cd MEDUSA
conda create -n medusa python=3.11
conda activate medusa
pip install -r requirements.txt
pip install --no-deps -r requirements-medusa.txt
```

Model and library files (WFSR library, SubLib, MS2Fingerprint and MLinvitroTox models) are listed with download links in the [MEDUSA README](https://github.com/j-a-dietrich/MEDUSA#files-the-workflow-uses).

# 🤖 Usage

Copy or link the `skills/` folders into the skills directory of your agent. The plugin was tested in Vibe (Mistral) and Antigravity (DeepMind); any agent that supports `SKILL.md` skills can use it.

# 👉 Examples

Prompts that trigger the skills:

- "Here is `tomato_200ppb.mgf`. Which features could be pesticides, and how toxic might they be?" → `medusa`
- "Does this spectrum look like an organophosphate?" (with a pasted peak list and precursor m/z) → `spectral-alerts`
- "Find an MS/MS pattern for triazines in `WFSR-LIBRARY.mgf` and screen my sample with it." → `evosub`, then `spectral-alerts`
- "Match my unknowns against the WFSR library and tell me what substructures they share with the hits." → `sublibmatching`
- "Predict MACCS fingerprints for these spectra." → `ms2fingerprint`
