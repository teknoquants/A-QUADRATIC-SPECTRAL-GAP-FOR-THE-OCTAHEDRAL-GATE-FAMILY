# A Quadratic Spectral Gap for the Octahedral Gate Family up to Super-Polynomially Large Spin

*Low spins, resonance and commutator amplification in SU(2)*

**XISOSIS · Institutional research paper**

- **Authors:** Roger Cooperman ([ORCID 0009-0009-5011-2135](https://orcid.org/0009-0009-5011-2135)) and A.E. Petrunina V.V. ([ORCID 0009-0002-4595-736X](https://orcid.org/0009-0002-4595-736X)).
- **Version:** 1.4.1, 30 December 2026.
- **GitHub:** <https://github.com/teknoquants/A-QUADRATIC-SPECTRAL-GAP-FOR-THE-OCTAHEDRAL-GATE-FAMILY>
- **DOI:** [10.5281/zenodo.25795907](https://doi.org/10.5281/zenodo.25795907)
- **alphaXiv:** <https://www.alphaxiv.org/abs/2612.octahedral-gate-spectral-gap>
- **License:** [MIT](LICENSE).

## Contents

| File | Description |
| --- | --- |
| `Octahedral_Spectral_Gap_v1.4.1_black_gold.pdf` | Complete black-and-gold manuscript |
| `Octahedral_Spectral_Gap_v1.4.1_black_gold.md` | Editable original mathematical text |
| `Octahedral_Spectral_Gap_v1.4.1_black_gold.tex` | Editable XeLaTeX source for the black-and-gold PDF |
| `verify_gap_v140.py` | Numerical diagnostics (unchanged since version 1.4.0) |
| `verification_v140.txt` | Recorded diagnostic output (from version 1.4.0) |
| `CHANGELOG.md` | Changes between versions |
| `CITATION.cff` | Citation metadata |
| `requirements.txt` | Pinned Python dependencies |
| `LICENSE` | Full MIT license |
| `SHA256SUMS` | Integrity checksums for package files |

## Reproduce the numerical diagnostics

The recorded run used Python 3.12.16, NumPy 2.3.5, and SciPy 1.17.0.

```bash
python -m pip install -r requirements.txt
python verify_gap_v140.py
```

To capture a fresh log:

```bash
python verify_gap_v140.py > verification_reproduced.txt
```

Floating-point diagnostics are not rigorous certificates. The analytical proofs apply independently of the numerical experiments. The global uniform quadratic gap conjecture remains open.

## Build the PDF

Use a TeX distribution with XeLaTeX, Latin Modern fonts and the packages in the source.

```bash
xelatex Octahedral_Spectral_Gap_v1.4.1_black_gold.tex
xelatex Octahedral_Spectral_Gap_v1.4.1_black_gold.tex
```

The black-and-gold typesetting is separate from the mathematics in the editable Markdown.

## Repository metadata

The repository URL, DOI and alphaXiv link appear in the manuscript sources, README, `CITATION.cff`, Python module, requirements comments and recorded log, as applicable. After any change to these files, regenerate the PDF and the checksums.

## How to cite

Roger Cooperman and A.E. Petrunina V.V., “A Quadratic Spectral Gap for the Octahedral Gate Family up to Super-Polynomially Large Spin,” version 1.4.1, 30 December 2026.  
alphaXiv: <https://www.alphaxiv.org/abs/2612.octahedral-gate-spectral-gap>  
DOI: <https://doi.org/10.5281/zenodo.25795907>

## License

Copyright (c) 2026 Roger Cooperman; A.E. Petrunina V.V. The project is distributed under the MIT license. See [LICENSE](LICENSE) for the full text.
