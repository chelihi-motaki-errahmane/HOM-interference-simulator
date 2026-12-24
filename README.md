# Hong-Ou-Mandel interference: a simulation study

Two identical photons entering a 50:50 beam splitter from different ports leave together. This repository simulates
the effect three independent ways (NumPy wave packets, Perceval Fock-space circuits, QuTiP operator algebra) and studies how the
dip visibility depends on photon indistinguishability, beam-splitter ratio and loss.

![HOM dip](figures/fig1_dip_and_fits.png)

## Main results (reproduced by the code)
| Quantity | Result |
|---|---|
| Dip shape | Gaussian, FWHM = 4·sqrt(ln 2)·σ_t = 3.330 σ_t at every pulse duration |
| Visibility | V = I (fits: 1.000, 0.900, 0.500 for I = 1, 0.9, 0.5); NumPy and Perceval agree to ~1e-16 |
| Beam splitter 45:55 | V_max = 0.980 (formula 2RT/(R²+T²), reproduced by Perceval) |
| Photon loss T | V unchanged; two-photon rate ∝ T² |
| QuTiP check | |1,1> → (|2,0> − |0,2>)/√2 |

## Quick start
```bash
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python hom_simulation.py     # original script: figures/hom_dip.png + Perceval check
python hom_analysis.py       # extended analysis: figures/fig1..fig4, results/results.json (~10 s)
```

## Repository layout
```
hom_simulation.py   NumPy wave-packet model + Perceval cross-check
hom_analysis.py     fits, visibility sweeps, loss / beam-splitter imbalance, Mach-Zehnder, QuTiP check
figures/            PNG outputs         results/   JSON numbers behind every figure
report/             report.tex, report.pdf (6 pages: theory, method, results, limits)
```
Build the report: `cd report && pdflatex report.tex && pdflatex report.tex`.

## Theory in three lines
Amplitudes of "both transmitted" (+1/2) and "both reflected" (−1/2) cancel for identical photons. For Gaussian
wave packets P_coinc(τ) = ½[1 − I·exp(−τ²/4σ_t²)]; visibility V = 1 − 2P_coinc(0) = I.

## Limitations
Lossless ideal components unless varied explicitly; no detector noise or dark counts; Gaussian wave packets;
two photons only. Agreement between NumPy and Perceval checks that the implementations are consistent, it is not an experimental validation.
The 50 % classical-visibility limit is quoted from the literature, not simulated.

## References
Hong, Ou, Mandel, PRL 59, 2044 (1987); Heurtel et al., Quantum 7, 931 (2023), arXiv:2204.00602 (Perceval);
Johansson, Nation, Nori, CPC 183, 1760 (2012) (QuTiP); Knill, Laflamme, Milburn, Nature 409, 46 (2001).
(Only the Perceval reference was re-checked online; verify the others before submission.)

## Citation / licence
MIT licence. If you use this code, cite the libraries above. Simulation only: no experimental data.
