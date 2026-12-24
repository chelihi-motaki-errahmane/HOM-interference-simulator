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
## Theory in three lines

Amplitudes of "both transmitted" (+1/2) and "both reflected" (−1/2) cancel for identical photons (HOM effect).
For Gaussian wave packets P_coinc(τ) = ½[1 − I·exp(−τ²/4σ_t²)]; visibility V = 1 − 2P_coinc(0) = I.
