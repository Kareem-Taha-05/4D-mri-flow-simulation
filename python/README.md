# python/

Independent Python implementations used to cross-check the KomaMRI results (see reports/kareem/08-python-crosscheck.md).

| file | what it is | run time |
|---|---|---|
| `bloch_python.py` | Independent NumPy Bloch solver (Rodrigues rotation + exact relaxation) with six built-in validation tests. Saves `results/figures/bloch_validation.png`. | about 2 min |
| `crosscheck_python_vs_koma.py` | Compares the solver with the numbers printed by the Koma scripts 03 to 05 (prints a table and PASS or FAIL). | 3 s |
| `koma_reference.py` | Writes `results/koma_reference.csv` (analytic targets for a different gradient design: 2 ms lobes, VENC 0.6 m/s). | 2 s |
| `pc4d_sim.py` | 2D + time phase-contrast simulator: analytic per-spin phase, explicit 2D k-space sum, noise, reconstruction. Saves figures 1 to 3 in `results/figures/`. It is not a Bloch simulation (no RF, no relaxation, ideal gradients). | 30 s |
| `demo_2d.py` | Interactive 2D demo (a slice of the artery) on top of `pc4d_sim.py`: signal retained, phase difference, measured velocity map, error map, radial profile, numbers, wall shear stress. `python demo_2d.py` opens an interactive window (sliders for cardiac phase, VENC, fluctuation; buttons for flow, pixel size, noise; needs tkinter); `python demo_2d.py --cycle` shows the whole cardiac cycle; `python demo_2d.py --save out.png` saves a snapshot without a window. | about 0.5 s per update |

Run from this folder with the virtual environment active (`numpy`, `scipy`, `matplotlib`). Phase sign convention: this solver's phase is the negative of Koma's (a global sign).
