# Finite-size decay-mode hybridization and density relaxation near a mean-field fold in an open Rydberg ensemble

Replication code, archived numerical datasets, and vector figures accompanying:

> **Xi Zhao**, *Finite-size decay-mode hybridization and density relaxation near a mean-field fold in an open Rydberg ensemble* (2026).
> Author: Xi Zhao, CAS Key Laboratory of Quantum Information, University of Science and Technology of China, Hefei 230026, China (ORCID: [0000-0003-2270-9566](https://orcid.org/0000-0003-2270-9566)).
> Preprint: [alphaXiv:2612.rydberg-decay-mode-hybridization](https://www.alphaxiv.org/abs/2612.rydberg-decay-mode-hybridization).

## Repository contents

- `code/` — Double-precision permutation-invariant Liouvillian builder (`biorthogonal_generator.py`), spectral & complex-detuning EP solvers, Schur-complement matrix continued-fraction recursion and analytic derivatives, fixed-preparation density controls, figure generators (`pra_figures.py`, `physical_effects_publication.py`), and the end-to-end verification script (`audit_p1_revision_20261212.py`).
- `data/` — Archived numerical datasets (`biorthogonal_audit/`, `coherence_mechanism/`, `coherence_response/`, `physical_effects/`, `pra_spectral/`, and `revision_audit_2026-12-12.json`).
- `figs/` — Publication vector figures (`pra_spectrum.pdf`, `pra_residues.pdf`, `pra_couplings.pdf`, `pra_coherence.pdf`, `physical_effects_publication.pdf`, `pra_ep_loop.pdf`, `pra_dynamics.pdf`).
- `tools/figure_style.py` — Shared plotting style.
- `requirements-pra.txt` — Recorded Python package versions (`Python 3.13.2`, `NumPy 2.2.6`, `SciPy 1.16.3`, `QuTiP 5.3.1`).

## Quick verification

Run from the repository root:

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -W error code/audit_p1_revision_20261212.py
```

To regenerate all seven vector figures from the archived datasets:

```sh
python3 code/pra_figures.py
python3 code/physical_effects_publication.py
```

## License

MIT License (see [LICENSE](LICENSE)).
