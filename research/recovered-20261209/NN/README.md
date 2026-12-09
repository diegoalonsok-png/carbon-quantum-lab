# Numerical Feasibility and Error-Budget Analysis of a 50-Module Room-Temperature Diamond Quantum Computing Architecture

Author: Diego A. Kurilo, independent researcher, Carbon Quantum Lab. Reference edition R65.1. Model only / TRL 2; no fabricated hardware, measured parameters, global entanglement, demonstrated speedup or peer review.

Read `MANUSCRIPT.pdf` and `MANUSCRIPT.md` first. `results/r65_results.json`, `results/pulse_27us.csv` and `results/r65_interface.json` are the principal numerical evidence. The nominal 27 us microwave envelope is an effective Rabi-frequency model, not a calibrated electrical waveform. The 20 Python programs are in `engines/`; earlier results, the historical atlas and SVG figures are retained as comparators. In particular, symmetric readout models are superseded by the asymmetric response in R65.1. The reference results are 0.999000495882 average CZ fidelity and 0.999141742456 joint worst-state readout under fixed-q assumptions; these are not a single full-cycle success probability.

Reproduction: use the recorded Python/NumPy/SciPy/PyTorch environment, install `requirements.txt` in an isolated environment, then run `python replay_all.py`. For the latest interface alone, run `python engines/genesis_r65_interface.py`. Earlier replay was interrupted; no fresh complete replay is claimed. Stored outputs remain model evidence. All checks are software checks. Verify SHA256SUMS.txt after extraction.

See `CORRECTIONS.md`, the Carbon scientific audit log and mathematical errata. The deposit is independent of the prior C7 series. The DOI remains unreserved and licensing is proposed, subject to author rights confirmation. Computational and editorial work used AI assistance; not peer review.
