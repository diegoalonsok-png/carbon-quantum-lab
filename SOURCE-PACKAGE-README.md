# Carbon Quantum Lab — Complete computational source collection

Researcher: Diego A. Kurilo. Source snapshot: 5305eee301658548b0311e22c1490c98641db608, 9 December 2026.

This compact archive contains all 268 individually tracked source files (264 Python, 1 Jupyter notebook, 3 JavaScript), 38 supporting documentation, dependency and selected audit data files, and this package README and manifest. Paths and original Git blob bytes are preserved. No source was rewritten. The archive is for inspection and reproducibility, not a blanket claim of physical validity, portability, independent execution or a new software licence. Consult author and applicable file-specific terms before redistribution. No hardware measurements are claimed.

For the complete data, figures, historical binary archives and other inputs, download the full pinned repository: https://github.com/diegoalonsok-png/carbon-quantum-lab/archive/5305eee301658548b0311e22c1490c98641db608.zip . The compact package does not unpack code embedded in the eight tracked ZIP files. Historical scripts may rely on data or paths not included here; use the full archive as needed. Review code and run in isolated environments, since some engines overwrite outputs.

## Verification

See SOURCE-PACKAGE-MANIFEST.json for source paths, byte counts and Git object SHA-1 hashes. From a Git-enabled shell, compare `git hash-object path/to/file` against the corresponding value. These are Git object hashes, not bare SHA-1/SHA-256 of file contents. The manifest lists all original files in this package; the two package metadata files themselves are not listed.

## Selected GENESIS EN reproducibility check

From the extracted package root, run with Python 3:

```sh
python research/genesis-en-audit-20261209/recheck.py research/recovered-20261209/EN/results.json research/recovered-20261209/EN/fresh-seed/results.json
````

Compare with research/genesis-en-audit-20261209/recheck-results.json. This checks the statistical model, not a physical device. The original frozen research record remains in the full repository and its locked snapshot: https://github.com/diegoalonsok-png/carbon-quantum-lab/tree/b541e122a03638750785129a25c628f217568ac9 . The lock manifest refers to that full research record; it is not an integrity manifest for this reduced download.

## Citation

GENESIS EN: https://doi.org/10.5281/zenodo.24992785 ; distinct GENESIS NN report: https://doi.org/10.5281/zenodo.24990329 . See CITATION.cff and the DOI register. Exact Zenodo deposit-file concordance remains pending. Cite the version corresponding to the research used.
