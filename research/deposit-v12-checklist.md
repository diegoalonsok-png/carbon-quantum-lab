# Deposit preparation checklist — CQL (historical; superseded)

**Do not prepare a separate v1.2 deposit. See [Zenodo v3 checklist](deposit-v3-checklist.md).**
2 December 2026. Draft only; Zenodo v1.1 DOI remains unchanged.
- Obtain original PDF/DOCX and source illustrations; preserve exact bytes and document provenance and rights. Recovered transcriptions are not originals. Do not include provisional patent drafts unless explicitly approved for public release.
- Include the selected manuscript, code, environment, datasets, GDSII, figures, evidence limits and license inventory. Verify against the external v1.1 record before claiming completeness.
- From a clean checkout, run `python research/package_checksums.py > SHA256SUMS`; verify with `sha256sum -c SHA256SUMS`. Archive the commit ID. Regenerate checksums if the package changes; package-level manifest must cover only included files.
- A new Zenodo version is a separate version record; do not overwrite the existing version. Upload and publish only after author approval of exact files.
- arXiv: prepare a manuscript and supplements; category selection and submission depend on arXiv rules and author account. No submission, endorsement, DOI, or acceptance claimed.
