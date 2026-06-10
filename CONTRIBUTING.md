# Contributing

Thank you for your interest in contributing to this phylogenetic analysis project.

## Getting Started

1. Fork the repository and clone your fork.
2. Create a virtual environment and install dependencies:
   ```bash
   conda env create -f environment.yml
   conda activate phylo-analysis
   # or
   pip install -r requirements.txt
   ```
3. Verify the pipeline runs end-to-end before making changes:
   ```bash
   python scripts/01_fetch_sequences.py
   python scripts/02_align_sequences.py
   python scripts/03_build_tree.py
   python scripts/04_visualize_tree.py
   ```

## Code Standards

- Follow PEP 8 style conventions.
- Use descriptive variable names; avoid single-letter variables except in short loops.
- Every function must have a docstring explaining its purpose, arguments, and return value.
- Use relative paths via `pathlib.Path` — no hardcoded absolute paths.
- Scripts must be runnable from the repository root without modification.

## Data Standards

- Do not commit fabricated sequences, alignments, or tree files.
- Any new sequences must come from a reputable public database (UniProt, NCBI, Ensembl, etc.).
- Document the source and access date for any data added.
- Sequence headers must follow the established format: `>ShortLabel AccessionID | Organism`.

## Submitting Changes

1. Create a new branch for your changes: `git checkout -b feature/my-change`.
2. Write or update tests in `tests/` as appropriate.
3. Run tests before committing: `python -m pytest tests/ -v`.
4. Keep commit messages concise and descriptive (no AI-generated messages).
5. Open a pull request against `main` with a clear description of the change.

## Reporting Issues

Open a GitHub Issue describing:
- What you expected to happen
- What actually happened
- Your Python version and operating system
- Relevant error messages or log output
