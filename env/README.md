# Environment Configuration

This directory is reserved for environment-related files, documentation, and platform-specific configurations.

## Conda Environment Setup
To replicate the environment for this project, run the following command from the repository root:
```bash
conda env create -f environment.yml
conda activate phylo-analysis
```

## Pip Requirements
Alternatively, you can install the dependencies via pip:
```bash
pip install -r requirements.txt
```

## External Tools
Certain alignment steps in this workflow can run using external tools like MAFFT or MUSCLE. If using local runs of these tools, ensure their executables are added to the system PATH.
