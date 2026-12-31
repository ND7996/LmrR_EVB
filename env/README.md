# Environment specifications

This directory *declares* the software environment. It never contains one.

A 230 MB Linux conda environment was previously committed at
`charges/.conda/` (8949 files, from commit `23986a5`). It was created by
VS Code's Python extension, whose default is to place a new environment inside
the folder you have open, and it was then committed along with everything else.
It has been removed from the working tree and from the index, and `.gitignore`
now blocks `.conda/` and `.venv/`. The blobs still sit in the git history --
see the repository root `README.md` for the history-rewrite task.

## Which file do I use?

| File | Use for |
|---|---|
| `environment.yml` | Full stack: QM notebooks in `charges/` and `QM/` (veloxchem, xtb, dftd4, openmm, rdkit). Conda/mamba only. |
| `requirements.txt` | Analysis-only subset in a plain `venv` (plots, CSV/JSON, LaTeX tables). No QM engines. |
| `requirements-pip.txt` | pip extras layered inside the conda env by `environment.yml`. |
| `Dockerfile` | Containerised build of `environment.yml`. |

## Conda / mamba (full stack)

```bash
mamba env create -f env/environment.yml
conda activate lmrr-evb
python -m ipykernel install --user --name lmrr-evb --display-name "LmrR EVB"
```

## venv (analysis only)

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r env/requirements.txt
```

## Docker

```bash
docker build -f env/Dockerfile -t lmrr-evb .
docker run --rm -p 8888:8888 -v "$PWD":/work lmrr-evb
```

## Not covered here

The Q suite (`qprep5`, `qdyn5`, `qfep5`) and Qtools (`makeFEP.py`,
`q_genrelax.py`, `q_genfeps.py`, `q_mapper.py`, `q_analysefeps.py`) are the
EVB production stack and live on the compute cluster, not in this image.
Record their versions in `concerted/README.md` before submission -- the
manuscript Methods currently cites Q without a version string.
