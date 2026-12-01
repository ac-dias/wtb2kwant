# Installation

## Requirements

-   Python $\geq 3.9$, `numpy`, `kwant` ($\geq 1.4$; tested with 1.5.0), `matplotlib`.

-   `conda` (Anaconda, Miniconda or Miniforge) for the automatic installer.

-   Optional: `pytest`, to run the tests.

## Automatic installation (recommended)

The script `install.sh` installs `wtb2kwant` into a conda environment named `kwant`. If that environment does not exist, it creates it from conda-forge with `python`, `kwant`, `numpy` and `matplotlib`:

```bash
git clone https://github.com/ac-dias/wtb2kwant.git
cd wtb2kwant
./install.sh
conda activate kwant
```

Options:

|                |                                                               |
|:---------------|:--------------------------------------------------------------|
| `--env NAME`    | use or create another environment (default `kwant`)           |
| `--no-editable` | regular install instead of an editable one (`pip install -e`) |
| `--dev`         | also install `pytest`                                         |
| `--python X.Y`  | Python version for a new environment (default 3.12)           |
| `--help`        | show the help                                                 |

If the environment exists but Kwant or matplotlib is missing, the installer adds them.

The installer also writes two launchers into `bin/`. They call the environment’s Python by absolute path, so you can use them without activating conda:

```bash
export PATH="/path/to/wtb2kwant/bin:$PATH"     # e.g. in ~/.bashrc
wtb2kwant tb_hr.dat --wout wannier90.wout -o kwant_model.py
wtb2kwant-python kwant_model.py --help         # the env's Python
```

The launchers are machine-specific and are not versioned: `bin/` contains only a `.gitignore`. Rerun `install.sh` after moving the repository or the environment. At the end, the installer checks that `import kwant, wtb2kwant` works and that both the command `wtb2kwant` and the launchers run.

## Manual installation

```bash
conda create -n kwant -c conda-forge python=3.12 kwant numpy matplotlib
conda activate kwant
pip install -e .          # from the repository root
```

This installs the Python package `wtb2kwant` and the console command `wtb2kwant`. Without installing, you can also run it as `python -m wtb2kwant.cli` from the repository root.
