# CS466-Nussinov
Group members: Bruno Barreto, David Okafo, Ken Sterzinger, Ramana Ramachandran

# Introduction:
This project implements the Nussinov algorithm for RNA secondary structure prediction using dynamic programming. In addition to the basic algorithm, we implement several extensions, including minimum hairpin loop length constraints, wobble pairing, and weighted base pairing. The project also includes visualizations of the dynamic programming table and predicted RNA secondary structures. We evaluate the correctness of our implementation against the original Nussinov papers and assess the predictive accuracy of the different variants using pseudoknot-free RNA sequences from the bpRNA database.

# How to run:

1. Download or clone the repository.
2. Open the Nussinov.ipynb notebook.
3. Make sure Python, Jupyter Notebook and Matplotlib are installed.
4. Select "Run All", to run all the cells in order.

# Validation:
The `validation/` directory contains the data from the original Nussinov papers, a reference implementation of the papers' recurrence, a brute-force solver, and helper functions.

Open `validate.ipynb` (from the repository root) and select "Run All" to reproduce the paper comparisons, the checks against the reference implementation and brute force, and the runtime analysis. It loads `nussinov()` from `Nussinov.ipynb` but does not run that notebook's bpRNA experiments.

To run the automated tests, install pytest and run this from the repository root:

```
pip install pytest matplotlib
python -m pytest tests -q
```

All 52 tests should pass (should take about 6 seconds).

# Pruning data
The code used to remove pseudoknots can be found in `pseudoknot_remover.py`. It can be run with the following command in the repository root:

```
python pseudknot_remover.py
```
For convenience, these files are provided by default