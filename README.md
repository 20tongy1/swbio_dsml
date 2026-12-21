# Fitness Classification of TEM-1 Mutants

This code classifies TEM-1 mutants into three functional classifications of
fitness (dead, intermediate, beneficial) with position, BLOSUM62 score, and
changes in hydrophobicity, volume and charge as features within a random
forest classifier.

## Requirements

Install the following packages in Python 3.9.6:

```
pip install pandas numpy matplotlib seaborn scipy statsmodels scikit-learn biopython
```

## Data

The relevant data is located in `data/tem-1_substitutions.csv`, and is derived
from Supplementary Data S2 from Firnberg et al. (2014) saved as a CSV.

## How to run

To run the code, sequentially run all steps in `classify_tem.ipynb` (Restart
and Run All to ensure that the cells are run sequentially). `AA_features.py`
must be within the same directory for the module to be imported correctly.

The `GridSearchCV` step takes approximately 4.5 minutes, so please allow 5–10
minutes for the code to run.

Headings were added as markdown in the Jupyter Notebook for greater ease of navigation.

## What you should see

Should the analysis be run correctly, the best parameters should be
`max_depth=15`, `min_samples_leaf=3`, the accuracy should be 0.625 and the
macro F1 should be 0.536.

## Files

- `classify_tem.ipynb` — contains the model and analysis steps
- `AA_features.py` — helper module for calculating features
- `test_AA_features.py` — test suite for `AA_features.py`
- `data/tem-1_substitutions.csv` — dataset from Firnberg et al. (2014)

## Tests

Tests were performed using `pytest` (Requirements: `pip install pytest`).
