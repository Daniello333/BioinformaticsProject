## CellScope ML — feature-selection example

A small example of the feature-selection code used in the CellScope ML project:

- [`feature_selection.py`](feature_selection.py) — fold-local variance filtering and ANOVA gene selection to avoid information leakage during evaluation.
- [`test_feature_selection.py`](test_feature_selection.py) — focused tests for the feature-selection module.

Run locally:

```bash
pip install numpy scikit-learn pytest
cd cellscope-ml
python -m pytest -q test_feature_selection.py
```

The full project, including the Streamlit app, CLI, donor-aware evaluation and test suite, is maintained in [cellscope-ml](https://github.com/Daniello333/cellscope-ml). This folder is a stand-alone method example.

**Related:** [CellScope project overview](https://github.com/Daniello333/Daniello333/blob/main/projects/cellscope-ml.md).

**Author:** Daniel Drabik
