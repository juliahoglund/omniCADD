# train_test_model

Scripts of **step 7**: they train and test the classification model on the annotated derived (label 0) and
simulated (label 1) variants. Rules: `workflow/rules/train_test_model.smk`.

| Script | Rule | What it does |
|--------|------|--------------|
| `fold_data.py` | `fold_data` | Loads the `.npz` files of the training chromosomes (`chromosomes.train`), merges them and writes `model.n_folds` stratified folds |
| `train_model.py` | `train_model`, `final_model` | Standardizes the data (`StandardScaler`, scaling only) and fits an L2 logistic regression for every `c` and `max_iter`. In cross-validation it tests on the held-out fold and writes statistics (confusion matrix, classification report, ROC-AUC) and predictions; for the final model it trains on all folds |
| `evaluate_models.py` | `evaluate_models` | Parses the statistics files, summarizes the ROC-AUC per parameter combination and writes the best one to `best_parameters.json` |

The helper library is `workflow/scripts/utilities/data_helper.py` (loading and saving of `.npz` files with their
metadata and column files).

Outputs are written to `results/model/<subset>/`; the files are described in `docs/output_data.rst`.

**Memory**: the training chromosomes are loaded into memory together; reduce `chromosomes.train` if the node
runs out of memory. `final_model` uses `model.final_params` from the configuration, not the result of the
cross-validation.

## Dependencies

`workflow/envs/model.yml` (Python 3.9, scikit-learn, scipy, numpy, pandas, joblib).
