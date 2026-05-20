# Pueraria_NetPharm v0.5 — Paper-Grade Results

## Dataset Statistics

- Candidate pool: 131 compounds
- With activity data: 91
- High activity (pIC50 ≥ 6): 30
- Low activity: 61
- pIC50 range: -0.78 – 8.80

## Model Comparison

| Feature     | Model            |   CV_Accuracy |   CV_AUC |   Test_Accuracy |   Test_AUC |   Test_F1 |
|:------------|:-----------------|--------------:|---------:|----------------:|-----------:|----------:|
| Morgan_FP   | RandomForest     |         0.863 |    0.941 |           0.684 |      0.833 |     0.4   |
| Morgan_FP   | GradientBoosting |         0.877 |    0.872 |           0.526 |      0.628 |     0.182 |
| Morgan_FP   | SVM              |         0.876 |    0.913 |           0.632 |      0.769 |     0     |
| Morgan_FP   | LogReg           |         0.848 |    0.888 |           0.684 |      0.718 |     0.4   |
| MACCS_keys  | RandomForest     |         0.834 |    0.841 |           0.579 |      0.692 |     0     |
| MACCS_keys  | GradientBoosting |         0.82  |    0.819 |           0.526 |      0.462 |     0     |
| MACCS_keys  | SVM              |         0.876 |    0.826 |           0.632 |      0.679 |     0     |
| MACCS_keys  | LogReg           |         0.849 |    0.839 |           0.632 |      0.603 |     0.222 |
| Descriptors | RandomForest     |         0.862 |    0.917 |           0.737 |      0.782 |     0.444 |
| Descriptors | GradientBoosting |         0.846 |    0.856 |           0.684 |      0.679 |     0.4   |
| Descriptors | SVM              |         0.667 |    0.715 |           0.684 |      0.667 |     0     |
| Descriptors | LogReg           |         0.863 |    0.857 |           0.684 |      0.769 |     0.25  |