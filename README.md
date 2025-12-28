# Nested Cross Validation Framework for Gene Expression Analysis

A robust nested cross validation framework for evaluating machine learning models on gene expression data.

## Overview

This repository contains a comprehensive nested cross validation framework for evaluating machine learning models on gene expression data. The framework supports multiple machine learning algorithms and includes features for feature selection, class imbalance handling, and performance evaluation.

## Features

- **Nested Cross Validation**: 20 repetitions of 5-fold cross validation for robust model evaluation
- **Multiple Machine Learning Algorithms**: Support for 10 different machine learning algorithms
- **Feature Selection**: Combined limma differential expression analysis and random forest feature importance
- **Class Imbalance Handling**: SMOTE oversampling and class weight adjustment
- **Performance Evaluation**: Comprehensive performance metrics including AUC, accuracy, precision, recall, and F1-score
- **Parallel Computing**: Parallel processing for faster model training and evaluation

## Installation

### Prerequisites

- R (version 4.0 or higher)
- Required R packages:
  - caret
  - doParallel
  - limma
  - pROC
  - DMwR
  - randomForest
  - xgboost
  - gbm
  - nnet
  - knn

### Install Required Packages

```r
install.packages(c("caret", "doParallel", "limma", "pROC", "DMwR", 
                   "randomForest", "xgboost", "gbm", "nnet", "knn"))
```

## Usage

### Basic Usage

```r
# Load the framework
source("nested_cross_validation.R")

# Load your gene expression data and labels
expr_matrix <- read.delim("expression_data.txt", row.names = 1)
all_groups <- factor(c(rep("BRCA", 100), rep("Healthy", 100)))

# Run nested cross validation
results <- nested_cross_validation(expr_matrix, all_groups, out_dir = "nested_cv_results")
```

### Customization

You can customize the framework by modifying the following parameters:

```r
# Number of outer CV repetitions
num_repetitions <- 20

# Number of outer CV folds
outer_folds <- 5

# Number of inner CV folds
inner_folds <- 5

# Number of features to select
fixed_feature_count <- 50

# List of machine learning algorithms to use
method_list <- c("rf", "xgbTree", "xgbDART", "gbm", "svmRadial", 
                 "svmLinear", "svmPoly", "nnet", "pcaNNet", "knn")
```

## Output

The framework generates the following output files:

### Model Results
- `nested_cv_results/model_results/`: Contains trained models and their performance metrics
- `nested_cv_results/limma_results.rds`: Limma differential expression analysis results
- `nested_cv_results/top_50_genes.csv`: Top 50 most important genes selected by random forest

### Performance Metrics
- `nested_cv_results/performance_statistics.csv`: Summary of performance metrics for all models
- `nested_cv_results/stability_summary.csv`: Stability analysis of gene selection

### Visualizations
- `nested_cv_results/ROC_curve.pdf`: ROC curve of the best model
- `nested_cv_results/final_model_performance.pdf`: Performance visualization of the final model

## Performance Metrics

The framework evaluates models using the following metrics:

- **AUC**: Area Under the Receiver Operating Characteristic Curve
- **Accuracy**: Overall classification accuracy
- **Precision**: Positive predictive value
- **Recall**: Sensitivity or true positive rate
- **F1-score**: Harmonic mean of precision and recall

## Class Imbalance Handling

The framework includes two strategies for handling class imbalance:

1. **SMOTE Oversampling**: Synthetic Minority Oversampling Technique for balancing class distributions
2. **Class Weight Adjustment**: Adjusting class weights to give more importance to minority class samples

## Feature Selection

The framework uses a two-step feature selection approach:

1. **Differential Expression Analysis**: Using limma to identify differentially expressed genes
2. **Random Forest Feature Importance**: Using random forest to select the most important features based on importance scores

## Parallel Computing

The framework uses parallel computing to speed up model training and evaluation. By default, it uses all available CPU cores minus one.

```r
# Set up parallel backend
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)
```

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Acknowledgments

- The caret package for machine learning framework
- The limma package for differential expression analysis
- The DMwR package for SMOTE oversampling
- The xgboost package for gradient boosting machines

## Contact

For questions or comments, please contact [your name] at [your email address].
