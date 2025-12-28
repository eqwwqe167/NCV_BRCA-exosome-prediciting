# 嵌套交叉验证框架实现
# 外层：5折交叉验证（重复20次）
# 内层：特征选择 + 参数搜索

library(caret)
library(doParallel)
library(limma)
library(pROC)

# 配置参数
num_repetitions <- 20  # 外层CV重复次数
outer_folds <- 5       # 外层CV折数
inner_folds <- 5       # 内层CV折数
fixed_feature_count <- 50  # 固定选择50个重要基因

# 模型列表（移除rpart模型）
method_list <- c("rf", "xgbTree", "xgbDART", "gbm", "svmRadial", 
                 "svmLinear", "svmPoly", "nnet", "pcaNNet", "knn")

# 紧凑参数空间（基于6_1目录的最佳参数）
method_tune_grids <- list(
  rf = expand.grid(mtry = c(2, 5)),
  xgbTree = expand.grid(
    nrounds = c(50, 100),
    max_depth = c(3, 6),
    eta = c(0.01, 0.1),
    gamma = 0,
    colsample_bytree = 0.8,
    min_child_weight = 1,
    subsample = 0.8
  ),
  xgbDART = expand.grid(
    nrounds = c(50, 100),
    max_depth = c(3, 6),
    eta = c(0.01, 0.1),
    gamma = 0,
    colsample_bytree = 0.8,
    min_child_weight = 1,
    subsample = 0.8,
    rate_drop = 0.1,
    skip_drop = 0.5
  ),
  gbm = expand.grid(
    n.trees = c(50, 100),
    interaction.depth = c(1, 3),
    shrinkage = c(0.01, 0.1),
    n.minobsinnode = 10
  ),
  svmRadial = expand.grid(C = c(0.1, 1), sigma = c(0.01, 0.1)),
  svmLinear = expand.grid(C = c(0.1, 1)),
  svmPoly = expand.grid(C = c(0.1, 1), degree = c(2, 3), scale = 1),
  nnet = expand.grid(size = c(5, 10), decay = c(0.001, 0.01)),
  pcaNNet = expand.grid(size = c(5, 10), decay = c(0.001, 0.01)),
  knn = expand.grid(k = c(3, 5, 7)),
  rpart = expand.grid(cp = c(0.01, 0.1))
)

# 辅助函数：安全混淆矩阵
safe_confusion <- function(pred, truth) {
  if (length(unique(pred)) == 1 && length(unique(truth)) == 2) {
    # 如果预测只有一类但真实有两类，创建人工混淆矩阵
    classes <- unique(truth)
    cm <- matrix(0, nrow = 2, ncol = 2)
    rownames(cm) <- colnames(cm) <- classes
    pred_class <- unique(pred)
    pred_idx <- which(classes == pred_class)
    cm[pred_idx, ] <- table(truth)
    return(cm)
  }
  
  # 确保预测和真实标签有相同的水平
  all_levels <- unique(c(levels(pred), levels(truth)))
  if (is.null(all_levels)) all_levels <- unique(c(pred, truth))
  
  pred <- factor(pred, levels = all_levels)
  truth <- factor(truth, levels = all_levels)
  
  return(table(pred, truth))
}

# 辅助函数：确定正类标签
pos_label <- function(groups) {
  if ("BRCA" %in% groups) "BRCA" else levels(groups)[1]
}

# 辅助函数：检查是否需要标准化
scale_needed <- function(method) {
  methods_need_scale <- c("knn", "svmRadial", "svmLinear", "svmPoly", "nnet", "pcaNNet")
  method %in% methods_need_scale
}

# 随机森林特征选择函数
rf_importance_selection <- function(trainX, trainY, fixed_feature_count = 50) {
  # 训练随机森林模型获取特征重要性
  inner_ctrl <- caret::trainControl(method = "cv", number = 3)
  m <- caret::train(
    x = trainX,
    y = trainY,
    method = "rf",
    trControl = inner_ctrl,
    verbose = FALSE
  )
  
  # 获取特征重要性
  imp <- try(m$finalModel$importance, silent = TRUE)
  if (inherits(imp, "try-error") || is.null(imp)) {
    imp_df <- caret::varImp(m)$importance
    imp_scores <- imp_df$Overall
    names(imp_scores) <- rownames(imp_df)
  } else {
    imp_scores <- imp[, 1]
    names(imp_scores) <- rownames(imp)
  }
  
  # 按重要性降序排序
  imp_sorted <- sort(imp_scores, decreasing = TRUE)
  
  # 选择前fixed_feature_count个最重要的特征
  selected_count <- min(fixed_feature_count, length(imp_sorted))
  selected_features <- names(imp_sorted)[1:selected_count]
  
  cat(sprintf("  Selected %d features based on importance\n", length(selected_features)))
  
  list(
    features = selected_features,
    importance_scores = imp_sorted[selected_features]
  )
}

# limma差异表达分析函数
deg_limma_train <- function(train_mat, train_groups, adj_p = 0.01, lfc = 1) {
  # 检查是否有足够的样本进行差异分析
  if (ncol(train_mat) < 3) {
    cat("Warning: Not enough samples for limma analysis\n")
    return(list(top = NULL, sel = character(0)))
  }
  
  # 检查类别数 - 确保每个类别至少有2个样本
  group_counts <- table(train_groups)
  if (length(group_counts) < 2 || any(group_counts < 2)) {
    cat(sprintf("Warning: Insufficient samples in groups for limma analysis: %s\n", 
                paste(names(group_counts), "=", group_counts, collapse = ", ")))
    return(list(top = NULL, sel = character(0)))
  }
  
  # 检查是否有足够的样本进行统计检验
  if (min(group_counts) < 3) {
    cat(sprintf("Warning: Small group sizes may affect limma results: %s\n",
                paste(names(group_counts), "=", group_counts, collapse = ", ")))
  }
  
  vars <- apply(train_mat, 1, function(r) var(r, na.rm = TRUE))
  nz_genes <- names(vars[vars > 0])
  train_mat <- train_mat[nz_genes, , drop = FALSE]
  if (nrow(train_mat) < 2) {
    return(list(top = NULL, sel = character(0)))
  }

  tryCatch({
    log_train <- log2(train_mat + 1)
    design <- model.matrix(~0 + train_groups)
    colnames(design) <- levels(train_groups)
    contrast <- makeContrasts(BRCA_vs_Healthy = BRCA - Healthy, levels = design)
    fit <- lmFit(log_train, design)
    fit <- contrasts.fit(fit, contrast)
    fit <- eBayes(fit)
    top <- topTable(fit, coef = "BRCA_vs_Healthy", number = Inf, adjust.method = "BH")

    sel <- rownames(top)[which(top$adj.P.Val < adj_p & abs(top$logFC) > lfc)]
    cat(sprintf("Found %d DE genes (adj.p < %.2f, |logFC| > %.1f)\n", 
                length(sel), adj_p, lfc))
    list(top = top, sel = sel)
  }, error = function(e) {
    cat(sprintf("Error in limma analysis: %s\n", e$message))
    cat("Skipping limma analysis, using all genes\n")
    return(list(top = NULL, sel = character(0)))
  })
}

# 类别不平衡处理函数
calculate_class_weights <- function(trainY) {
  group_counts <- table(trainY)
  total_samples <- sum(group_counts)
  
  # 计算类别权重（逆频率加权）
  weights <- total_samples / (length(group_counts) * group_counts)
  
  # 标准化权重
  weights <- weights / sum(weights)
  
  cat(sprintf("    类别权重: %s\n", 
              paste(names(weights), "=", round(weights, 3), collapse = ", ")))
  
  return(as.list(weights))
}

# 数据重采样函数（SMOTE过采样和欠采样）
resample_data <- function(trainX, trainY, method = "smote") {
  group_counts <- table(trainY)
  
  # 检查是否需要重采样
  class_ratio <- min(group_counts) / max(group_counts)
  if (class_ratio >= 0.5) {
    cat("    类别不平衡不严重，跳过重采样\n")
    return(list(X = trainX, Y = trainY))
  }
  
  cat(sprintf("    应用%s重采样处理类别不平衡...\n", toupper(method)))
  
  if (method == "smote") {
    # 使用SMOTE过采样少数类
    tryCatch({
      if (!require("DMwR", quietly = TRUE)) {
        install.packages("DMwR", quiet = TRUE)
        library(DMwR, quietly = TRUE)
      }
      
      # 合并数据和标签
      data_with_labels <- cbind(trainX, Class = trainY)
      
      # SMOTE过采样
      smote_data <- SMOTE(Class ~ ., data = data_with_labels, perc.over = 200, perc.under = 150)
      
      # 分离特征和标签
      resampled_X <- smote_data[, -ncol(smote_data)]
      resampled_Y <- smote_data$Class
      
      cat(sprintf("    SMOTE后样本分布: %s\n", 
                  paste(table(resampled_Y), collapse = "/")))
      
      return(list(X = resampled_X, Y = resampled_Y))
      
    }, error = function(e) {
      cat(sprintf("    SMOTE失败: %s，使用原始数据\n", e$message))
      return(list(X = trainX, Y = trainY))
    })
    
  } else if (method == "undersample") {
    # 欠采样多数类
    tryCatch({
      # 找到少数类和多数类
      minority_class <- names(which.min(group_counts))
      majority_class <- names(which.max(group_counts))
      
      # 随机欠采样多数类
      minority_indices <- which(trainY == minority_class)
      majority_indices <- which(trainY == majority_class)
      
      # 随机选择与少数类相同数量的多数类样本
      set.seed(2025)
      selected_majority <- sample(majority_indices, length(minority_indices))
      
      # 合并索引
      selected_indices <- c(minority_indices, selected_majority)
      
      resampled_X <- trainX[selected_indices, ]
      resampled_Y <- trainY[selected_indices]
      
      cat(sprintf("    欠采样后样本分布: %s\n", 
                  paste(table(resampled_Y), collapse = "/")))
      
      return(list(X = resampled_X, Y = resampled_Y))
      
    }, error = function(e) {
      cat(sprintf("    欠采样失败: %s，使用原始数据\n", e$message))
      return(list(X = trainX, Y = trainY))
    })
  }
  
  return(list(X = trainX, Y = trainY))
}

# 模型训练函数（使用内层CV进行参数搜索，包含类别不平衡处理）
train_model_with_cv <- function(trainX, trainY, method, tune_grid) {
  # 检查训练集类别数
  group_counts <- table(trainY)
  if (length(group_counts) < 2 || any(group_counts < 2)) {
    cat(sprintf("    Warning: Insufficient samples for %s training: %s\n", 
                method, paste(names(group_counts), "=", group_counts, collapse = ", ")))
    return(NULL)
  }
  
  # 检查类别不平衡
  class_ratio <- min(group_counts) / max(group_counts)
  cat(sprintf("    类别不平衡比例: %.3f\n", class_ratio))
  
  preproc <- if (scale_needed(method)) c("range") else NULL
  
  # 内层CV参数搜索
  inner_ctrl <- caret::trainControl(
    method = "cv",
    number = min(inner_folds, min(group_counts)),  # 确保折数不超过最小类别样本数
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    verboseIter = FALSE
  )
  
  # 为支持类别权重的模型添加权重参数
  model_weights <- NULL
  if (class_ratio < 0.5) {
    cat("    检测到严重类别不平衡，应用类别权重...\n")
    model_weights <- calculate_class_weights(trainY)
    
    # 对支持重采样的模型应用SMOTE过采样
    if (method %in% c("knn", "svmRadial", "svmLinear", "svmPoly", "nnet", "pcaNNet")) {
      resampled_data <- resample_data(trainX, trainY, method = "smote")
      trainX <- resampled_data$X
      trainY <- resampled_data$Y
    }
  }
  
  tryCatch({
    # 为支持类别权重的模型添加权重参数
    train_args <- list(
      x = trainX,
      y = trainY,
      method = method,
      trControl = inner_ctrl,
      preProcess = preproc,
      tuneGrid = tune_grid,
      metric = "ROC"
    )
    
    # 为支持权重的模型添加权重参数
    if (!is.null(model_weights)) {
      if (method %in% c("rf", "xgbTree", "xgbDART", "gbm")) {
        if (method == "rf") {
          # 随机森林使用classwt参数
          train_args$classwt <- model_weights
        } else if (method %in% c("xgbTree", "xgbDART")) {
          # XGBoost使用scale_pos_weight参数
          pos_weight <- model_weights$BRCA / model_weights$Healthy
          train_args$scale_pos_weight <- pos_weight
          cat(sprintf("    XGBoost正类权重: %.3f\n", pos_weight))
        } else if (method == "gbm") {
          # GBM使用weights参数
          sample_weights <- ifelse(trainY == "BRCA", model_weights$BRCA, model_weights$Healthy)
          train_args$weights <- sample_weights
        }
      }
    }
    
    fit <- do.call(caret::train, train_args)
    
    # 使用内层CV的平均ROC作为性能指标
    if (!is.null(fit$resample) && "ROC" %in% colnames(fit$resample)) {
      roc <- mean(fit$resample$ROC, na.rm = TRUE)
      roc_sd <- sd(fit$resample$ROC, na.rm = TRUE)
    } else {
      roc <- max(fit$results$ROC, na.rm = TRUE)
      roc_sd <- 0
    }
    
    list(
      model = fit,
      accuracy = roc,
      accuracy_sd = roc_sd,
      best_tune = if (!is.null(fit$bestTune)) fit$bestTune else NA
    )
  }, error = function(e) {
    cat(sprintf("    Error in %s training: %s\n", method, e$message))
    return(NULL)
  })
}

# 进度跟踪函数
update_progress <- function(progress_file, message, timestamp = TRUE) {
  if (timestamp) {
    message <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), message)
  }
  cat(message, "\n")
  write(message, file = progress_file, append = TRUE)
}

# 主函数：嵌套交叉验证
nested_cross_validation <- function(expression_matrix, all_groups, out_dir = "nested_cv_results") {
  # 创建进度文件
  progress_file <- file.path(out_dir, "progress_log.txt")
  
  # 创建输出目录
  if (!dir.exists(out_dir)) {
    dir.create(out_dir)
  }
  if (!dir.exists(file.path(out_dir, "model_results"))) {
    dir.create(file.path(out_dir, "model_results"))
  }
  
  # 初始化进度文件
  update_progress(progress_file, "=== 嵌套交叉验证进度跟踪开始 ===", timestamp = FALSE)
  update_progress(progress_file, sprintf("开始时间: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), timestamp = FALSE)
  update_progress(progress_file, sprintf("外层重复次数: %d", num_repetitions), timestamp = FALSE)
  update_progress(progress_file, sprintf("外层CV折数: %d", outer_folds), timestamp = FALSE)
  update_progress(progress_file, sprintf("内层CV折数: %d", inner_folds), timestamp = FALSE)
  update_progress(progress_file, sprintf("模型数量: %d", length(method_list)), timestamp = FALSE)
  update_progress(progress_file, "================================", timestamp = FALSE)
  
  # 设置并行后端
  update_progress(progress_file, "设置并行后端...")
  
  # 先关闭所有现有的并行连接
  tryCatch({
    stopCluster(cl)
  }, error = function(e) {
    # 忽略错误，可能没有cl对象
  })
  # 关闭所有注册的并行后端
  tryCatch({
    registerDoSEQ()
  }, error = function(e) {
    # 忽略错误
  })
  
  cl <- makeCluster(detectCores() - 1)
  registerDoParallel(cl)
  
  # 存储所有重复的结果
  all_repetition_results <- list()
  
  # 外层：并行执行20次5折CV
  update_progress(progress_file, sprintf("开始并行执行 %d 次重复...", num_repetitions))
  
  all_repetition_results <- foreach(rep = 1:num_repetitions, .packages = c("caret", "doParallel", "pROC", "foreach", "limma", "DMwR"), .export = c("num_repetitions", "outer_folds", "expression_matrix", "all_groups", "fixed_feature_count", "method_list", "method_tune_grids", "inner_folds", "deg_limma_train", "rf_importance_selection", "train_model_with_cv", "safe_confusion", "scale_needed", "update_progress", "progress_file", "out_dir", "calculate_class_weights", "resample_data", "twoClassSummary")) %dopar% {
    # 每个并行进程需要重新创建进度文件路径
    progress_file <- file.path(out_dir, "progress_log.txt")
    
    update_progress(progress_file, sprintf("=== 开始第 %d/%d 次重复 ===", rep, num_repetitions), timestamp = FALSE)
    
    # 设置随机种子
    set.seed(2025 + rep)
    
    # 创建5折交叉验证的折叠
    folds <- caret::createFolds(y = all_groups, k = outer_folds, list = TRUE, returnTrain = FALSE)
    
    # 存储每个外层折叠的性能
    fold_results <- list()
    
    # 外层循环：5折CV
    for (fold in 1:outer_folds) {
      update_progress(progress_file, sprintf("重复 %d - 开始折叠 %d/5", rep, fold))
      
      # 外层拆分：训练集（4折）和验证集（1折）
      val_samples <- colnames(expression_matrix)[folds[[fold]]]
      train_samples <- setdiff(colnames(expression_matrix), val_samples)
      
      train_groups <- all_groups[train_samples]
      val_groups  <- all_groups[val_samples]
      
      update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 训练样本 %d (%s), 验证样本 %d (%s)", 
                  rep, fold, length(train_samples), paste(table(train_groups), collapse = "/"),
                  length(val_samples), paste(table(val_groups), collapse = "/")))
      
      # 内层：在训练集（4折）上进行特征选择和模型训练
      # 1. 差异表达分析（仅在训练集内）
      update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 开始差异表达分析", rep, fold))
      deg_result <- deg_limma_train(expression_matrix[, train_samples, drop = FALSE], 
                                   train_groups, adj_p = 0.01, lfc = 1)
      
      if (length(deg_result$sel) > 0) {
        update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 找到 %d 个差异表达基因", rep, fold, length(deg_result$sel)))
        candidate_genes <- deg_result$sel
      } else {
        update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 未找到差异表达基因，使用全部基因", rep, fold))
        candidate_genes <- rownames(expression_matrix)
      }
      
      # 2. 随机森林选择固定数量的重要特征（仅在训练集内）
      update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 开始随机森林特征选择", rep, fold))
      trainX_full <- t(expression_matrix[candidate_genes, train_samples, drop = FALSE])
      
      importance_result <- rf_importance_selection(trainX_full, train_groups, fixed_feature_count)
      selected_features <- importance_result$features
      
      update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 选择 %d 个重要特征", rep, fold, length(selected_features)))
      
      # 使用选择的特征进行模型训练
      trainX <- t(expression_matrix[selected_features, train_samples, drop = FALSE])
      valX  <- t(expression_matrix[selected_features, val_samples, drop = FALSE])
      
      # 并行训练所有模型
      update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 开始并行训练 %d 个模型", rep, fold, length(method_list)))
      
      model_results <- foreach(md = method_list, .packages = c("caret", "doParallel", "pROC", "DMwR"), .export = c("method_tune_grids", "method_list", "inner_folds", "outer_folds", "num_repetitions", "fixed_feature_count", "train_model_with_cv", "safe_confusion", "scale_needed", "update_progress", "progress_file", "out_dir", "calculate_class_weights", "resample_data", "twoClassSummary")) %dopar% {
        # 每个并行进程需要重新创建进度文件路径
        progress_file <- file.path(out_dir, "progress_log.txt")
        
        update_progress(progress_file, sprintf("重复 %d - 折叠 %d - 模型 %s: 开始训练", rep, fold, md))
        
        tune_grid <- if (md %in% names(method_tune_grids)) method_tune_grids[[md]] else NULL
        
        result <- train_model_with_cv(trainX, train_groups, md, tune_grid)
        
        if (!is.null(result)) {
          # 在外层验证集上评估性能
          pred <- predict(result$model, newdata = valX)
          pred_probs <- predict(result$model, newdata = valX, type = "prob")
          
          cm <- safe_confusion(pred, val_groups)
          
          # 计算所有性能指标
          val_acc <- sum(diag(cm)) / sum(cm)
          val_precision <- cm["BRCA", "BRCA"] / sum(cm[, "BRCA"])
          val_recall <- cm["BRCA", "BRCA"] / sum(cm["BRCA", ])
          val_f1 <- 2 * (val_precision * val_recall) / (val_precision + val_recall)
          
          # 计算AUC（动态获取正类列名）
          positive_class <- levels(val_groups)[2]  # 第二个水平为正类（BRCA）
          val_auc <- as.numeric(pROC::auc(val_groups, pred_probs[, positive_class]))
          
          update_progress(progress_file, sprintf("重复 %d - 折叠 %d - 模型 %s: 训练完成 (AUC: %.3f, 准确率: %.3f)", rep, fold, md, val_auc, val_acc))
          
          # 保存验证集预测概率用于ensemble
          val_samples <- rownames(valX)
          pred_probs_df <- data.frame(
            sample = val_samples,
            BRCA_prob = pred_probs[, positive_class],
            Healthy_prob = pred_probs[, "Healthy"]
          )
          
          list(
            method = md,
            model = result$model,
            cv_accuracy = result$accuracy,  # 内层CV AUC
            val_accuracy = val_auc,         # 外层验证集AUC
            val_accuracy_classic = val_acc, # 外层验证集准确率
            val_precision = val_precision,  # 外层验证集精确率
            val_recall = val_recall,        # 外层验证集召回率
            val_f1 = val_f1,                # 外层验证集F1-score
            best_tune = result$best_tune,
            val_pred_probs = pred_probs_df  # 验证集预测概率
          )
        } else {
          update_progress(progress_file, sprintf("重复 %d - 折叠 %d - 模型 %s: 训练失败", rep, fold, md))
          NULL
        }
      }
      
      # 过滤掉失败的结果
      model_results <- model_results[!sapply(model_results, is.null)]
      
      if (length(model_results) > 0) {
        # 选择外层验证集性能最好的模型（基于AUC）
        val_accuracies <- sapply(model_results, function(x) x$val_accuracy)
        best_idx <- which.max(val_accuracies)
        best_result <- model_results[[best_idx]]
        
        update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 最佳模型 %s (AUC: %.3f, 准确率: %.3f, F1: %.3f)", 
                    rep, fold, best_result$method, best_result$val_accuracy, 
                    best_result$val_accuracy_classic, best_result$val_f1))
        
        # 保存所有候选模型信息用于ensemble
        all_models_info <- lapply(model_results, function(model) {
          list(
            method = model$method,
            val_accuracy = model$val_accuracy,  # AUC权重
            val_pred_probs = model$val_pred_probs,  # 验证集预测概率
            best_tune = model$best_tune
          )
        })
        
        # 保存limma差异表达结果
      limma_results <- list(
        deg_result = deg_result,  # limma差异表达分析结果
        top_50_genes = if (length(deg_result$sel) > 0) {
          head(deg_result$sel, 50)  # 最重要的50个基因
        } else {
          character(0)
        }
      )
      
      # 保存每个模型的详细性能
      all_models_performance <- lapply(model_results, function(model) {
        list(
          method = model$method,
          val_accuracy = model$val_accuracy,        # AUC
          val_accuracy_classic = model$val_accuracy_classic,  # 准确率
          val_precision = model$val_precision,      # 精确率
          val_recall = model$val_recall,           # 召回率
          val_f1 = model$val_f1,                   # F1-score
          cv_accuracy = model$cv_accuracy,         # 内层CV AUC
          best_tune = model$best_tune
        )
      })
      
      # 保存当前重复和折叠的详细信息到文件
      rep_fold_dir <- file.path(out_dir, sprintf("rep_%02d_fold_%02d", rep, fold))
      if (!dir.exists(rep_fold_dir)) {
        dir.create(rep_fold_dir, recursive = TRUE)
      }
      
      # 1. 保存limma结果
      saveRDS(limma_results, file.path(rep_fold_dir, "limma_results.rds"))
      
      # 2. 保存最重要的50个基因
      if (length(limma_results$top_50_genes) > 0) {
        write.csv(data.frame(gene = limma_results$top_50_genes), 
                 file.path(rep_fold_dir, "top_50_genes.csv"), row.names = FALSE)
      }
      
      # 3. 保存所有模型性能
      performance_df <- do.call(rbind, lapply(all_models_performance, function(x) {
        data.frame(
          method = x$method,
          val_auc = x$val_accuracy,
          val_accuracy = x$val_accuracy_classic,
          val_precision = x$val_precision,
          val_recall = x$val_recall,
          val_f1 = x$val_f1,
          cv_auc = x$cv_accuracy
        )
      }))
      write.csv(performance_df, file.path(rep_fold_dir, "all_models_performance.csv"), row.names = FALSE)
      
      # 4. 保存最佳模型信息
      best_model_info <- list(
        method = best_result$method,
        val_auc = best_result$val_accuracy,
        val_accuracy = best_result$val_accuracy_classic,
        val_precision = best_result$val_precision,
        val_recall = best_result$val_recall,
        val_f1 = best_result$val_f1,
        best_tune = best_result$best_tune,
        selected_features = selected_features
      )
      saveRDS(best_model_info, file.path(rep_fold_dir, "best_model_info.rds"))
      
      # 保存折叠结果
      fold_results[[fold]] <- list(
        repetition = rep,
        fold = fold,
        best_method = best_result$method,
        val_accuracy = best_result$val_accuracy,        # AUC
        val_accuracy_classic = best_result$val_accuracy_classic,  # 准确率
        val_precision = best_result$val_precision,      # 精确率
        val_recall = best_result$val_recall,           # 召回率
        val_f1 = best_result$val_f1,                   # F1-score
        cv_accuracy = best_result$cv_accuracy,         # 内层CV AUC
        best_tune = best_result$best_tune,
        selected_features = selected_features,
        all_models_info = all_models_info,  # 所有候选模型信息
        limma_results = limma_results,      # limma分析结果
        all_models_performance = all_models_performance  # 所有模型性能
      )
      } else {
        update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 所有模型训练失败", rep, fold))
      }
      
      update_progress(progress_file, sprintf("重复 %d - 折叠 %d: 完成", rep, fold))
    }
    
    update_progress(progress_file, sprintf("=== 第 %d/%d 次重复完成 ===", rep, num_repetitions), timestamp = FALSE)
    
    # 返回重复结果
    return(fold_results)
  }
  
  # 停止并行后端
  update_progress(progress_file, "停止并行后端...")
  tryCatch({
    stopCluster(cl)
    registerDoSEQ()
    update_progress(progress_file, "并行后端已成功停止")
  }, error = function(e) {
    update_progress(progress_file, sprintf("警告: 停止并行后端时出错: %s", e$message))
    # 尝试强制关闭
    tryCatch({
      registerDoSEQ()
    }, error = function(e2) {
      # 忽略错误
    })
  })
  
  # 分析结果并选择最终模型
  update_progress(progress_file, "=== 开始最终模型选择 ===", timestamp = FALSE)
  
  # 统计每个模型被选为最佳模型的次数
  method_counts <- table(unlist(lapply(all_repetition_results, function(rep) {
    sapply(rep, function(fold) fold$best_method)
  })))
  
  update_progress(progress_file, "模型选择频率统计:", timestamp = FALSE)
  for (method in names(method_counts)) {
    update_progress(progress_file, sprintf("  %s: %d 次", method, method_counts[method]), timestamp = FALSE)
  }
  
  # 选择最频繁被选中的模型
  best_method <- names(which.max(method_counts))
  update_progress(progress_file, sprintf("选择的最终模型: %s", best_method), timestamp = FALSE)
  
  # 计算平均性能（所有指标）
  update_progress(progress_file, "=== 性能摘要 ===", timestamp = FALSE)
  
  all_val_auc <- unlist(lapply(all_repetition_results, function(rep) {
    sapply(rep, function(fold) fold$val_accuracy)
  }))
  
  all_val_acc <- unlist(lapply(all_repetition_results, function(rep) {
    sapply(rep, function(fold) fold$val_accuracy_classic)
  }))
  
  all_val_precision <- unlist(lapply(all_repetition_results, function(rep) {
    sapply(rep, function(fold) fold$val_precision)
  }))
  
  all_val_recall <- unlist(lapply(all_repetition_results, function(rep) {
    sapply(rep, function(fold) fold$val_recall)
  }))
  
  all_val_f1 <- unlist(lapply(all_repetition_results, function(rep) {
    sapply(rep, function(fold) fold$val_f1)
  }))
  
  update_progress(progress_file, sprintf("平均验证AUC: %.3f ± %.3f", 
              mean(all_val_auc), sd(all_val_auc)), timestamp = FALSE)
  update_progress(progress_file, sprintf("平均验证准确率: %.3f ± %.3f", 
              mean(all_val_acc), sd(all_val_acc)), timestamp = FALSE)
  update_progress(progress_file, sprintf("平均验证精确率: %.3f ± %.3f", 
              mean(all_val_precision), sd(all_val_precision)), timestamp = FALSE)
  update_progress(progress_file, sprintf("平均验证召回率: %.3f ± %.3f", 
              mean(all_val_recall), sd(all_val_recall)), timestamp = FALSE)
  update_progress(progress_file, sprintf("平均验证F1分数: %.3f ± %.3f", 
              mean(all_val_f1), sd(all_val_f1)), timestamp = FALSE)
  
  # 提取最佳模型对应的最佳参数
  best_tune_params <- NULL
  for (rep in 1:num_repetitions) {
    for (fold in 1:outer_folds) {
      if (all_repetition_results[[rep]][[fold]]$best_method == best_method) {
        best_tune_params <- all_repetition_results[[rep]][[fold]]$best_tune
        cat(sprintf("Found best tune parameters for %s:\n", best_method))
        print(best_tune_params)
        break
      }
    }
    if (!is.null(best_tune_params)) break
  }
  
  if (is.null(best_tune_params)) {
    cat("Warning: No best tune parameters found, using default parameters\n")
    best_tune_params <- list()
  }
  
  # 保存每个重复的详细总结信息
  repetition_summaries <- list()
  
  for (rep in 1:num_repetitions) {
    rep_results <- all_repetition_results[[rep]]
    
    # 提取该重复的所有性能指标
    rep_aucs <- sapply(rep_results, function(fold) fold$val_accuracy)
    rep_accs <- sapply(rep_results, function(fold) fold$val_accuracy_classic)
    rep_precisions <- sapply(rep_results, function(fold) fold$val_precision)
    rep_recalls <- sapply(rep_results, function(fold) fold$val_recall)
    rep_f1s <- sapply(rep_results, function(fold) fold$val_f1)
    
    # 统计该重复中每个模型被选为最佳模型的次数
    rep_method_counts <- table(sapply(rep_results, function(fold) fold$best_method))
    
    # 收集该重复中所有limma分析的最重要基因
    rep_top_genes <- unique(unlist(lapply(rep_results, function(fold) {
      if (!is.null(fold$limma_results$top_50_genes)) {
        fold$limma_results$top_50_genes
      } else {
        character(0)
      }
    })))
    
    repetition_summaries[[rep]] <- list(
      repetition = rep,
      mean_auc = mean(rep_aucs),
      sd_auc = sd(rep_aucs),
      mean_accuracy = mean(rep_accs),
      sd_accuracy = sd(rep_accs),
      mean_precision = mean(rep_precisions),
      sd_precision = sd(rep_precisions),
      mean_recall = mean(rep_recalls),
      sd_recall = sd(rep_recalls),
      mean_f1 = mean(rep_f1s),
      sd_f1 = sd(rep_f1s),
      method_counts = rep_method_counts,
      top_genes = rep_top_genes,
      num_top_genes = length(rep_top_genes)
    )
    
    # 保存每个重复的总结信息到文件
    rep_dir <- file.path(out_dir, sprintf("rep_%02d_summary", rep))
    if (!dir.exists(rep_dir)) {
      dir.create(rep_dir, recursive = TRUE)
    }
    
    saveRDS(repetition_summaries[[rep]], file.path(rep_dir, "repetition_summary.rds"))
    
    # 保存该重复的最重要基因
    if (length(rep_top_genes) > 0) {
      write.csv(data.frame(gene = rep_top_genes), 
               file.path(rep_dir, "repetition_top_genes.csv"), row.names = FALSE)
    }
    
    # 保存该重复的模型选择频率
    method_freq_df <- data.frame(
      method = names(rep_method_counts),
      frequency = as.numeric(rep_method_counts)
    )
    write.csv(method_freq_df, file.path(rep_dir, "repetition_method_frequency.csv"), row.names = FALSE)
  }
  
  # 保存所有重复的总结信息
  saveRDS(repetition_summaries, file.path(out_dir, "all_repetition_summaries.rds"))
  
  # 保存所有重复中最频繁出现的基因
  all_top_genes <- unique(unlist(lapply(repetition_summaries, function(rep) rep$top_genes)))
  if (length(all_top_genes) > 0) {
    write.csv(data.frame(gene = all_top_genes), 
             file.path(out_dir, "all_repetitions_top_genes.csv"), row.names = FALSE)
  }
  
  # 保存模型选择频率汇总
  all_method_freq <- table(unlist(lapply(repetition_summaries, function(rep) {
    rep_names <- names(rep$method_counts)
    rep_freqs <- rep$method_counts
    rep(rep_names, rep_freqs)
  })))
  
  method_freq_summary <- data.frame(
    method = names(all_method_freq),
    frequency = as.numeric(all_method_freq)
  )
  write.csv(method_freq_summary, file.path(out_dir, "all_methods_frequency_summary.csv"), row.names = FALSE)
  
  # 保存性能汇总
  performance_summary <- data.frame(
    metric = c("AUC", "Accuracy", "Precision", "Recall", "F1"),
    mean = c(mean(all_val_auc), mean(all_val_acc), mean(all_val_precision), 
             mean(all_val_recall), mean(all_val_f1)),
    sd = c(sd(all_val_auc), sd(all_val_acc), sd(all_val_precision), 
           sd(all_val_recall), sd(all_val_f1))
  )
  write.csv(performance_summary, file.path(out_dir, "performance_summary.csv"), row.names = FALSE)
  
  # 保存所有详细结果
  saveRDS(all_repetition_results, file.path(out_dir, "nested_cv_results.rds"))
  
  # 更新进度记录
  update_progress(progress_file, "所有详细结果已保存到文件")
  
  return(list(
    best_method = best_method,
    best_tune_params = best_tune_params,
    average_auc = mean(all_val_auc),
    std_auc = sd(all_val_auc),
    average_accuracy = mean(all_val_acc),
    std_accuracy = sd(all_val_acc),
    average_precision = mean(all_val_precision),
    std_precision = sd(all_val_precision),
    average_recall = mean(all_val_recall),
    std_recall = sd(all_val_recall),
    average_f1 = mean(all_val_f1),
    std_f1 = sd(all_val_f1),
    all_results = all_repetition_results,
    repetition_summaries = repetition_summaries,
    all_top_genes = all_top_genes,
    method_frequency = all_method_freq
  ))
}

# Ensemble函数：基于外层CV结果的TOP 3-5模型加权平均概率
create_ensemble <- function(cv_results, top_k = 5) {
  cat("\n=== Creating Ensemble from Outer CV Results ===\n")
  
  # 提取所有外层CV结果
  all_repetition_results <- cv_results$all_results
  
  # 统计每个模型在外层CV中的平均AUC
  method_auc_scores <- list()
  method_count <- list()
  
  for (rep in all_repetition_results) {
    for (fold in rep) {
      if (!is.null(fold$all_models_info)) {
        for (model_info in fold$all_models_info) {
          method <- model_info$method
          auc_score <- model_info$val_accuracy
          
          if (!method %in% names(method_auc_scores)) {
            method_auc_scores[[method]] <- 0
            method_count[[method]] <- 0
          }
          method_auc_scores[[method]] <- method_auc_scores[[method]] + auc_score
          method_count[[method]] <- method_count[[method]] + 1
        }
      }
    }
  }
  
  # 计算平均AUC
  avg_auc_scores <- sapply(names(method_auc_scores), function(method) {
    method_auc_scores[[method]] / method_count[[method]]
  })
  
  # 选择TOP K模型
  top_methods <- names(sort(avg_auc_scores, decreasing = TRUE)[1:min(top_k, length(avg_auc_scores))])
  
  cat(sprintf("Top %d models by average outer CV AUC:\n", length(top_methods)))
  for (i in 1:length(top_methods)) {
    cat(sprintf("  %d. %s: AUC=%.3f\n", i, top_methods[i], avg_auc_scores[top_methods[i]]))
  }
  
  # 计算权重（基于AUC）
  weights <- avg_auc_scores[top_methods]
  weights <- weights / sum(weights)  # 归一化
  
  cat("Ensemble weights:\n")
  for (i in 1:length(top_methods)) {
    cat(sprintf("  %s: weight=%.3f\n", top_methods[i], weights[i]))
  }
  
  # 返回ensemble配置
  ensemble_config <- list(
    top_methods = top_methods,
    weights = weights,
    avg_auc_scores = avg_auc_scores[top_methods]
  )
  
  return(ensemble_config)
}

# 使用ensemble进行预测
ensemble_predict <- function(train_matrix, train_groups, test_matrix, test_groups, cv_results, ensemble_config, out_dir) {
  cat("\n=== Ensemble Prediction ===\n")
  
  top_methods <- ensemble_config$top_methods
  weights <- ensemble_config$weights
  
  # 从嵌套CV结果中提取最佳参数
  best_params_list <- list()
  all_repetition_results <- cv_results$all_results
  
  for (method in top_methods) {
    # 统计该模型在外层CV中的最佳参数
    param_counts <- list()
    
    for (rep in all_repetition_results) {
      for (fold in rep) {
        if (!is.null(fold$all_models_info)) {
          for (model_info in fold$all_models_info) {
            if (model_info$method == method && !is.null(model_info$best_tune)) {
              param_key <- paste(names(model_info$best_tune), model_info$best_tune, sep = "=", collapse = "|")
              if (!param_key %in% names(param_counts)) {
                param_counts[[param_key]] <- 0
              }
              param_counts[[param_key]] <- param_counts[[param_key]] + 1
            }
          }
        }
      }
    }
    
    # 选择最频繁的参数组合
    if (length(param_counts) > 0) {
      best_param_key <- names(which.max(param_counts))
      best_params <- list()
      param_pairs <- strsplit(best_param_key, "|")[[1]]
      for (pair in param_pairs) {
        parts <- strsplit(pair, "=")[[1]]
        if (length(parts) == 2) {
          param_name <- parts[1]
          param_value <- parts[2]
          # 尝试转换为数值
          if (!is.na(suppressWarnings(as.numeric(param_value)))) {
            param_value <- as.numeric(param_value)
          }
          best_params[[param_name]] <- param_value
        }
      }
      best_params_list[[method]] <- best_params
      cat(sprintf("Best parameters for %s: %s (count: %d)\n", 
                  method, best_param_key, max(unlist(param_counts))))
    } else {
      best_params_list[[method]] <- NULL
      cat(sprintf("No best parameters found for %s, using default\n", method))
    }
  }
  
  # 使用主流程的训练数据进行特征选择（避免数据泄露）
  # 在训练集上进行特征选择流程
  deg_result <- deg_limma_train(train_matrix, train_groups, adj_p = 0.01, lfc = 1)
  
  if (length(deg_result$sel) > 0) {
    candidate_genes <- deg_result$sel
    cat(sprintf("Found %d DE genes for ensemble\n", length(deg_result$sel)))
  } else {
    candidate_genes <- rownames(train_matrix)
    cat("No DE genes found, using all genes for ensemble\n")
  }
  
  # 随机森林特征选择
  trainX_full <- t(train_matrix[candidate_genes, , drop = FALSE])
  importance_result <- rf_importance_selection(trainX_full, train_groups, fixed_feature_count)
  selected_features <- importance_result$features
  
  # 准备测试数据
  testX <- t(test_matrix[selected_features, , drop = FALSE])
  
  # 为每个TOP模型训练最终模型
  ensemble_predictions <- list()
  
  for (i in 1:length(top_methods)) {
    method <- top_methods[i]
    weight <- weights[i]
    
    cat(sprintf("Training ensemble model %d/%d: %s (weight=%.3f)\n", 
                i, length(top_methods), method, weight))
    
    # 使用嵌套CV确定的最佳参数
    best_params <- best_params_list[[method]]
    
    if (!is.null(best_params) && length(best_params) > 0) {
      # 创建包含最佳参数的tuneGrid
      tune_grid <- as.data.frame(best_params, stringsAsFactors = FALSE)
      cat("Using best parameters from nested CV:\n")
      print(tune_grid)
    } else {
      # 使用默认参数
      tune_grid <- if (method %in% names(method_tune_grids)) {
        method_tune_grids[[method]][1, , drop = FALSE]
      } else {
        NULL
      }
      cat("Using default parameters\n")
    }
    
    # 训练最终模型
    final_model <- caret::train(
      x = t(train_matrix[selected_features, , drop = FALSE]),
      y = train_groups,
      method = method,
      trControl = caret::trainControl(
        method = "none",
        classProbs = TRUE,
        summaryFunction = twoClassSummary
      ),
      preProcess = if (method %in% c("knn", "svmRadial", "svmLinear", "svmPoly", "nnet", "pcaNNet")) c("range") else NULL,
      tuneGrid = tune_grid,
      metric = "ROC"
    )
    
    # 在测试集上预测
    pred_probs <- predict(final_model, newdata = testX, type = "prob")
    
    # 保存模型和预测结果
    ensemble_predictions[[method]] <- list(
      model = final_model,
      pred_probs = pred_probs,
      weight = weight
    )
    
    # 保存单个模型
    saveRDS(final_model, file.path(out_dir, sprintf("ensemble_model_%s.rds", method)))
  }
  
  # 计算加权平均概率
  positive_class <- levels(test_groups)[2]
  weighted_probs <- matrix(0, nrow = nrow(testX), ncol = 2)
  colnames(weighted_probs) <- c("Healthy", positive_class)
  
  for (method in top_methods) {
    pred_probs <- ensemble_predictions[[method]]$pred_probs
    weight <- ensemble_predictions[[method]]$weight
    weighted_probs <- weighted_probs + pred_probs * weight
  }
  
  # 计算ensemble性能
  pred <- factor(ifelse(weighted_probs[, positive_class] > 0.5, positive_class, "Healthy"),
                 levels = c("Healthy", positive_class))
  
  cm <- safe_confusion(pred, test_groups)
  
  # 计算所有性能指标（带除零保护）
  test_acc <- sum(diag(cm)) / sum(cm)
  
  # 精确率保护
  precision_denom <- sum(cm[, positive_class])
  test_precision <- ifelse(precision_denom > 0, cm[positive_class, positive_class] / precision_denom, 0)
  
  # 召回率保护
  recall_denom <- sum(cm[positive_class, ])
  test_recall <- ifelse(recall_denom > 0, cm[positive_class, positive_class] / recall_denom, 0)
  
  # F1分数保护
  f1_denom <- test_precision + test_recall
  test_f1 <- ifelse(f1_denom > 0, 2 * (test_precision * test_recall) / f1_denom, 0)
  test_auc <- as.numeric(pROC::auc(test_groups, weighted_probs[, positive_class]))
  
  cat(sprintf("Ensemble test accuracy: %.3f\n", test_acc))
  cat(sprintf("Ensemble test precision: %.3f\n", test_precision))
  cat(sprintf("Ensemble test recall: %.3f\n", test_recall))
  cat(sprintf("Ensemble test F1-score: %.3f\n", test_f1))
  cat(sprintf("Ensemble test AUC: %.3f\n", test_auc))
  
  # 保存ROC数据
  roc_data <- pROC::roc(test_groups, weighted_probs[, positive_class])
  roc_df <- data.frame(
    FPR = 1 - roc_data$specificities,
    TPR = roc_data$sensitivities
  )
  
  # 保存ensemble配置和结果
  ensemble_info <- list(
    ensemble_config = ensemble_config,
    ensemble_predictions = ensemble_predictions,
    test_accuracy = test_acc,
    test_precision = test_precision,
    test_recall = test_recall,
    test_f1 = test_f1,
    test_auc = test_auc,
    roc_data = roc_df,
    selected_features = selected_features
  )
  
  saveRDS(ensemble_info, file.path(out_dir, "ensemble_info.rds"))
  write.csv(roc_df, file.path(out_dir, "ensemble_roc_data.csv"), row.names = FALSE)
  
  cat(sprintf("Ensemble results saved to: %s\n", file.path(out_dir, "ensemble_info.rds")))
  
  return(ensemble_info)
}

# 最终模型训练和测试
final_model_training <- function(train_matrix, train_groups, test_matrix, test_groups, best_method, best_tune_params) {
  cat(sprintf("\n=== Final Model Training (%s) ===\n", best_method))
  
  # 在训练集上进行特征选择流程
  # 1. 差异表达分析
  deg_result <- deg_limma_train(train_matrix, train_groups, adj_p = 0.05, lfc = 1)
  
  if (length(deg_result$sel) > 0) {
    candidate_genes <- deg_result$sel
    cat(sprintf("Found %d DE genes for final model\n", length(deg_result$sel)))
  } else {
    candidate_genes <- rownames(train_matrix)
    cat("No DE genes found, using all genes for final model\n")
  }
  
  # 2. 随机森林特征选择
  trainX_full <- t(train_matrix[candidate_genes, , drop = FALSE])
  importance_result <- rf_importance_selection(trainX_full, train_groups, fixed_feature_count)
  selected_features <- importance_result$features
  
  cat(sprintf("Selected %d features for final model\n", length(selected_features)))
  
  # 3. 训练最终模型
  trainX <- t(train_matrix[selected_features, , drop = FALSE])
  testX  <- t(test_matrix[selected_features, , drop = FALSE])
  
  # 使用嵌套CV确定的最佳参数
  if (!is.null(best_tune_params) && length(best_tune_params) > 0) {
    cat("Using best tune parameters from nested CV:\n")
    print(best_tune_params)
    
    # 创建包含最佳参数的tuneGrid（确保正确转换）
    if (is.list(best_tune_params) && !is.data.frame(best_tune_params)) {
      tune_grid <- as.data.frame(best_tune_params, stringsAsFactors = FALSE)
    } else {
      tune_grid <- best_tune_params
    }
    
    # 确保tune_grid是单行data.frame
    if (nrow(tune_grid) > 1) {
      tune_grid <- tune_grid[1, , drop = FALSE]
      cat("Warning: Multiple parameter sets found, using first one\n")
    }
  } else {
    cat("Warning: No best tune parameters found, using default parameters\n")
    tune_grid <- if (best_method %in% names(method_tune_grids)) {
      method_tune_grids[[best_method]][1, , drop = FALSE]
    } else {
      NULL
    }
  }
  
  # 训练最终模型
  final_model <- caret::train(
    x = trainX,
    y = train_groups,
    method = best_method,
    trControl = caret::trainControl(
      method = "none",
      classProbs = TRUE,
      summaryFunction = twoClassSummary
    ),
    preProcess = if (scale_needed(best_method)) c("range") else NULL,
    tuneGrid = tune_grid,
    metric = "ROC"
  )
  
  # 在测试集上评估
  pred <- predict(final_model, newdata = testX)
  pred_probs <- predict(final_model, newdata = testX, type = "prob")
  
  cm <- safe_confusion(pred, test_groups)
  
  # 计算AUC和ROC数据（动态获取正类列名）
  positive_class <- levels(test_groups)[2]  # 第二个水平为正类（BRCA）
  
  # 计算所有性能指标（使用正类变量，带除零保护）
  test_acc <- sum(diag(cm)) / sum(cm)
  
  # 精确率保护
  precision_denom <- sum(cm[, positive_class])
  test_precision <- ifelse(precision_denom > 0, cm[positive_class, positive_class] / precision_denom, 0)
  
  # 召回率保护
  recall_denom <- sum(cm[positive_class, ])
  test_recall <- ifelse(recall_denom > 0, cm[positive_class, positive_class] / recall_denom, 0)
  
  # F1分数保护
  f1_denom <- test_precision + test_recall
  test_f1 <- ifelse(f1_denom > 0, 2 * (test_precision * test_recall) / f1_denom, 0)
  test_auc <- as.numeric(pROC::auc(test_groups, pred_probs[, positive_class]))
  roc_data <- pROC::roc(test_groups, pred_probs[, positive_class])
  
  cat(sprintf("Final model test accuracy: %.3f\n", test_acc))
  cat(sprintf("Final model test precision: %.3f\n", test_precision))
  cat(sprintf("Final model test recall: %.3f\n", test_recall))
  cat(sprintf("Final model test F1-score: %.3f\n", test_f1))
  cat(sprintf("Final model test AUC: %.3f\n", test_auc))
  
  # 保存ROC数据用于画图
  roc_df <- data.frame(
    FPR = 1 - roc_data$specificities,
    TPR = roc_data$sensitivities
  )
  
  return(list(
    final_model = final_model,
    test_accuracy = test_acc,
    test_precision = test_precision,
    test_recall = test_recall,
    test_f1 = test_f1,
    test_auc = test_auc,
    roc_data = roc_df,
    selected_features = selected_features,
    confusion_matrix = cm
  ))
}

# 数据加载函数
load_data <- function() {
  # 设置数据文件路径
  brca_file <- "e:/exosome/T-GEM/20251118/EVPs_in_BRCA_longRNAs.txt"
  healthy_file <- "e:/exosome/T-GEM/20251118/EVPs_in_Healthy_longRNAs.txt"
  
  # 检查文件是否存在
  if (!file.exists(brca_file)) {
    stop(sprintf("BRCA数据文件不存在: %s", brca_file))
  }
  if (!file.exists(healthy_file)) {
    stop(sprintf("Healthy数据文件不存在: %s", healthy_file))
  }
  
  cat("正在加载数据文件...\n")
  
  # 读取数据文件
  read_expr <- function(file_path) {
    df <- read.delim(file_path, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, check.names = FALSE)
    gene_col <- df[[1]]
    gene_col <- make.unique(as.character(gene_col))
    rownames(df) <- gene_col
    df <- df[, -1, drop = FALSE]
    df[] <- lapply(df, function(x) as.numeric(as.character(x)))
    df
  }
  
  BRCA_data <- read_expr(brca_file)
  Healthy_data <- read_expr(healthy_file)
  
  cat(sprintf("BRCA数据维度: %d行 x %d列\n", nrow(BRCA_data), ncol(BRCA_data)))
  cat(sprintf("Healthy数据维度: %d行 x %d列\n", nrow(Healthy_data), ncol(Healthy_data)))
  
  # 合并数据
  merged_data <- merge(BRCA_data, Healthy_data, by = "row.names", all = TRUE)
  rownames(merged_data) <- merged_data$Row.names
  merged_data$Row.names <- NULL
  
  expression_matrix <- as.data.frame(merged_data, check.names = FALSE)
  
  # 移除NA值
  initial_rows <- nrow(expression_matrix)
  expression_matrix <- na.omit(expression_matrix)
  if (nrow(expression_matrix) < initial_rows) {
    cat(sprintf("警告: 移除了 %d 个包含NA值的基因\n", initial_rows - nrow(expression_matrix)))
  }
  
  # 性别识别和样本过滤
  cat("\n=== 性别识别和样本过滤 ===\n")
  
  # 创建表达矩阵用于性别检查
  expr_matrix <- cbind(BRCA_data, Healthy_data)
  all_groups_temp <- c(rep("BRCA", ncol(BRCA_data)), rep("Healthy", ncol(Healthy_data)))
  
  # 检查性别相关基因
  check_genes <- c("XIST", "UTY")
  exists_genes <- check_genes[check_genes %in% rownames(expr_matrix)]
  
  cat("可用的性别标记基因:", paste(exists_genes, collapse = ", "), "\n")
  
  if(length(exists_genes) > 0) {
    # 提取性别标记基因表达数据
    check_data <- t(expr_matrix[exists_genes, ])
    check_data <- as.data.frame(check_data)
    check_data$Group <- all_groups_temp
    check_data$Sample <- colnames(expr_matrix)
    
    # 计算性别得分
    if("XIST" %in% exists_genes && "UTY" %in% exists_genes) {
      check_data$Sex_Score <- check_data$XIST - check_data$UTY
      # 根据性别得分分类
      check_data$Predicted_Sex <- ifelse(check_data$Sex_Score > 0, "Female", "Male")
    } else if("XIST" %in% exists_genes) {
      check_data$Predicted_Sex <- ifelse(check_data$XIST > median(check_data$XIST), "Female", "Male")
    } else if("UTY" %in% exists_genes) {
      check_data$Predicted_Sex <- ifelse(check_data$UTY > median(check_data$UTY), "Male", "Female")
    }
    
    # 统计性别分布
    sex_summary <- table(check_data$Group, check_data$Predicted_Sex)
    cat("样本性别分布:\n")
    print(sex_summary)
    
    # 保存性别检查结果
    write.csv(check_data, "e:/exosome/T-GEM/nest/sample_sex_check.csv", row.names = FALSE)
    
    # 样本过滤：移除男性样本和UTY表达异常的女性样本
    cat("\n进行样本过滤：移除男性样本和UTY表达异常的女性样本...\n")
    
    # 获取女性样本
    female_samples <- check_data$Sample[check_data$Predicted_Sex == "Female"]
    cat("女性样本数量:", length(female_samples), "\n")
    
    # 检查BRCA女性样本中UTY表达值大于10的异常样本
    brca_female_uty_high <- check_data %>% 
      filter(Group == "BRCA" & Predicted_Sex == "Female" & UTY > 10)
    
    if(nrow(brca_female_uty_high) > 0) {
      cat("发现UTY表达值大于10的BRCA女性样本:", nrow(brca_female_uty_high), "个\n")
      cat("这些样本的UTY表达值:\n")
      print(brca_female_uty_high[, c("Sample", "UTY")])
    } else {
      cat("未发现UTY表达值大于10的BRCA女性样本\n")
    }
    
    # 检查Healthy女性样本中UTY表达值大于10的异常样本
    healthy_female_uty_high <- check_data %>% 
      filter(Group == "Healthy" & Predicted_Sex == "Female" & UTY > 10)
    
    if(nrow(healthy_female_uty_high) > 0) {
      cat("发现UTY表达值大于10的Healthy女性样本:", nrow(healthy_female_uty_high), "个\n")
      cat("这些样本的UTY表达值:\n")
      print(healthy_female_uty_high[, c("Sample", "UTY")])
    } else {
      cat("未发现UTY表达值大于10的Healthy女性样本\n")
    }
    
    # 合并所有异常样本
    all_uty_high_samples <- c(brca_female_uty_high$Sample, healthy_female_uty_high$Sample)
    
    if(length(all_uty_high_samples) > 0) {
      cat(sprintf("总共发现 %d 个UTY表达值大于10的异常女性样本\n", length(all_uty_high_samples)))
      
      # 从女性样本中移除这些异常样本
      female_samples <- setdiff(female_samples, all_uty_high_samples)
      cat("移除异常样本后女性样本数量:", length(female_samples), "\n")
    } else {
      cat("未发现任何UTY表达值大于10的异常女性样本\n")
    }
    
    # 过滤表达矩阵
    expression_matrix <- expression_matrix[, colnames(expression_matrix) %in% female_samples, drop = FALSE]
    
    cat("过滤后表达矩阵维度:", dim(expression_matrix), "\n")
    
  } else {
    cat("警告: 未找到性别标记基因，使用原始数据\n")
  }
  
  # 创建样本标签
  brca_samples <- colnames(BRCA_data)
  healthy_samples <- colnames(Healthy_data)
  all_samples <- c(brca_samples, healthy_samples)
  
  # 确保只保留合并后存在的样本
  expression_matrix <- expression_matrix[, colnames(expression_matrix) %in% all_samples, drop = FALSE]
  
  # 创建样本分组
  all_groups <- factor(
    ifelse(colnames(expression_matrix) %in% brca_samples, "BRCA", "Healthy"),
    levels = c("Healthy", "BRCA")
  )
  names(all_groups) <- colnames(expression_matrix)
  
  cat(sprintf("最终数据维度: %d个基因 x %d个样本\n", 
              nrow(expression_matrix), ncol(expression_matrix)))
  cat(sprintf("样本分布: BRCA=%d, Healthy=%d\n", 
              sum(all_groups == "BRCA"), sum(all_groups == "Healthy")))
  
  # 检查类别不平衡
  class_ratio <- sum(all_groups == "BRCA") / sum(all_groups == "Healthy")
  cat(sprintf("类别比例 (BRCA/Healthy): %.3f\n", class_ratio))
  
  if (class_ratio < 0.5 || class_ratio > 2.0) {
    cat("警告: 检测到类别不平衡，将在模型训练中应用类别权重\n")
  }
  
  return(list(expression_matrix = expression_matrix, all_groups = all_groups))
}

# 主执行函数
main <- function() {
  # 定义输出目录（全局使用）
  out_dir <- "nested_cv_results"
  if (!dir.exists(out_dir)) {
    dir.create(out_dir)
  }
  if (!dir.exists(file.path(out_dir, "model_results"))) {
    dir.create(file.path(out_dir, "model_results"))
  }
  
  # 加载数据
  data <- load_data()
  expression_matrix <- data$expression_matrix
  all_groups <- data$all_groups
  
  # 固定80/20划分：外层CV使用80%数据，最终测试使用固定的20%留出集
  set.seed(2025)
  idx_train <- caret::createDataPartition(y = all_groups, p = 0.8, list = FALSE)
  train_samples <- colnames(expression_matrix)[idx_train]
  test_samples <- setdiff(colnames(expression_matrix), train_samples)
  
  train_matrix <- expression_matrix[, train_samples, drop = FALSE]
  test_matrix  <- expression_matrix[, test_samples, drop = FALSE]
  train_groups <- all_groups[train_samples]
  test_groups  <- all_groups[test_samples]
  
  cat("=== 固定数据划分 ===\n")
  cat(sprintf("训练集: %d个样本 (BRCA=%d, Healthy=%d)\n", 
              length(train_samples), sum(train_groups == "BRCA"), sum(train_groups == "Healthy")))
  cat(sprintf("测试集: %d个样本 (BRCA=%d, Healthy=%d)\n", 
              length(test_samples), sum(test_groups == "BRCA"), sum(test_groups == "Healthy")))
  
  # 运行嵌套交叉验证（仅使用训练集的80%数据）
  cv_results <- nested_cross_validation(train_matrix, train_groups, out_dir)
  
  # 训练最终模型（使用训练集和选出的最佳参数）
  final_results <- final_model_training(train_matrix, train_groups, test_matrix, test_groups,
                                      cv_results$best_method, cv_results$best_tune_params)
  
  # 创建基于外层CV结果的ensemble
  ensemble_config <- create_ensemble(cv_results, top_k = 5)
  
  # 使用ensemble进行预测
  ensemble_results <- ensemble_predict(train_matrix, train_groups, test_matrix, test_groups, cv_results, ensemble_config, out_dir)
  
  cat("\n=== Final Results ===\n")
  cat(sprintf("Best model: %s\n", cv_results$best_method))
  cat("--- Nested CV Performance ---\n")
  cat(sprintf("AUC: %.3f ± %.3f\n", cv_results$average_auc, cv_results$std_auc))
  cat(sprintf("Accuracy: %.3f ± %.3f\n", cv_results$average_accuracy, cv_results$std_accuracy))
  cat(sprintf("Precision: %.3f ± %.3f\n", cv_results$average_precision, cv_results$std_precision))
  cat(sprintf("Recall: %.3f ± %.3f\n", cv_results$average_recall, cv_results$std_recall))
  cat(sprintf("F1-score: %.3f ± %.3f\n", cv_results$average_f1, cv_results$std_f1))
  
  cat("--- Final Test Performance (Single Model) ---\n")
  cat(sprintf("Accuracy: %.3f\n", final_results$test_accuracy))
  cat(sprintf("Precision: %.3f\n", final_results$test_precision))
  cat(sprintf("Recall: %.3f\n", final_results$test_recall))
  cat(sprintf("F1-score: %.3f\n", final_results$test_f1))
  cat(sprintf("AUC: %.3f\n", final_results$test_auc))
  
  cat("--- Ensemble Test Performance (TOP 5 Models) ---\n")
  cat(sprintf("Accuracy: %.3f\n", ensemble_results$test_accuracy))
  cat(sprintf("Precision: %.3f\n", ensemble_results$test_precision))
  cat(sprintf("Recall: %.3f\n", ensemble_results$test_recall))
  cat(sprintf("F1-score: %.3f\n", ensemble_results$test_f1))
  cat(sprintf("AUC: %.3f\n", ensemble_results$test_auc))
  
  # 保存ROC数据用于画图
  write.csv(final_results$roc_data, file.path(out_dir, "final_roc_data.csv"), row.names = FALSE)
  cat(sprintf("ROC data saved to: %s\n", file.path(out_dir, "final_roc_data.csv")))
  
  # 保存最终模型用于后续预测
  saveRDS(final_results$final_model, file.path(out_dir, "final_model.rds"))
  cat(sprintf("Final model saved to: %s\n", file.path(out_dir, "final_model.rds")))
  
  # 保存特征列表
  write.csv(final_results$selected_features, file.path(out_dir, "selected_features.csv"), row.names = FALSE)
  cat(sprintf("Selected features saved to: %s\n", file.path(out_dir, "selected_features.csv")))
  
  # 保存模型配置信息
  model_info <- list(
    best_method = cv_results$best_method,
    best_tune_params = cv_results$best_tune_params,
    selected_features = final_results$selected_features,
    train_samples = train_samples,
    test_samples = test_samples
  )
  saveRDS(model_info, file.path(out_dir, "model_info.rds"))
  cat(sprintf("Model info saved to: %s\n", file.path(out_dir, "model_info.rds")))
  
  # 保存ensemble配置信息
  ensemble_info <- list(
    ensemble_config = ensemble_config,
    ensemble_results = ensemble_results,
    top_methods = ensemble_config$top_methods,
    weights = ensemble_config$weights
  )
  saveRDS(ensemble_info, file.path(out_dir, "ensemble_config.rds"))
  cat(sprintf("Ensemble configuration saved to: %s\n", file.path(out_dir, "ensemble_config.rds")))
  
  return(list(
    cv_results = cv_results, 
    final_results = final_results,
    ensemble_results = ensemble_results,
    train_samples = train_samples,
    test_samples = test_samples
  ))
}

# 运行主函数
if (interactive()) {
  results <- main()
}
