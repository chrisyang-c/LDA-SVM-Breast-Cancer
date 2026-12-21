# 1. 資料與執行位置
script_path <- local({
  frames <- sys.frames()
  paths <- unlist(lapply(frames, function(f) f$ofile))
  if (length(paths)) tail(paths, 1) else {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) sub("^--file=", "", a[1]) else NA_character_
  }
})
project_dir <- if (!is.na(script_path)) dirname(normalizePath(script_path)) else getwd()

run_analysis <- function(project_dir) {
  required <- c("MASS", "e1071")
  if (!all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
    stop("請先執行 00_install_packages.R。")
  input <- file.path(project_dir, "data", "HW01_Breast_Cancer_Data.csv")
  out <- file.path(project_dir, "results")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  sink(file.path(out, "analysis_report.txt"), split = TRUE)
  on.exit(sink(), add = TRUE)
  save_csv <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
  raw <- read.csv(input, fileEncoding = "UTF-8-BOM", check.names = TRUE,
                  na.strings = c("", "NA", "?"))
  raw$Class <- factor(raw$Class, levels = c("B", "M"))
  features <- setdiff(names(raw), c("Class", "ID", "PatientID"))
  stopifnot(nrow(raw) == 569L, length(features) == 30L, !anyNA(raw$Class),
            all(vapply(raw[features], is.numeric, logical(1))))
  X <- as.matrix(raw[features])
  stopifnot(!any(is.infinite(X)))
  save_csv(data.frame(variable = names(raw), missing = colSums(is.na(raw))), "missing_values.csv")
  cat("乳癌良性與惡性分類\n陽性：M；陰性：B\n")
  cat("資料：", nrow(raw), "筆，", ncol(X), "個數值特徵\n")
  cat("缺失值：", sum(is.na(raw)), "；完全重複列：", sum(duplicated(raw)), "\n")

  # 2. 分層切分與訓練內前處理
  set.seed(20261018)
  train_idx <- unlist(lapply(split(seq_len(nrow(raw)), raw$Class),
                            function(ii) sample(ii, floor(length(ii) * .8))), use.names = FALSE)
  test_idx <- setdiff(seq_len(nrow(raw)), train_idx)
  train_y <- raw$Class[train_idx]
  test_y <- raw$Class[test_idx]
  X_train <- X[train_idx, , drop = FALSE]
  X_test <- X[test_idx, , drop = FALSE]
  medians <- apply(X_train, 2, median, na.rm = TRUE)
  if (any(!is.finite(medians))) stop("訓練集中有整欄缺失，請檢查資料。")
  for (j in seq_len(ncol(X_train))) {
    X_train[is.na(X_train[, j]), j] <- medians[j]
    X_test[is.na(X_test[, j]), j] <- medians[j]
  }
  variance <- apply(X_train, 2, var)
  keep <- names(variance)[variance > 1e-10 & is.finite(variance)]
  X_train <- X_train[, keep, drop = FALSE]
  X_test <- X_test[, keep, drop = FALSE]
  max_pc <- min(5L, length(keep), nrow(X_train)-2L, min(table(train_y))-2L)
  pca <- prcomp(X_train, center = TRUE, scale. = TRUE)
  train_PC <- as.data.frame(pca$x[, seq_len(max_pc), drop = FALSE])
  test_PC <- as.data.frame(predict(pca, X_test)[, seq_len(max_pc), drop = FALSE])
  train_dat <- data.frame(Class = train_y, train_PC)
  test_dat <- data.frame(Class = test_y, test_PC)
  counts <- data.frame(Class = levels(raw$Class),
                       Full = as.integer(table(raw$Class)),
                       Train = as.integer(table(train_y)), Test = as.integer(table(test_y)))
  counts$Percent <- 100 * counts$Full / nrow(raw)
  print(counts, row.names = FALSE)
  save_csv(counts, "class_counts.csv")
  save_csv(data.frame(RowID = seq_len(nrow(raw)), Class = raw$Class,
                     Partition = ifelse(seq_len(nrow(raw)) %in% train_idx, "Train", "Test")), "data_split.csv")
  save_csv(data.frame(variable = keep, median = medians[keep], center = pca$center,
                     scale = pca$scale), "preprocessing.csv")
  explained <- pca$sdev^2 / sum(pca$sdev^2)
  save_csv(data.frame(PC = seq_along(explained), Proportion = explained,
                     Cumulative = cumsum(explained)), "pca_variance.csv")
  save_csv(data.frame(variable = rownames(pca$rotation), pca$rotation[, seq_len(max_pc)]), "pca_loadings.csv")
  cat("保留主成分：", max_pc, "；累積解釋比例：", sum(explained[seq_len(max_pc)]), "\n")

  # 3. 訓練資料探索與共變異數診斷
  selected <- c("mean_radius", "mean_concavity")
  descriptive <- do.call(rbind, lapply(selected, function(v) {
    do.call(rbind, lapply(levels(train_y), function(k) {
      z <- X_train[train_y == k, v]
      data.frame(Variable = v, Class = k, N = length(z), Mean = mean(z), SD = sd(z),
                 Q1 = unname(quantile(z, .25)), Median = median(z), Q3 = unname(quantile(z, .75)))
    }))
  }))
  save_csv(descriptive, "feature_descriptives.csv")
  correlation <- cor(X_train)
  pair_idx <- which(upper.tri(correlation), arr.ind = TRUE)
  correlations <- data.frame(Feature1 = colnames(X_train)[pair_idx[, 1]],
                             Feature2 = colnames(X_train)[pair_idx[, 2]], r = correlation[pair_idx])
  correlations <- correlations[order(-abs(correlations$r)), ]
  save_csv(correlations, "training_correlations.csv")
  Z <- scale(X_train, center = pca$center, scale = pca$scale)
  condition <- function(z) {
    ev <- eigen(cov(z), symmetric = TRUE, only.values = TRUE)$values
    max(ev) / min(ev)
  }
  diagnostics <- do.call(rbind, lapply(levels(train_y), function(k)
    data.frame(Class = k, N = sum(train_y == k),
               Condition_30 = condition(Z[train_y == k, ]),
               Condition_5 = condition(as.matrix(train_PC[train_y == k, ])),
               Covariance_parameters_30 = 30*31/2, Covariance_parameters_5 = 5*6/2)))
  save_csv(diagnostics, "covariance_diagnostics.csv")
  pc_variances <- data.frame(PC = names(train_PC),
                            B_variance = apply(train_PC[train_y == "B", ], 2, var),
                            M_variance = apply(train_PC[train_y == "M", ], 2, var))
  pc_variances$M_to_B <- pc_variances$M_variance / pc_variances$B_variance
  save_csv(pc_variances, "class_pc_variances.csv")

  # 4. 相同五個主成分建立四種模型；參數沿用題目範例
  models <- list(
    LDA = MASS::lda(Class ~ ., data = train_dat),
    QDA = MASS::qda(Class ~ ., data = train_dat),
    SVM_Linear = e1071::svm(Class ~ ., data = train_dat, kernel = "linear", cost = 1, scale = TRUE),
    SVM_RBF = e1071::svm(Class ~ ., data = train_dat, kernel = "radial", cost = 1,
                       gamma = 1/max_pc, scale = TRUE)
  )
  get_prediction <- function(model, newdata) {
    if (inherits(model, "lda") || inherits(model, "qda")) predict(model, newdata)$class
    else predict(model, newdata)
  }
  metric <- function(truth, pred) {
    TP <- sum(truth == "M" & pred == "M"); FN <- sum(truth == "M" & pred == "B")
    TN <- sum(truth == "B" & pred == "B"); FP <- sum(truth == "B" & pred == "M")
    divide <- function(a, b) if (b == 0) NA_real_ else a/b
    c(TN=TN, FP=FP, FN=FN, TP=TP, Accuracy=(TP+TN)/length(truth),
      Sensitivity=divide(TP, TP+FN), Specificity=divide(TN, TN+FP),
      Precision=divide(TP, TP+FP), F1=divide(2*TP, 2*TP+FP+FN),
      BalancedAccuracy=(divide(TP, TP+FN)+divide(TN, TN+FP))/2)
  }
  predictions <- lapply(models, get_prediction, newdata = test_dat)
  scores <- data.frame(Method = names(models), do.call(rbind, lapply(predictions,
                    function(z) metric(test_y, z))), row.names = NULL)
  train_predictions <- lapply(models, get_prediction, newdata = train_dat)
  train_scores <- data.frame(Method = names(models), do.call(rbind, lapply(train_predictions,
                           function(z) metric(train_y, z))), row.names = NULL)
  cat("\n獨立測試結果\n"); print(scores, row.names = FALSE, digits = 5)
  save_csv(scores, "model_metrics.csv")
  save_csv(train_scores, "training_metrics.csv")
  pred_csv <- data.frame(RowID = test_idx, Actual = test_y)
  for (nm in names(models)) {
    pred_csv[[nm]] <- predictions[[nm]]
    tab <- table(Actual = test_y, Predicted = factor(predictions[[nm]], levels = c("B", "M")))
    cat("\n", nm, "（列為實際，欄為預測）\n"); print(tab)
    save_csv(data.frame(Actual = rownames(tab), unclass(tab), check.names = FALSE),
             paste0("confusion_", nm, ".csv"))
  }
  save_csv(pred_csv, "test_predictions.csv")
  save_csv(data.frame(RowID = train_idx, Class = train_y, train_PC), "train_pca_scores.csv")
  save_csv(data.frame(RowID = test_idx, Class = test_y, test_PC), "test_pca_scores.csv")

  # 5. 圖表
  palette <- c(B = "#367792", M = "#B85B46")
  png(file.path(out, "01_feature_distributions.png"), width = 1600, height = 760, res = 160)
  par(mfrow=c(1,2), mar=c(4.5,4.7,3.5,1.5))
  for (v in selected) {
    boxplot(split(X_train[, v], train_y), col = palette,
            main = gsub("_", " ", v), xlab = "Class: B = benign, M = malignant", ylab = v,
            outline = FALSE)
    stripchart(split(X_train[, v], train_y), vertical = TRUE, method = "stack",
               at = 1:2, pch = 16, cex = .35, col = adjustcolor("#152F3A", alpha.f = .35), add = TRUE)
  }
  dev.off()
  png(file.path(out, "02_pca_projection.png"), width = 1400, height = 900, res = 160)
  par(mar=c(4.5,4.5,3.2,1.2))
  plot(train_PC$PC1, train_PC$PC2, col=adjustcolor(palette[as.character(train_y)], .7), pch=19,
       xlab=sprintf("PC1 (%.1f%%)",100*explained[1]), ylab=sprintf("PC2 (%.1f%%)",100*explained[2]),
       main="Training samples projected onto PC1 and PC2")
  legend("topright", c("B: benign", "M: malignant"), col=palette, pch=19, bty="n")
  dev.off()
  png(file.path(out, "03_model_comparison.png"), width = 1600, height = 1000, res = 160)
  par(mar=c(4.8,5,3,1), xpd=FALSE)
  cols <- c("#367792", "#B85B46", "#6A9275", "#9B7B4F", "#80709B")
  values <- t(as.matrix(scores[, c("Accuracy", "Sensitivity", "Specificity", "Precision", "F1")]))*100
  positions <- barplot(values, beside=TRUE, ylim=c(0,118), axes=FALSE, col=cols,
                       names.arg=c("LDA", "QDA", "Linear SVM", "RBF SVM"),
                       ylab="Test performance (%)", main="Four models on the same 115 test samples")
  axis(2, at=seq(0,100,20), las=1)
  text(positions, values+2, labels=sprintf("%.1f",values), cex=.65)
  legend("top", legend=rownames(values), fill=cols, horiz=TRUE, bty="n", cex=.8)
  dev.off()

  # 6. 保存完整前處理與模型，供重跑核對
  bundle <- list(features=features, keep=keep, medians=medians, pca=pca, n_pc=max_pc,
                 models=models, train_idx=train_idx, test_idx=test_idx, positive="M", seed=20261018,
                 train_dat=train_dat, test_dat=test_dat)
  saveRDS(bundle, file.path(out, "models_and_preprocessing.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  stopifnot(length(intersect(train_idx,test_idx)) == 0L,
            length(union(train_idx,test_idx)) == nrow(raw),
            all(scores$TN+scores$FP+scores$FN+scores$TP == length(test_idx)),
            all(abs(pca$center-colMeans(X_train)) < 1e-10),
            all(abs(pca$scale-apply(X_train,2,sd)) < 1e-10))
  cat("\n切分、前處理與混淆矩陣檢查通過。\n")
  cat("SVM 固定參數：linear C=1；RBF C=1、gamma=0.2；未以測試資料調參。\n")
  cat("輸出：", out, "\n")
  invisible(list(metrics=scores, models=bundle, predictions=pred_csv))
}
analysis <- run_analysis(project_dir)
