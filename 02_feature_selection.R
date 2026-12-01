# ==============================================================================
# 项目名称：NHANES III 脂肪肝 (SLD) 聚类分型与心血管预后分析
# 脚本功能：缺失值插补、正态转换、标准化、相关性去冗余、特征筛选、无监督聚类及生存分析
# ==============================================================================
setwd("D:/NHANES_SLD_CVD")

# 加载核心包
library(readxl)
library(dplyr)
library(mice)
library(glmnet)
library(randomForest)
library(mclust)
library(factoextra)
library(cluster)
library(ggplot2)
library(patchwork)
library(survey)
library(survival)
library(broom)
library(corrplot)
library(e1071)
library(reshape2)
library(writexl)
library(tidyr)
# 输出目录与保存函数
out_dir <- "data/xlsx"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

save_xlsx <- function(df, name) {
  writexl::write_xlsx(df, file.path(out_dir, paste0(name, ".xlsx")))
  message("已导出: ", name, ".xlsx  (", nrow(df), " 行 × ", ncol(df), " 列)")
}

# ==============================================================================
# 1. 读入数据与缺失值评估
# ==============================================================================
sld_features <- read_excel("D:/NHANES_SLD_CVD/data/xlsx/58_9_sld_features_for_clustering.xlsx")

# 检查数据维度和前几行
dim(sld_features)  # 3700   67
head(sld_features[, 1:10])

# 定义不需要参与插补和标准化的核心变量和结局变量
id_vars <- c("SEQN", "SLD_binary", "SDPPSU6", "SDPSTRA6", "WTPFEX6", 
             "eligstat", "mortstat", "permth_exm", "ucod_leading")

# 提取出所有需要参与聚类的候选特征（剔除核心变量）
candidate_features <- sld_features %>% select(-all_of(id_vars))
dim(candidate_features)  # [1] 3700   58

# 计算缺失率并剔除>30%的变量
missing_rate <- colMeans(is.na(candidate_features))

miss_diagnostic <- data.frame(
  Variable = names(candidate_features),
  N_Total = nrow(candidate_features),
  N_Missing = colSums(is.na(candidate_features)),
  Miss_Rate = round(colMeans(is.na(candidate_features)) * 100, 2) # 转换为百分比
) %>%
  mutate(
    N_Valid = N_Total - N_Missing,
    # 标记状态，超过30%标为"剔除"
    Status = ifelse(Miss_Rate > 30, "剔除 (>30%)", "保留")
  ) %>%
  arrange(desc(Miss_Rate)) # 按缺失率从高到低排序

miss_diagnostic
save_xlsx(miss_diagnostic,"02_01_features_58_miss_rate")

# 找出缺失率 <= 30% 的变量名
keep_features <- names(missing_rate[missing_rate <= 0.30])
cat("\n过滤完成！剩余特征数量：", length(keep_features), "个\n")  #52个

# 打印被删掉的变量
drop_features <- names(missing_rate[missing_rate > 0.30])
cat("因缺失率 > 30% 被删除的变量有：\n")
print(drop_features)
# [1] "EOP"   "BOP"   "LCPSI" "AAPSI" "ABPSI" "LPPSI"

# 过滤数据集（保留ID和符合条件的特征）
sld_features_filtered <- sld_features %>% 
  select(all_of(id_vars), all_of(keep_features))


# ==============================================================================
# 2. 多重插补 (MICE)
# ==============================================================================
# 仅提取特征集进行插补（不包含结局，防止信息泄漏）
data_to_impute <- sld_features_filtered %>% select(all_of(keep_features))

# 设置随机种子，保证结果可重复
set.seed(123) 

# 运行多重插补（m=5 代表生成5套数据，maxit=5 代表迭代5次）
# 注意：如果数据量大，可以开启多核并行，但这里直接跑即可
imp <- mice(data_to_impute, m = 5, maxit = 5, method = 'pmm', printFlag = FALSE)

# 提取第1套完整的插补数据（聚类分析通常用第1套即可）
data_imputed <- complete(imp, action = 1)

cat("MICE 插补完成！当前数据是否还有缺失值？", any(is.na(data_imputed)), "\n")


# ==============================================================================
# 3. 正态性检验、偏态转换与 Z-score 标准化 (先转换后标准化)
# ==============================================================================
# 计算插补后数据的原始偏度
skew_orig <- apply(data_imputed, 2, skewness, na.rm = TRUE)

cat("\n原始严重右偏 (偏度 > 1) 的变量有：\n")
print(names(skew_orig[skew_orig > 1]))

# 准备一个用于存放转换后数据的数据框
data_transformed <- data_imputed

# 遍历所有变量，进行精准转换
for (v in names(skew_orig)) {
  # 只有偏度> 1的右偏变量才需要处理
  if (skew_orig[v] > 1) {
    
    # 特殊处理：RDW (RWPSI) 用平方根
    if (v == "RWPSI") {
      data_transformed[[v]] <- sqrt(data_transformed[[v]])
    } 
    # 其余偏态变量统一使用log1p (自然对数 ln(x+1)，防止0报错)
    else {
      data_transformed[[v]] <- log1p(data_transformed[[v]])
    }
  }
}

# 重新计算转换后的偏
skew_new <- apply(data_transformed, 2, skewness, na.rm = TRUE)
cat("\n转换后的偏度 (重点看那些原本 > 1 的变量)：\n")
print(skew_new[names(skew_orig[skew_orig > 1])])

# 全量 Z-score 标准化 (HSSEX是性别 1/2，如果不想让它被缩放，可以单独提出来)
# 先备份性别
sex_vec <- data_transformed$HSSEX

# 去掉性别进行标准化
data_for_scale <- data_transformed %>% select(-HSSEX)
data_scaled <- as.data.frame(scale(data_for_scale))

# 把性别加回来 (保留 1=男, 2=女 的原始属性，或者转为 0/1 因子)
data_scaled$HSSEX <- sex_vec

# 把性别转为 0/1 哑变量。假设 1=男，2=女
data_scaled$HSSEX <- ifelse(data_scaled$HSSEX == 1, 1, 0) 

cat("标准化完成！检查标准化后的均值（应约等于0）：\n")
summary(colMeans(data_scaled))

cat("\n--- 标准化后标准差检查 (应接近1) ---\n")
print(head(apply(data_scaled, 2, sd)))

# ==========================================
# 极端值处理
# ==========================================
threshold <- 5
# 截断法 (Winsorizing/Capping) 
# 将超出 ±5 的值强行拉回到 ±5
data_capped <- data_scaled
data_capped[data_capped > threshold] <- threshold
data_capped[data_capped < -threshold] <- -threshold

# 检查有多少值被截断了
n_capped_values <- sum(abs(data_scaled) > threshold, na.rm = TRUE)
cat("\n共有", n_capped_values, "个数值点被截断在 ±5 范围内。\n")



# 把核心变量（ID、权重、随访结局）加回去，用于后续做LASSO特征筛选和聚类
#sld_final_ready <- bind_cols(
#  sld_features_filtered %>% select(all_of(id_vars)),
#  data_scaled
#)

sld_final_ready <- bind_cols(
  sld_features_filtered %>% select(all_of(id_vars)),
  data_capped
)

# 查看最终用于特征筛选和聚类的数据框
str(sld_final_ready)
dim(sld_final_ready) #[1] 3700   61
names(sld_final_ready)


# ==============================================================================
# 4. 插补效果可视化校验 (MSE/RMSE与热图)
# ==============================================================================
# 准备两套数据
# 数据 A：未插补的原始数据(含有NA)，即放进mice之前的那个数据框
original_data <- data_to_impute 

# 数据 B：MICE插补后的完整数据（未标准化，即插补后、scale 之前的那份）
imputed_data <- data_imputed

# 校验一下两者列数是否完全一致
stopifnot(identical(names(original_data), names(imputed_data)))

# 计算相关系数矩阵并评估MSE和RMSE
# 原始数据含有NA，计算相关矩阵时使用 pairwise.complete.obs（成对剔除缺失）
cor_original <- cor(original_data, use = "pairwise.complete.obs")

# 插补后的数据是完整的，直接计算
cor_imputed <- cor(imputed_data)

# 计算两个相关系数矩阵的差异矩阵
diff_matrix <- cor_original - cor_imputed

# 计算MSE（均方误差）和RMSE（均方根误差）
mse <- mean(diff_matrix^2, na.rm = TRUE)
rmse <- sqrt(mse)

# 将结果打印出来（转换为百分比）
cat(sprintf("MSE (均方误差): %.4f%%\n", mse * 100)) # MSE (均方误差): 0.0045%
cat(sprintf("RMSE (均方根误差): %.4f%%\n", rmse * 100)) # RMSE (均方根误差): 0.6671%
 

# 3. 绘制相关矩阵对比热图
# 提取下三角矩阵（去除对角线的 1 和重复的上三角）
cor_original[lower.tri(cor_original, diag = TRUE)] <- NA
cor_imputed[lower.tri(cor_imputed, diag = TRUE)] <- NA

# 转换为长格式
plot_data_orig <- melt(cor_original, na.rm = TRUE)
plot_data_orig$Type <- "Unimputed Original Data"

plot_data_imp <- melt(cor_imputed, na.rm = TRUE)
plot_data_imp$Type <- "MICE Imputed Data"

plot_data <- rbind(plot_data_orig, plot_data_imp)

# 绘制对比热图
p_cor <- ggplot(plot_data, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile() +
  facet_wrap(~ Type, ncol = 2) +
  scale_fill_gradient2(low = "#2166ac", high = "#b2182b", mid = "white", 
                       midpoint = 0, limit = c(-1, 1), name = "Correlation") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
    axis.text.y = element_text(size = 5),
    axis.title = element_blank(),
    strip.text = element_text(size = 12, face = "bold")
  ) +
  labs(title = "Comparison of Correlation Matrices: Original vs MICE Imputed")

# 显示图
print(p_cor)

# 保存高分辨率图（宽 12，高 6）
ggsave("02_01_Correlation_Matrix_Comparison.png", plot = p_cor, width = 12, height = 6, dpi = 300)


library(corrplot)
# 提取两个矩阵的向量并计算它们之间的整体相关系数
# 注意：因为原始矩阵可能有 NA，我们要去掉 NA 再算
r_value <- cor(as.vector(cor_original), 
               as.vector(cor_imputed), 
               use = "complete.obs")

# 打印算出来的相似度
cat(sprintf("原始矩阵与插补矩阵的整体相关系数: %.4f\n", r_value)) 
#原始矩阵与插补矩阵的整体相关系数: 0.9992

# 构建一个 2x2 的矩阵用于画图
similarity_mat <- matrix(c(1, r_value, r_value, 1), nrow = 2, ncol = 2)
colnames(similarity_mat) <- c("raw", "imputed")
rownames(similarity_mat) <- c("raw", "imputed")

# 绘制气泡图，导出为图片
# 先打印真实的相关系数，看看它是否接近 1
print(sprintf("真实的相似度系数: %.6f", r_value))

png("02_02_插补前后整体数据相似度气泡图.png", width = 800, height = 800, res = 120)
corrplot(similarity_mat, 
         method = "circle",           
         type = "upper",              
         addCoef.col = "white",       
         number.cex = 1.5,            
         number.digits = 4,           
         tl.col = "black",            
         tl.srt = 0,                  
         col = colorRampPalette(c("white", "red"))(200), 
         tl.cex = 1.5,                
         cl.pos = "r",                
         cl.cex = 1.2)         

title("Similarity of Raw and Imputed Data", cex.main = 1.5)
dev.off()


# ==============================================================================
# 5. 斯皮尔曼相关性分析 (仅作可视化和临床参考，不机械剔除)
# ==============================================================================
library(corrplot)

# 排除 ID、二分类（性别）和结局变量
x_vars <- setdiff(names(sld_final_ready), c(id_vars, "HSSEX"))
X_cor <- sld_final_ready[, x_vars]

# 计算 Spearman 相关系数矩阵
spearman_cor <- cor(X_cor, method = "spearman", use = "complete.obs")

# 画热图 (放进补充材料)
png("02_Spearman_Correlation_Heatmap.png", width = 2500, height = 2500, res = 300)
corrplot(spearman_cor, method = "color", type = "upper", 
         order = "hclust", tl.col = "black", tl.cex = 0.5,
         title = "Spearman Correlation Matrix", mar = c(0,0,2,0))
dev.off()

# 找出高度相关的变量对（打印出来自己心里有数，不删除）
high_cor_indices <- which(abs(spearman_cor) > 0.8 & upper.tri(spearman_cor), arr.ind = TRUE)
high_cor_pairs <- data.frame(
  Var1 = rownames(spearman_cor)[high_cor_indices[, 1]],
  Var2 = colnames(spearman_cor)[high_cor_indices[, 2]],
  Correlation = round(spearman_cor[high_cor_indices], 3)
) %>% arrange(desc(abs(Correlation)))
cat("\n高度相关的变量对（r > 0.8），仅作参考不剔除：\n"); print(high_cor_pairs)

#高度相关的变量对（r > 0.8），仅作参考不剔除：
#Var1     Var2 Correlation
#1    HGPSI      HTP       0.969
#2    I1PSI  HOMA_IR       0.953
#3    TGPSI      TyG       0.951
#4    WCPSI      GRP       0.913
#5    MVPSI    MCPSI       0.911
#6   BMPBMI BMPWAIST       0.886
#7 BMPWAIST    BMPWT       0.875
#8   BMPBMI    BMPWT       0.853
#9    RCPSI      HTP       0.817


# ==============================================================================
# 6. LASSO 回归 (特征筛选)
# ==============================================================================
# 准备数据：sld_final_ready（数据转换以及标准化后的数据集）
# 提取特征矩阵 X（排除 ID 和结局变量）
x_vars_for_lasso <- setdiff(names(sld_final_ready), id_vars)
X <- as.matrix(sld_final_ready[, x_vars_for_lasso])

# 定义结局变量Y (CVD死亡 = 1，其他 = 0)
# 根据字典：001=心脏病，005=脑血管病
y_cvd <- ifelse(sld_final_ready$mortstat == 1 & 
                  sld_final_ready$ucod_leading %in% c(1, 5), 1, 0)
table(y_cvd) #0: 3284 ; 1: 416

# 跑LASSO模型（交叉验证）
set.seed(123)
# 这里加入了 weights = sld_final_ready$WTPFEX6，把抽样权重考虑进去
cv_fit <- cv.glmnet(X, y_cvd, family = "binomial", 
                    #weights = sld_final_ready$WTPFEX6, 
                    alpha = 1, nfolds = 10,
                    type.measure = "auc")

# 提取最佳Lambda对应的非零系数变量
# 使用lambda.1se（严格的筛选，防止过拟合）
coef_matrix <- coef(cv_fit, s = "lambda.1se")
lasso_features <- rownames(coef_matrix)[coef_matrix[, 1] != 0]
lasso_features <- lasso_features[lasso_features != "(Intercept)"]

cat("LASSO 筛选出的特征有：\n"); print(lasso_features)
#[1] "HSAGEIR"  "PEPMNK1R" "GHP"

# 绘图：CV曲线与系数路径
png("02_03_LASSO_CV_Plot.png", width = 800, height = 600)
plot(cv_fit)
dev.off()


# 绘制系数路径图
png("02_04_LASSO_Coefficient_Path.png", width = 1000, height = 800, res = 150)

# 绘制系数路径图 (X轴设定为 lambda)
# 在glmnet中，xvar = "lambda" 自动就会把 X 轴显示为 log(lambda)
plot(cv_fit$glmnet.fit, xvar = "lambda", label = FALSE)

# 加上最佳 Lambda 的两条虚线
# 画lambda.1se的线 (蓝色) - 注意要用 log(cv_fit$lambda.1se)
abline(v = log(cv_fit$lambda.1se), col = "blue", lty = 2, lwd = 1.5)

# 画lambda.min的线 (红色) - 注意要用 log(cv_fit$lambda.min)
abline(v = log(cv_fit$lambda.min), col = "red", lty = 2, lwd = 1.5)

# 添加图例
legend("topright", 
       legend = c("lambda.min", "lambda.1se"), 
       col = c("red", "blue"), 
       lty = 2, lwd = 1.5, 
       bty = "n",                 # 去掉图例边框
       cex = 0.9)

dev.off()

# 绘制系数分布图
# 提取lambda.1se对应的系数矩阵
coef_1se <- coef(cv_fit, s = "lambda.1se")

# 将系数矩阵转换为数据框，方便画图
coef_df <- data.frame(
  Variable = rownames(coef_1se),
  Coefficient = as.numeric(coef_1se)
) %>%
  # 去掉截距项 (Intercept)和系数为 0 的变量
  filter(Variable != "(Intercept)" & Coefficient != 0) %>%
  # 按照系数大小排序，让画出来的图有阶梯感
  arrange(Coefficient) %>%
  # 标记正负方向（正数代表危险因素，负数代表保护因素）
  mutate(
    Direction = ifelse(Coefficient > 0, "Risk Factor (+)", "Protective Factor (-)")
  )

# 看看提取出来的数据
print(coef_df)

# 绘制系数分布图（条形图）
p_coef <- ggplot(coef_df, aes(x = reorder(Variable, Coefficient), y = Coefficient, fill = Direction)) +
  geom_bar(stat = "identity", width = 0.7) +
  coord_flip() + # 翻转坐标轴，让变量名横向显示
  scale_fill_manual(values = c("Protective Factor (-)" = "#2166ac", "Risk Factor (+)" = "#b2182b")) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    axis.text = element_text(size = 11, color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(
    title = "LASSO Regression Coefficients (lambda.1se)",
    x = "Variables",
    y = "Coefficient Value (Log-Odds)"
  )

# 显示图片
print(p_coef)

# 保存图片
ggsave("02_05_LASSO_Coefficient_Distribution.png", plot = p_coef, width = 8, height = 6, dpi = 300)


# ==============================================================================
# 7. 随机森林 (特征验证)
# ==============================================================================
# install.packages("randomForest")
library(randomForest)

# 准备数据
y_cvd_factor <- as.factor(y_cvd)
rf_data <- data.frame(X, y = y_cvd_factor)

# 跑随机森林模型
set.seed(123)
# 加入权重
rf_model <- randomForest(y ~ ., data = rf_data, 
                         ntree = 500, importance = TRUE)
                         #weights = sld_final_ready$WTPFEX6)

# 提取变量重要性
importance_matrix <- importance(rf_model)
# 按 MeanDecreaseGini 降序排列
importance_sorted <- importance_matrix[order(importance_matrix[, "MeanDecreaseGini"], decreasing = TRUE), ]

cat("随机森林Top 20重要特征有：\n"); print(head(importance_sorted, 20))

# 转换为数据框
RF_df_imp <- as.data.frame(importance_sorted)

# 将行名提取出来，变成名为 "Feature" 的第一列
library(tibble)
RF_df_final <- rownames_to_column(RF_df_imp, var = "Feature")

# 使用 writexl 导出
write_xlsx(RF_df_final, path = "RF_feature_imp.xlsx")


# 画重要性条形图
imp_df <- data.frame(Variable = rownames(importance_sorted), 
                     Importance = importance_sorted[, "MeanDecreaseGini"])
imp_df_top <- head(imp_df, 20)

p_rf <- ggplot(imp_df_top, aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Random Forest Variable Importance (Top 20)", x = "Variables", y = "Importance")+
  theme(plot.title = element_text(hjust = 0.5))
print(p_rf)
ggsave("02_06_RF_Variable_Importance.png",plot = p_rf, width = 8, height = 6)

# ==============================================================================
# boruta 特征选择
# ==============================================================================
#install.packages("Boruta")
library(Boruta)

# 1. 准备Boruta输入数据
# 注意Boruta要求结局是因子类型，和随机森林的y_cvd_factor保持一致
boruta_data <- data.frame(X, y = y_cvd_factor)

# 运行Boruta特征筛选，适配NHANES复杂抽样权重
set.seed(123) # 固定随机种子保证结果可复现
boruta_result <- Boruta(
  y ~ .,
  data = boruta_data,
  ntree = 500, # 和随机森林的树数量保持一致
  doTrace = 2, # 实时输出筛选进度，方便查看运行状态
  #传入NHANES的抽样权重，和随机森林的权重设置完全对齐（放弃）
  #weights = sld_final_ready$WTPFEX6,
  maxRuns = 300 # 适配样本量，避免无意义的超长迭代
)

# 查看筛选结果
print(boruta_result) # 输出总体统计：确认/暂定/拒绝的变量数量
table(boruta_result$finalDecision)
getSelectedAttributes(boruta_result, withTentative = FALSE) # 输出最终确认的重要变量名

# 可视化筛选过程
png("02_boruta_Variable_Importance.png", width = 3000, height = 1500, res = 300)
plot(boruta_result, las = 2, cex.axis = 0.7) 
dev.off()


# 一键自动判定所有待定的特征，比较粗暴，可以只看确定的特征。
# boruta_final <- TentativeRoughFix(boruta_result)

# 输出最终100%确认的所有重要特征
#final_boruta_vars <- getSelectedAttributes(boruta_final, withTentative = FALSE)
#print(final_boruta_vars)

# 提取Boruta的统计信息
boruta_stats <- attStats(boruta_result)

# 将行名（变量名）转换成单独的一列
boruta_stats$Variable <- rownames(boruta_stats)

# 筛选出35个"Confirmed"的重要变量，并按重要性中位数降序排列
boruta_top_35_vars <- boruta_stats %>%
  filter(decision == "Confirmed") %>%
  arrange(desc(medianImp)) %>%
  select(Variable, meanImp, medianImp, minImp, maxImp, decision)

# 4. 打印查看
cat("\n================ Boruta 确认的 35 个重要变量 (按重要性排序) ================\n");print(boruta_top_35_vars, row.names = FALSE)

# 导出为 Excel
save_xlsx(boruta_top_35_vars, "02_Boruta_Top_35_Features")

#==========
# lamda.min结果提取
#==========
# 1. 提取 lambda.min 对应的系数矩阵
lasso_coef_min <- coef(cv_fit, s = "lambda.min")

# 2. 提取非零变量名
lasso_features_min <- rownames(lasso_coef_min)[lasso_coef_min[, 1] != 0]
lasso_features_min <- lasso_features_min[lasso_features_min != "(Intercept)"]

cat("================ LASSO (lambda.min) 筛选出的特征 ================\n");print(lasso_features_min)
cat("共筛选出", length(lasso_features_min), "个变量。\n")
#[1] "HSAGEIR"  "BMPWAIST" "BMPHT"    "PEPMNK1R" "GRP"      "HTP"      "RWPSI"   
#[8] "ATPSI"    "GBPSI"    "CEPSI"    "GHP"

# 3. 把系数转换成表格，按绝对值大小排个序
lasso_coef_min_df <- data.frame(
  Variable = rownames(lasso_coef_min),
  Coefficient = as.numeric(lasso_coef_min)
) %>%
  filter(Variable != "(Intercept)" & Coefficient != 0) %>%
  arrange(desc(abs(Coefficient))) # 按影响程度降序

print(lasso_coef_min_df)

# ==============================================================================
# 7. 皮尔逊相关系数去除冗余变量
# ==============================================================================
library(corrplot)

# 计算53个变量的相关系数矩阵（此时数据已插补，无 NA）
pcor_matrix <- cor(sld_final_ready[, x_vars], use = "complete.obs")

# 找出行列相关系数绝对值 > 0.8 的变量对（高度共线）
high_cor_indices <- which(abs(pcor_matrix) > 0.8 & upper.tri(pcor_matrix), arr.ind = TRUE)
high_cor_pairs <- data.frame(
  Var1 = rownames(pcor_matrix)[high_cor_indices[, 1]],
  Var2 = colnames(pcor_matrix)[high_cor_indices[, 2]],
  Correlation = pcor_matrix[high_cor_indices]
)
cat("高度相关的变量对（r > 0.8）：\n")
print(high_cor_pairs)

# 53 个变量的相关系数热图
png("02_07_Pearson_Correlation_53_Features.png", width = 3000, height = 3000, res = 300)

corrplot(pcor_matrix, method = "color", type = "upper", 
         order = "hclust", tl.col = "black", tl.cex = 0.6,
         title = "Pearson Correlation Matrix of 53 Features", mar = c(0,0,3,0))

dev.off() 

# 绘制最终LASSO筛选出的8个变量的相关系数热图
png("02_08_Pearson_Correlation_8_Features.png", width = 2500, height = 2500, res = 300)
corrplot(cor(sld_final_ready %>% select(WHtR, PEPMNK1R, MVPSI, RWPSI, APPSI, BUPSI, GHP, `FIB-4`)), 
         method = "number", type = "lower", tl.col = "black", tl.srt = 45,
         title = "Pearson Correlation Matrix of 8 Core Features", mar = c(0,0,2,0))
dev.off() 




#####################################
# GFMM 聚类分析
#####################################
# 1. 安装并加载 mclust
# install.packages("mclust")
library(mclust)
library(dplyr)

# 2. 准备数据（使用Z-score标准化后的数据，最适合FMM）
# transformed_8 是经过log/sqrt转换后的数据
data_for_mclust <- as.data.frame(scale(transformed_8))

# 3. 运行 Mclust（它会自动测试K=1到K=9，以及各种不同的协方差结构）
set.seed(123)
mclust_res <- Mclust(data_for_mclust)

# 4. 看看它选了哪个最佳模型和分类数 (K)
summary(mclust_res)

# 5. 提取BIC图
plot(mclust_res, what = "BIC")

png("BIC_Original.png", width = 1200, height = 800, res = 150)
plot(mclust_res, what = "BIC")
dev.off()


# 6. 提取分类结果（硬标签）和概率（软标签）
cluster_labels <- mclust_res$classification # 每个人被分到哪一类
cluster_probs <- mclust_res$uncertainty     # 这个人分类的“不确定度”（越小越好）

# 把标签加回数据框
sld_final_ready_mclust <- sld_final_ready
sld_final_ready_mclust$FMM_Cluster <- as.factor(cluster_labels)

# 看看分了多少类，每类多少人
table(sld_final_ready_mclust$FMM_Cluster)


# ==========================================================
# 7. 强制使用K=3重新拟合FMM模型 (VVV模型在K=3时BIC表现最好)
# ==========================================================
set.seed(123)
mod2_k3 <- Mclust(data_for_mclust, G = 3, modelNames = "VVV")

# 提取 K=3 的分类标签
fmm_3_labels <- mod2_k3$classification

# 把 K=3 的标签加回数据框
sld_final_ready_mclust$FMM_Cluster_K3 <- as.factor(fmm_3_labels)

# 看看强制分 3 类后，每类多少人
cat("FMM (K=3) 分类人数分布：\n")
print(table(sld_final_ready_mclust$FMM_Cluster_K3))


# ==========================================================
# 8. 降维可视化 (MclustDR)
# ==========================================================

# 1. 提取降维模型
drmod <- MclustDR(mod2_k3, lambda = 1)

# 2. 【最稳妥的计算方法】原数据矩阵 乘以 降维投影矩阵
# mod2_k3$data 是 3700 x 8 的原始数据
# drmod$basis 是 8 x 2 的投影方向
dr_matrix <- as.matrix(mod2_k3$data) %*% drmod$basis

# 3. 构建 ggplot 画图数据框
df_dr <- data.frame(
  DR1 = dr_matrix[, 1],
  DR2 = dr_matrix[, 2],
  Cluster = as.factor(mod2_k3$classification)
)

# 4. 绘制漂亮的降维散点图
p_dr <- ggplot(df_dr, aes(x = DR1, y = DR2, color = Cluster)) +
  geom_point(alpha = 0.6, size = 1.5) +
  stat_ellipse(level = 0.95, size = 1) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal() +
  labs(
    title = "FMM Clustering (K=3) Dimension Reduction",
    x = "Dimension 1",
    y = "Dimension 2"
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p_dr)

# ==========================================================
# 9. 极度加分的稳健性验证：K-means (K=3) vs FMM (K=3)
# ==========================================================
# 如果你前面已经跑过 K-means 并存了标签 (sld_final_ready_kmeans$Cluster)
cat("\nK-means 与 FMM 分类的交叉表：\n")
cross_table <- table(Kmeans = sld_final_ready_kmeans$Cluster, FMM = sld_final_ready_mclust$FMM_Cluster_K3)
print(cross_table)

# 计算一致性 Kappa 系数
# install.packages("irr")
library(irr)
kappa_res <- kappa2(data.frame(sld_final_ready_kmeans$Cluster, sld_final_ready_mclust$FMM_Cluster_K3))
cat("\nKappa 一致性系数：", round(kappa_res$value, 3), "\n")
if(kappa_res$value > 0.6) {
  cat("结论：K-means 和 FMM 两种算法分出的3个亚型具有高度一致性！\n")
}




# ==============================================================================
# 8. K-means 聚类分析
# ==============================================================================
# 加载必要的包
library(factoextra)
library(cluster)
library(dplyr)
library(ggplot2)
library(patchwork)

# 确认聚类输入数据（8列，已标准化，无NA）
data_for_kmeans <- cluster_data_final

# 确定最佳 K 值
set.seed(123)

# (1) 肘部法则 (Elbow Method)
p1 <- fviz_nbclust(cluster_data_final, kmeans, method = "wss", nstart = 25) +
  labs(title = "Elbow Method")

# (2) 轮廓系数 (Silhouette Method)
p2 <- fviz_nbclust(cluster_data_final, kmeans, method = "silhouette", nstart = 25) +
  labs(title = "Silhouette Method")

# (3) 间隙统计量 (Gap Statistic)
p3 <- fviz_nbclust(cluster_data_final, kmeans, nstart = 25, method = "gap_stat", nboot = 50) +
  labs(title = "Gap Statistic")

# 拼图展示：运行后请看控制台弹出的这三张图
p1 + p2 + p3

# 【关注】：看完图后，决定 K 值。
# 通常结合文献和临床意义，K=3 或 K=4 是最常见的。
# 根据三张图，最终决定分 3 类：


# 正式运行 K-means 聚类
k_best <- 3 

set.seed(123)
km_res <- kmeans(data_for_kmeans, centers = k_best, nstart = 25, iter.max = 100)

cat("各类别人数分布：\n")
print(table(km_res$cluster))

# 把聚类标签拼回原始主表,给主数据集增加一列 Cluster
sld_final_ready_kmeans <- sld_final_ready
sld_final_ready_kmeans$Cluster <- as.factor(km_res$cluster)

# 检查一下
table(sld_final_ready_kmeans$Cluster, useNA = "ifany")

# PCA 降维散点图
# 用PCA把8个变量降维到2维，看看这3类人是不是真的分开了
pca_plot <- fviz_cluster(km_res, data = data_for_kmeans,
                         geom = "point", ellipse.type = "convex", 
                         ggtheme = theme_minimal(),
                         palette = "Set1",
                         main = paste("K-means Clustering (K =", k_best, ")")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
print(pca_plot)

ggsave("02_09_Kmeans_PCA_Plot.png", plot = pca_plot, width = 8, height = 6, dpi = 300)

#----------- tsne降维
library(Rtsne)

# 运行 t-SNE 降维
# t-SNE 算法有随机性，必须设置种子保证每次跑出来的图一样
set.seed(123)

# 输入数据必须是没有 NA 且标准化后的 data_for_kmeans
tsne_res <- Rtsne(
  data_for_kmeans, 
  dims = 2,           # 降到2维
  perplexity = 30,    # 困惑度（通常设置在 5-50 之间，30 是一个经典默认值，适合几百到几千的样本量）
  verbose = TRUE,     # 打印运行进度
  check_duplicates = FALSE # 防止因为数据有重复报错
)


# 3. 整理画图数据
# 提取 t-SNE 坐标，并拼上 K-means 的聚类标签
kmeans_tsne_df <- data.frame(
  TSNE1 = tsne_res$Y[, 1],
  TSNE2 = tsne_res$Y[, 2],
  Cluster = as.factor(km_res$cluster)
)

# 绘制t-SNE散点图
p_kmeans_tsne <- ggplot(kmeans_tsne_df, aes(x = TSNE1, y = TSNE2, color = Cluster)) +
  geom_point(alpha = 0.6, size = 1.5) +
  # 添加 95% 置信椭圆（如果觉得椭圆不好看，可以换成 stat_chull(alpha = 0.1) 画凸包）
  stat_ellipse(level = 0.95, size = 1) +
  scale_color_brewer(palette = "Set1") + # 与之前保持一致的配色
  theme_minimal() +
  labs(
    title = paste("t-SNE Visualization of K-means Clustering (K =", k_best, ")"),
    x = "t-SNE Dimension 1",
    y = "t-SNE Dimension 2"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = "right",
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold")
  )

# 显示图片
print(p_kmeans_tsne)

# 保存图片
ggsave("02_09b_Kmeans_tSNE_Plot.png", plot = p_kmeans_tsne, width = 8, height = 6, dpi = 300)  

#----------- tsne降维

#----------- umap降维
# install.packages("umap")
library(umap)
set.seed(123)
k_umap_res <- umap(data_for_kmeans)
k_umap_df <- data.frame(UMAP1 = k_umap_res$layout[, 1], UMAP2 = k_umap_res$layout[, 2], Cluster = as.factor(km_res$cluster))

p_kmeans_umap <- ggplot(k_umap_df, aes(x = UMAP1, y = UMAP2, color = Cluster)) +
  geom_point(alpha = 0.5, size = 1) +
  stat_ellipse(level = 0.95) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "UMAP Visualization")


ggsave("02_09c_Kmeans_umap_Plot.png", plot = p_kmeans_umap, width = 8, height = 6, dpi = 300)  
#----------- umap降维

# 5. 查看各聚类真实的临床特征（找回丢失的物理单位）
# 注意：cluster_data_final 是标准化的，看不出真实病情。
# 我们用 raw_8_imputed（未标准化的插补数据）来算均值。
clinical_profile <- raw_8_imputed %>%
  mutate(Cluster = sld_final_ready_kmeans$Cluster) %>%
  group_by(Cluster) %>%
  summarise(
    n = n(),
    WHtR = mean(WHtR, na.rm = TRUE),
    SBP = mean(PEPMNK1R, na.rm = TRUE),
    MCV = mean(MVPSI, na.rm = TRUE),
    RDW = mean(RWPSI, na.rm = TRUE),
    ALP = mean(APPSI, na.rm = TRUE),
    BUN = mean(BUPSI, na.rm = TRUE),
    HbA1c = mean(GHP, na.rm = TRUE),
    FIB4 = mean(`FIB-4`, na.rm = TRUE)
  )

cat("\n各亚型的真实临床特征均值：\n")
print(clinical_profile)


# 查看各聚类在关键指标上的分布箱线图（看差异是否显著）
# 以 FIB-4（肝纤维化）为例，看看各组的差异
box_fib4 <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$`FIB-4`, fill = Cluster)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "FIB-4 across Clusters", x = "Cluster", y = "FIB-4")

# 以 WHtR（中心性肥胖）为例
box_whtr <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$WHtR, fill = Cluster)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "WHtR across Clusters", x = "Cluster", y = "WHtR")

box_fib4 + box_whtr


library(ggplot2)

# 1. FIB-4 的对数箱线图
p_fib4 <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$`FIB-4`, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_y_log10() +  # <--- 核心：转为对数坐标
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "FIB-4 across Clusters (Log Scale)", x = "Cluster", y = "FIB-4 (Log10 scale)")

# 2. WHtR 的对数箱线图
p_whtr <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$WHtR, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_y_log10() +  # <--- 核心
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "WHtR across Clusters (Log Scale)", x = "Cluster", y = "WHtR (Log10 scale)")

# 拼图展示
library(patchwork)
p_fib4 + p_whtr



# 1. 收缩压 (SBP) - 分布均匀，用常规坐标轴即可
p_sbp <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$PEPMNK1R, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "Systolic BP (SBP) across Clusters", x = "Cluster", y = "SBP (mmHg)") +
  theme(legend.position = "none")

# 2. 平均红细胞体积 (MCV) - 偏度小，用常规坐标轴
p_mcv <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$MVPSI, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "MCV across Clusters", x = "Cluster", y = "MCV (fL)") +
  theme(legend.position = "none")

# 3. 红细胞分布宽度 (RDW) - 偏度较大，用对数轴
p_rdw <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$RWPSI, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_y_log10() +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "RDW across Clusters (Log Scale)", x = "Cluster", y = "RDW (Log10)") +
  theme(legend.position = "none")

# 4. 碱性磷酸酶 (ALP) - 偏度较大，用对数轴
p_alp <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$APPSI, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_y_log10() +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "ALP across Clusters (Log Scale)", x = "Cluster", y = "ALP (U/L, Log10)") +
  theme(legend.position = "none")

# 5. 血尿素氮 (BUN) - 偏度较大，用对数轴
p_bun <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$BUPSI, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_y_log10() +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "BUN across Clusters (Log Scale)", x = "Cluster", y = "BUN (mmol/L, Log10)") +
  theme(legend.position = "none")

# 6. 糖化血红蛋白 (HbA1c) - 偏度较大，用对数轴
p_ghp <- ggplot(sld_final_ready_kmeans, aes(x = Cluster, y = raw_8_imputed$GHP, fill = Cluster)) +
  geom_boxplot(outlier.size = 1, outlier.alpha = 0.5) +
  scale_y_log10() +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "HbA1c across Clusters (Log Scale)", x = "Cluster", y = "HbA1c (%, Log10)") +
  theme(legend.position = "none")

# ==========================================
# 拼图展示 (2行3列)
# ==========================================
(p_sbp | p_mcv | p_rdw) / 
  (p_alp | p_bun | p_ghp)


dev.off()

# 平行坐标图 
# 把8个标准化特征和聚类标签合并
plot_3clu8fac <- data_for_kmeans %>%
  # 加上聚类标签和患者ID（用于画背景的细线）
  mutate(
    Cluster = sld_final_ready_kmeans$Cluster,
    ID = sld_final_ready_kmeans$SEQN
  ) %>%
  rename(
    ALP = APPSI,
    BUN = BUPSI,
    `FIB-4` = `FIB-4`,
    HbA1c = GHP,
    MCV = MVPSI,
    SBP = PEPMNK1R,
    RDW = RWPSI,
    WHtR = WHtR
  ) %>%
  
  # 宽数据转长数据，方便 ggplot 画折线
  pivot_longer(
    cols = -c(Cluster, ID),
    names_to = "Variable",
    values_to = "Value"
  )

# 计算每个聚类、每个指标的平均值（用于画粗线）
mean_data <- plot_3clu8fac %>%
  group_by(Cluster, Variable) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop")


# 绘制平行坐标图
p_parallel <- ggplot() +
# 第一层：画所有患者的细线（设置极低的透明度 alpha=0.05，避免杂乱）
#  geom_line(data = plot_3clu8fac, 
#            aes(x = Variable, y = Value, group = ID, color = Cluster), 
#            alpha = 0.05, size = 0.3) +
  
  # 第二层：画每个聚类的均值粗线（用粗线突出趋势）
  geom_line(data = mean_data, 
            aes(x = Variable, y = Mean_Value, group = Cluster, color = Cluster), 
            size = 1.5) +
  
  # 第三层：在均值线的交叉点上画个圆点，更清晰
  geom_point(data = mean_data, 
             aes(x = Variable, y = Mean_Value, color = Cluster), 
             size = 3) +
  
  # 设置颜色（Set1 是经典配色）
  scale_color_brewer(palette = "Set1") +
  
  # 主题美化
  theme_minimal() +
  theme(
    # X轴文字倾斜 45 度，防止重叠
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    # 调整图例位置
    legend.position = "right",
    plot.title = element_text(hjust = 0.5),
    # 去掉多余的网格线，让图更干净
    panel.grid.major.x = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = "Parallel Coordinates Plot of SLD Subtypes",
    x = "Variables (Standardized)",
    y = "Standardized Value (Z-score)"
  )
# 显示图片
print(p_parallel)

# 保存高分辨率图片
ggsave("02_10_Parallel_Coordinates_Plot.png", plot = p_parallel, width = 10, height = 6, dpi = 300)




# ==============================================================================
# 9. Cox 回归分析 (生存预后)
# ==============================================================================
# 将风险协变量合并进聚类结果集
# 从 sld_final (原始未标准化数据) 中提取年龄、性别、吸烟等协变量
sld_final_raw_covariates <- read_excel("D:/NHANES_SLD_CVD/data/xlsx/sld_final_discovery_cohort.xlsx") %>%
  select(SEQN, HSAGEIR, HSSEX, DMARETHN, DMPPIR, HAD1, HAE2, HAR1, MAPE1)

# 第一步：构建生存分析专属队列
# 提取有明确死亡状态和随访时间的人
sld_survival <- sld_final_ready_kmeans %>%
  left_join(sld_final_raw_covariates, by = "SEQN") %>% # 合并协变量
  filter(eligstat == 1,  # 有随访资格
         !is.na(mortstat),  # 死亡状态明确
         !is.na(permth_exm) # 随访月数明确
         )

# 检查一下还剩多少人（通常和 3700 差不多，最多少几十人）
cat("生存分析队列人数:", nrow(sld_survival), "\n")

# 根据 LMF 字典：001=心脏病，005=脑血管病
sld_survival <- sld_survival %>%
  mutate(
    # cvd_death: 1=因CVD死亡，0=存活或死于其他原因
    cvd_death = case_when(
      mortstat == 1 & ucod_leading %in% c(1, 5) ~ 1,
      TRUE ~ 0
    )
  )

print(table(sld_survival$cvd_death))

# 声明复杂抽样设计
# id(PSU), strata(分层), weights(MEC检查权重)
options(survey.lonely.psu = "adjust") # 防止单 PSU 层报错
sld_design <- svydesign(id = ~SDPPSU6, strata = ~SDPSTRA6, weights = ~WTPFEX6, nest = TRUE, data = sld_survival)

# 跑多模型加权 Cox 回归
sld_design$variables$Cluster <- relevel(factor(sld_design$variables$Cluster), ref = "3")

# 多模型拟合
# 1. 未调整模型 (Model 1: 粗模型)
model1 <- svycoxph(Surv(permth_exm, cvd_death) ~ Cluster, design = sld_design)
# 2. 基础调整模型 (Model 2: 调整年龄、性别、种族)
model2 <- svycoxph(Surv(permth_exm, cvd_death) ~ Cluster + HSAGEIR + HSSEX + DMARETHN, design = sld_design)
# 3. 完全调整模型 (Model 3: 加上代谢共病、生活方式)
# 注意：如果协变量（如吸烟HAR1、饮酒MAPE1）有缺失，会报错或剔除该行。
# 如果报错，请在 sld_survival 里先对这些协变量做 MICE 插补，或把缺失归为单独一类。
model3 <- svycoxph(Surv(permth_exm, cvd_death) ~ Cluster + HSAGEIR + HSSEX + DMARETHN + 
                     DMPPIR + # 社会经济 (PIR)
                     HAD1 + HAE2 +  # 糖尿病、高血压史
                     HAR1 +  # 吸烟状态
                     MAPE1,  # 饮酒状态
                   design = sld_design)

# 提取并整理结
# 使用 broom::tidy 提取 HR 值和置信区间果
final_COX_results <- bind_rows(
  tidy(model1, exponentiate = TRUE, conf.int = TRUE) %>% mutate(Model = "Model 1"),
  tidy(model2, exponentiate = TRUE, conf.int = TRUE) %>% mutate(Model = "Model 2"),
  tidy(model3, exponentiate = TRUE, conf.int = TRUE) %>% mutate(Model = "Model 3")
) %>%
  filter(grepl("Cluster", term)) %>%
  select(Model, term, estimate, conf.low, conf.high, p.value) %>%
  mutate(
    across(c(estimate, conf.low, conf.high), ~ round(.x, 3)),
    p.value = ifelse(p.value < 0.001, "<0.001", round(p.value, 3)),
    HR_CI = paste0(estimate, " (", conf.low, "-", conf.high, ")")
  )

cat("\n================ 加权 Cox 回归结果 (CVD死亡) ================\n")
print(final_COX_results)


# ==============================================================================
# 10. FMM 聚类验证 (敏感性分析)
# ==============================================================================
set.seed(123)
mod2_k3 <- Mclust(cluster_data_final, G = 3, modelNames = "VVV")
sld_final_ready_mclust <- sld_final_ready
sld_final_ready_mclust$FMM_Cluster_K3 <- as.factor(mod2_k3$classification)

# 降维可视化
drmod <- MclustDR(mod2_k3, lambda = 1)
dr_matrix <- as.matrix(mod2_k3$data) %*% drmod$basis
df_dr <- data.frame(DR1 = dr_matrix[, 1], DR2 = dr_matrix[, 2], Cluster = as.factor(mod2_k3$classification))

p_dr <- ggplot(df_dr, aes(x = DR1, y = DR2, color = Cluster)) +
  geom_point(alpha = 0.6, size = 1.5) +
  stat_ellipse(level = 0.95, size = 1) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "FMM Clustering (K=3) Dimension Reduction", x = "Dimension 1", y = "Dimension 2") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("02_11_FMM_DR_Plot.png", plot = p_dr, width = 8, height = 6, dpi = 300)

# Kappa 一致性检验
library(irr)
cross_table <- table(Kmeans = sld_final_ready_kmeans$Cluster, FMM = sld_final_ready_mclust$FMM_Cluster_K3)
print(cross_table)
kappa_res <- kappa2(data.frame(sld_final_ready_kmeans$Cluster, sld_final_ready_mclust$FMM_Cluster_K3))
cat("\nKappa 一致性系数：", round(kappa_res$value, 3), "\n")




# ============================================================
# 1. 计算加权 KM 生存数据
# ============================================================
# 注意：这里我们画的是 1 - 生存率（即累积发病率 / 累积死亡率），
# 因为临床上大家更关心“死亡风险随时间增加的曲线”，而不是“存活率下降”。
# 如果你想画生存率，把 1 - 去掉即可。

# 1. 计算 svykm
km_fit <- svykm(Surv(permth_exm, cvd_death) ~ Cluster, design = sld_design)

# 2. 安全提取法（逐个提取，防止某个类别报错）
km_list <- lapply(names(km_fit), function(name) {
  obj <- km_fit[[name]]
  # 只有当 time 和 surv 都存在且长度一致时才保留
  if (!is.null(obj$time) && !is.null(obj$surv) && length(obj$time) > 1) {
    data.frame(
      time = obj$time,
      surv = obj$surv,
      Cluster = name
    )
  }
})

km_df <- bind_rows(km_list)

# 查看一下提取出来的数据是否正常
head(km_df)

# 3. 绘图
p_km_weighted <- ggplot(km_df, aes(x = time/12, y = 1 - surv, color = Cluster)) +
  geom_step(size = 1.2) +
  scale_color_brewer(palette = "Set1") +
  scale_x_continuous(breaks = seq(0, 20, by = 4), limits = c(0, 20)) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_classic() +
  theme(
    legend.position = c(0.85, 0.2),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(
    title = "Weighted Cumulative Incidence of CVD Mortality",
    x = "Follow-up Time (Years)",
    y = "Cumulative Incidence of CVD Death",
    color = "SLD Subtype"
  )

# 保存
ggsave("02_12_Weighted_KM_Curve.png", plot = p_km_weighted, width = 8, height = 6, dpi = 300)
