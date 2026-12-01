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


