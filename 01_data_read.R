# ==============================================================================
# NHANES_SLD_CVD 项目：环境初始化 + 数据读取 + 数据清洗 + 队列构建
# ==============================================================================

# ---------- 1. 设置工作目录 ----------
setwd("D:/NHANES_SLD_CVD")   # 所有相对路径都基于这个目录

# ---------- 2. 初始化 renv 并安装包 ----------
# renv 的作用：把本项目用到的包版本锁定在 renv.lock，
# 换电脑或重装时，可以完全复现包环境。
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}
library(renv)

# 如果项目还未初始化 renv，则进行初始化
if (!file.exists("renv.lock")) {
  renv::init()
}

# 确认renv生效，检查环境是否正常
renv::project()   # 应返回 "D:/NHANES_SLD_CVD"
.libPaths()       # 第一个路径应指向renv的项目库
renv::status()    # 查看项目库状态（有无缺失/不一致）


#renv::load("D:/NHANES_SLD_CVD")  # 如需手动切换项目环境时用
    


# 声明项目所需的所有 R 包
pkgs <- c(
  "haven",       # 读取 NHANES 的 XPT 文件
  "dplyr",       # 数据清洗与变换（筛选、分组、汇总、连接）
  "tidyr",       # 数据整理（长宽转换、缺失值整理）
  "purrr",       # 函数式编程（map 系列，批量迭代）
  "readr",       # 快速读写 CSV / TXT 等文本数据
  "ggplot2",     # 绘图（探索性分析与结果可视化）
  "survey",      # 复杂抽样分析（加权、分层、聚类抽样设计）
  "survival",    # 生存分析（Kaplan-Meier、Cox 回归）
  "mice",        # 多重插补（处理缺失数据）
  "cluster",     # 聚类方法（PAM、CLARA、层次聚类）
  "factoextra",  # 聚类与降维结果可视化（轮廓系数、PCA 图）
  "survminer",   # 生存分析可视化（ggsurvplot 等）
  "writexl",     # 导出 Excel
  "SAScii",      # 解析 SAS 文件
  "readxl",      # 读取 Excel
  "foreign"      # 兼容读取
)

# 安装缺失的包
new_pkgs <- pkgs[!(pkgs %in% rownames(installed.packages()))]
if (length(new_pkgs) > 0) {
  renv::install(new_pkgs)
}

# 加载包
library(haven)
library(readr)
library(writexl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(survey)
library(survival)
library(mice)
library(cluster)
library(factoextra)
library(survminer)
library(SAScii)
library(readxl)

# 把当前包版本写入 renv.lock，方便以后复现
renv::snapshot()


# ---------- 3. 辅助函数与数据读入 ----------
# 输出目录设定
out_dir <- "data/xlsx"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 导出函数：把数据框写成 xlsx，并打印行列数方便确认
save_xlsx <- function(df, name) {
  writexl::write_xlsx(df, file.path(out_dir, paste0(name, ".xlsx")))
  message("已导出: ", name, ".xlsx  (", nrow(df), " 行 × ", ncol(df), " 列)")
}

# 3.1 读入腹部超声数据
hguhs <- read_xpt("data/HGUHS.xpt")
save_xlsx(hguhs, "HGUHS")


# 3.2 读入死亡随访文件（LMF，定宽 .dat）
# 读 NHANES_III_MORT_2019_PUBLIC.dat（LMF）
# 这个 .dat 没有分隔符，需要用 read_fwf() 按固定列宽读取。
# fwf_cols() 里定义每个变量的起止列（闭区间）。
# na = c("", ".") 表示空字符串或 "." 视为缺失。
lmf <- read_fwf(
  file = "data/NHANES_III_MORT_2019_PUBLIC.dat",
  col_types = "iiiiiiii",
  fwf_cols(
    seqn         = c(1,6),
    eligstat     = c(15, 15),
    mortstat     = c(16, 16),
    ucod_leading = c(17, 19),
    diabetes     = c(20, 20),
    hyperten     = c(21, 21),
    permth_int   = c(43, 45),
    permth_exm   = c(46, 48)

  ),
  na = c("", ".")
)
save_xlsx(lmf, "NHANES_III_MORT_2019_PUBLIC")


# 3.3 读入 NHANES III 成人数据（adult.dat + adult.sas）
# SAScii 包可依据 SAS 脚本中的 input 语句解析出变量位置和宽度，
# 然后按固定列宽读取 .dat。
library(foreign)
  #renv::install("SAScii")
library(SAScii) #用来读取SAS文件的库
  
d_adult <- read.SAScii("data/adult.dat","data/adult.sas", zipped = F)
save_xlsx(d_adult, "ADULT")

# 快速检查数据结构
str(d_adult)      # 变量类型与维度
head(d_adult)     # 前几行
summary(d_adult)  # 各变量描述统计

# 查看 SAScii 解析出的变量表（变量名、宽度、是否字符、除数）
SAScii::parse.SAScii("data/adult.sas")


# 数据质量检查（防止读入错位）
# 1) SEQN 应唯一
any(duplicated(d_adult$SEQN))   # 应为 FALSE

# 2) 关键人口学变量分布
table(d_adult$HSSEX, useNA = "ifany")   # 性别
summary(d_adult$HSAGEIR)                # 年龄范围

# 3) 找出全为 NA 的列（可能读取出错，也可能是子样本变量）
all_na_cols <- names(d_adult)[colSums(is.na(d_adult)) == nrow(d_adult)]
length(all_na_cols)   # 若数量不多且集中在子样本变量上，属正常


# 3.4 读取 exam.dat（体格检查数据）
# 用SAScii解析exam.sas中的INPUT语句，得到变量名、宽度、类型
vars_exam <- SAScii::parse.SAScii("data/exam.sas")
str(vars_exam)      # 查看解析结果的结构：变量名、宽度、是否字符、除数
head(vars_exam)     # 查看前几个变量，确认与 exam.sas 的 INPUT 一致

# 按固定列宽读取 exam.dat
d_exam <- read.SAScii("data/exam.dat", "data/exam.sas", zipped = FALSE)

# 将读入的exam数据保存为 Excel（此时数据尚未清理缺失值代码）
save_xlsx(d_exam, "exam")

# 快速检查关键变量
summary(d_exam$SEQN)      # 受试者 ID
summary(d_exam$BMPBMI)    # BMI，注意是否有 8888 等缺失值代码
summary(d_exam$BMPWAIST)  # 腰围，注意是否有 8888 等缺失值代码
summary(d_exam$PEPMNK1R)  # 平均收缩压，注意是否有 888 等缺失值代码
table(d_exam$MAPE1, useNA = "ifany")  # 酒精问题：1=是，2=否，8/9 应转 NA


# 3.5 读取 lab.dat（实验室检测数据）
# 解析 lab.sas 中的 INPUT 语句
vars_lab <- SAScii::parse.SAScii("data/lab.sas")
str(vars_lab)       # 查看解析结果，应有356个变量
head(vars_lab)      # 前几个变量与 lab.sas 的 INPUT 一致

# 按固定列宽读取 lab.dat
d_lab <- read.SAScii("data/lab.dat", "data/lab.sas", zipped = FALSE)

# 快速检查关键实验室指标
summary(d_lab$ASPSI)   # AST，最大值888是缺失值代码
summary(d_lab$ATPSI)   # ALT
summary(d_lab$GGPSI)   # GGT
summary(d_lab$APPSI)   # ALP
summary(d_lab$SGP)     # 血糖
summary(d_lab$TCP)     # 总胆固醇
summary(d_lab$TGP)     # 甘油三酯
summary(d_lab$HDP)     # HDL
summary(d_lab$LCP)     # LDL

# 将读入的 lab 数据保存为 Excel（同样未清理缺失值代码）
save_xlsx(d_lab, "lab")


# ============================================================
# 4. 数据清洗 (按模块进行)
# ============================================================

# ---------- 4.1 超声数据清洗 ----------
str(hguhs)
head(hguhs)

# 确认 SEQN 是否唯一
any(duplicated(hguhs$SEQN))

# 查看超声核心变量，例如脂肪肝等级
table(hguhs$GUPHSPF, useNA = "ifany")  # 具体变量名以实际为准

hguhs_keep <- c("SEQN", "GUPHSQC", "GUPHSPF", "GUPHSPFR", "GUPCHSC")

hguhs_clean <- hguhs %>%
  # 1. 只保留需要的列
  select(all_of(hguhs_keep)) %>%
  
  # 2. 将超声评估状态与分级的 7, 8 统一转为 NA，暂不筛选样本
  mutate(across(where(is.numeric), ~ ifelse(.x %in% c(7, 8), NA, .x))) %>%
  
  # 3. 生成 SLD 分型变量与置信度评判
  mutate(
    # 四分类（保留原始分级）：1=正常, 2=轻度, 3=中度, 4=重度
    SLD_4cat = ifelse(GUPHSPF %in% c(1, 2, 3, 4), GUPHSPF, NA),
    
    # 二分类（官方 recode）：1=正常-轻度, 2=中度-重度
    SLD_2cat = ifelse(GUPHSPFR %in% c(1, 2), GUPHSPFR, NA),
    
    # 新二分类（是否存在脂肪肝）：
    # 0 = 不存在脂肪肝（正常）
    # 1 = 存在脂肪肝（轻度、中度、重度）
    SLD_binary = case_when(
      GUPHSPF == 1 ~ 0,                  
      GUPHSPF %in% c(2, 3, 4) ~ 1,       
      TRUE ~ NA_real_
    ),
    
    # 超声评估信心标志：1=高置信度（自信/绝对）, 0=低置信度（无/可疑）
    High_Confidence = case_when(
      GUPCHSC %in% c(3, 4) ~ 1,
      GUPCHSC %in% c(1, 2) ~ 0,
      TRUE ~ NA_real_
    )
  )


# 查看
head(hguhs_clean)
str(hguhs_clean)

# 检查分型分布
table(hguhs_clean$SLD_4cat, useNA = "ifany")
table(hguhs_clean$SLD_2cat, useNA = "ifany")
table(hguhs_clean$SLD_binary, useNA = "ifany")

# 检查样本量
nrow(hguhs_clean)   # 14797，其中 13856（GUPHSQC == 1 的人数）

# 单独筛选超声状态为 1（有图像且可判读）的记录
hguhs_valid <- hguhs_clean %>% filter(GUPHSQC == 1)

# 检查一下样本量是否符合官方文档（应为 13856）
nrow(hguhs_valid) 

# ---------- 4.2 问卷/人口学数据清洗 ----------
adult_keep <- c(
  # 标识
  "SEQN",
  # 人口学与社会经济
  "HSSEX", "HSAGEIR", "DMARETHN", "DMPPIR","HFA8R", "HFF4",

  # 吸烟
  "HAR1", "HAR3",
  
  # 疾病史
  "HAC1C", "HAC1D", "HAD1",
  "HAE2", "HAE7","HAF10",
  
  # 新增：肿瘤疾病史
  "HAC1N", # 皮肤癌
  "HAC1O"  # 其他癌症
  
)

# 提取列并生成 dult_clean
adult_clean <- d_adult %>% select(all_of(adult_keep))

# 缺失值编码转NA
adult_valid <- adult_clean %>%
  mutate(
    # 教育年限：合理范围是 0-17，大于 17 的都是缺失码（88, 99）
    HFA8R = ifelse(HFA8R > 17 | HFA8R < 0, NA, HFA8R),
    
    # 贫困收入比：合理范围是 0-11.889，大于 20 的肯定是缺失码（888888）
    DMPPIR = ifelse(DMPPIR > 20 | DMPPIR < 0, NA, DMPPIR)
  ) %>%
  mutate(across(
  # 排除主键和刚才已经单独处理过的3个变量
  -c(SEQN, HFA8R, HSAGEIR, DMPPIR), 
  ~ {
    # 将分类变量的各种长度的缺失码（7,8,9 及其重复）全部转 NA
    .x[.x %in% c(7, 8, 9, 
                 77, 88, 99, 
                 777, 888, 999, 
                 7777, 8888, 9999)] <- NA
    .x
  }
))

# 额外核对与处理
# HAR3 中原本的 blank (不适用) 在读入时通常已经是 NA，不用管。
# 确认 DMPPIR 的 888888 已变成 NA
# summary(adult_clean$DMPPIR) 
# 最大值应该在 11.889 左右

# HFA8R 的 0 (从未上学) 和真实的年限(如1-17) 应该被完美保留
table(adult_valid$HFA8R, useNA = "ifany")
table(adult_valid$HSAGEIR, useNA = "ifany")


# 查看结果
str(adult_valid)
dim(adult_valid)
summary(adult_valid)

# 检查 DMPPIR 里的最大值到底是什么
max(adult_valid$DMPPIR, na.rm = TRUE)

table(adult_valid$HSSEX, useNA = "ifany")
table(adult_valid$HFF4, useNA = "ifany")
table(adult_valid$HAR1, useNA = "ifany")
table(adult_valid$HAR3, useNA = "ifany")
table(adult_valid$HAC1C, useNA = "ifany")
table(adult_valid$HAC1D, useNA = "ifany")
table(adult_valid$HAD1, useNA = "ifany")
table(adult_valid$HAE2, useNA = "ifany")
table(adult_valid$HAE7, useNA = "ifany")
table(adult_valid$HAF10, useNA = "ifany")



# ---------- 4.3 体格检查数据清洗 ----------
exam_keep <- c(
  # 标识与设计（不处理）
  "SEQN", "SDPPSU6", "SDPSTRA6", "WTPFEX6",
  # 肥胖指标
  "BMPBMI", "BMPWAIST","BMPWHR", "BMPWT", "BMPHT",
  # 血压
  "PEPMNK1R", "PEPMNK5R",
  # 酒精
  "MAPE1", "MAPE2", "MAPE3S", "MAPE4", 
  # 吸烟与活动
  "MAPA1", "MYPA1",
  # 怀孕状态
  "MAPF12R" 
)

exam_clean <- d_exam %>% select(all_of(exam_keep))

# 缺失值编码转为 NA 
exam_clean <- exam_clean %>%
  mutate(
    # 1. 连续变量按合理生物学范围截断，超过最大值/下限的视为缺失码
    # BMI: 真实值最大 79.6，缺失码 8888
    BMPBMI = ifelse(BMPBMI > 100 | BMPBMI < 5, NA, BMPBMI),
    
    # 腰围: 真实值最大 174.1，缺失码 88888
    BMPWAIST = ifelse(BMPWAIST > 250 | BMPWAIST < 20, NA, BMPWAIST),
    
    # 收缩压: 真实值最大 244，缺失码 888
    PEPMNK1R = ifelse(PEPMNK1R > 300 | PEPMNK1R < 40, NA, PEPMNK1R),
    
    # 舒张压: 真实值最大 142，缺失码 888
    PEPMNK5R = ifelse(PEPMNK5R > 200 | PEPMNK5R < 1, NA, PEPMNK5R),
    
    # 腰臀比: 真实值最大 2.09，缺失码 8888
    BMPWHR = ifelse(BMPWHR > 2.5 | BMPWHR < 0, NA, BMPWHR),
    
    # 体重: 真实值最大 0241.8，缺失码 888888
    BMPWT = ifelse(BMPWT > 300 | BMPWT < 0, NA, BMPWT),
    
    # 身高: 真实值最大 206.5，缺失码 88888
    BMPHT = ifelse(BMPHT > 250 | BMPHT < 50, NA, BMPHT),
    
    
    # 饮酒天数: 真实值最大 365，缺失码 888, 999
    MAPE3S = ifelse(MAPE3S > 365 | MAPE3S < 1, NA, MAPE3S),
    
    # 饮酒日平均杯数: 真实值最大 90，缺失码 888, 999
    MAPE4 = ifelse(MAPE4 > 150 | MAPE4 < 1, NA, MAPE4),
    
    # 过去5天吸烟支数: 真实值最大 500，缺失码 888, 999
    MAPA1 = ifelse(MAPA1 > 600 | MAPA1 < 0, NA, MAPA1),
    
    # 2. 分类变量：精准替换对应的缺失值
    # 酒精：MAPE1和MAPE2只有1和2，缺失码为8, 9
    MAPE1 = ifelse(MAPE1 %in% c(8, 9), NA, MAPE1),
    MAPE2 = ifelse(MAPE2 %in% c(8, 9), NA, MAPE2),
    
    # 运动出汗：真实分类1-8，77为"低于一次"，88/99为缺失
    MYPA1 = ifelse(MYPA1 %in% c(88, 99), NA, MYPA1),
    
    # 处理 MAPF12R 的缺失值
    MAPF12R = ifelse(MAPF12R %in% c(8, 9), NA, MAPF12R)
  )

# 查看结果核对
str(exam_clean)
dim(exam_clean)
summary(exam_clean)

table(exam_clean$SDPPSU6, useNA = "ifany")
table(exam_clean$MAPE1, useNA = "ifany")
table(exam_clean$MAPE2, useNA = "ifany")
table(exam_clean$MAPE3S, useNA = "ifany")
table(exam_clean$MAPE4, useNA = "ifany")
table(exam_clean$MAPA1, useNA = "ifany")
table(exam_clean$MYPA1, useNA = "ifany")



# ---------- 4.4 实验室检测数据清洗 ----------
lab_keep <- c(
  # 标识与设计
  "SEQN", "SDPPHASE", "SDPPSU6", "SDPSTRA6", "WTPFEX6",
  
  # 血常规
  "WCPSI","LMP", "MOP", "GRP", "EOP", "BOP",
  "RCPSI", "HGPSI", "HTP", "MVPSI", "MCPSI", "MHPSI", "RWPSI",
  "PLPSI", "DWP", "PVPSI",
  
  # 肝功能
  "ASPSI", "ATPSI", "GGPSI", "APPSI", "LDPSI",
  "TBPSI", "AMPSI", "TPPSI", "GBPSI", 
  
  # 肾功能与电解质
  "BUPSI", "CEPSI", "UAPSI","NAPSI", "SKPSI", "CLPSI", "C3PSI",
  "SCPSI", "PSPSI", "ICPSI",
  
  # 糖代谢（加上原始单位的 G1P, I1P）
   "G1PSI",  "GHP", "I1PSI", "G1P", "I1P", 
  
  # 血脂（加上原始单位的 TGP）
  "TCPSI", "TGPSI", "HDPSI", "LCPSI", "AAPSI", "ABPSI", "LPPSI","TGP",
  
  # 炎症/铁代谢/凝血
  "CRP", 
  
  # 病毒性肝炎排除（不进入聚类）
  "HBP", "SSP", "SAP", "HCP", "AHP", "DHP"
)

# 标识、设计变量和权重不参与缺失码替换
id_vars <- c("SEQN", "SDPPHASE", "SDPPSU6", "SDPSTRA6", "WTPFEX6")

# 取子集
lab_clean <- d_lab %>% select(all_of(lab_keep))

# 如果空白读入为字符 ""，先转为NA并转numeric；已为numeric的列不变
lab_clean <- lab_clean %>%
  mutate(across(-all_of(id_vars), ~ {
    if (is.character(.x)) {
      x <- trimws(.x)
      x[x == ""] <- NA_character_
      suppressWarnings(as.numeric(x))
    } else {
      .x
    }
  }))

# 按变量指定“8-fill = 适用但空白”的缺失码
# 注意：这里只列 8-fill；Blank 读入后已为 NA，不再重复处理
fill_codes <- list(
  # 血常规
  WCPSI    = 88888,
  LMP      = 88888, MOP = 8888, GRP = 88888,
  EOP      = 88, BOP = 88,
  RCPSI    = 8888, HGPSI = 88888, HTP = 88888,
  MVPSI    = 88888, MCPSI = 88888, MHPSI = 88888, RWPSI = 888888,
  PLPSI    = 88888, DWP = 88888, PVPSI = 88888,
  
  # 肝功能
  ASPSI    = 888, ATPSI = 888, GGPSI = 8888, APPSI = 8888, LDPSI = 8888,
  TBPSI    = 888888, AMPSI = 888, TPPSI = 888, GBPSI = 888,
  
  # 肾功能与电解质
  BUPSI    = 88888, CEPSI = 888888, UAPSI = 88888,
  NAPSI    = 88888, SKPSI = 8888, CLPSI = 88888, C3PSI = 88,
  SCPSI    = 88888, PSPSI = 88888, ICPSI = 8888,
  
  # 糖代谢
  G1PSI    = 888888, GHP = 8888, 
  I1PSI    = 8888888, # 注意：胰岛素 SI 是 7 个 8
  G1P      = 88888,  # 原始血浆葡萄糖的 8-fill 是 5 个 8
  I1P      = 888888, # 原始胰岛素的 8-fill 是 6 个 8
  
  # 血脂
  TCPSI    = 88888, TGPSI = 88888, HDPSI = 8888, LCPSI = 8888,
  AAPSI    = 8888, ABPSI = 8888, LPPSI = 8888,
  TGP      = 8888,   # 原始甘油三酯的 8-fill 是 4 个 8
  
  # 炎症与肝炎
  CRP      = 88888,
  HBP      = 8, SSP = 88, SAP = 8, HCP = 8, AHP = 8, DHP = 8
)

# 逐个变量精确替换：只把该变量对应的 8-fill 转为 NA
for (v in names(fill_codes)) {
  if (v %in% names(lab_clean)) {
    lab_clean[[v]][lab_clean[[v]] %in% fill_codes[[v]]] <- NA
  }
}

# 肌酐标准化：将Jaffe法校正为现代酶法标准 (单位：umol/L)
lab_clean <- lab_clean %>%
  mutate(
    CEPSI_std = 0.960 * CEPSI - 16.2656,
    # 极少数极低值套入公式可能出现负数，这在生理上是不可能的，转置为 NA
    CEPSI_std = ifelse(CEPSI_std < 0, NA, CEPSI_std)
  )

# 查看校正前后的对比，检查是否合理
summary(lab_clean$CEPSI)
summary(lab_clean$CEPSI_std)

# 检查
str(lab_clean)
dim(lab_clean)
summary(lab_clean[1:10])

# 检查是否还有残留的 8-fill
for (v in names(fill_codes)) {
  if (v %in% names(lab_clean)) {
    n_left <- sum(lab_clean[[v]] %in% fill_codes[[v]], na.rm = TRUE)
    if (n_left > 0) message(v, " 仍有 ", n_left, " 个填充码未转 NA")
  }
}


# ---------- 4.5 计算 6 个衍生指标 ----------
# 需要将exam、lab 和 adult的年龄先合并一下计算
temp_for_derived <- exam_clean %>%
  select(SEQN, BMPWAIST, BMPHT) %>%
  left_join(lab_clean %>% select(SEQN, ASPSI, ATPSI, PLPSI, GRP, LMP, 
                                 G1PSI, I1PSI, TGPSI,  # 保留进入特征池的
                                 G1P, I1P, TGP),       # 借用算衍生指标的
            by = "SEQN") %>%
  left_join(adult_valid %>% select(SEQN, HSAGEIR), by = "SEQN") %>%
  mutate(
    # 1. 腰高比 (WHtR)
    WHtR = BMPWAIST / BMPHT,
    
    # 2. AST/ALT 比值 (转氨酶比值，单位相同，直接用 SI 即可)
    `AST/ALT` = ASPSI / ATPSI,
    
    # 3. NLR (中性粒/淋巴比值)
    NLR = GRP / LMP,
    
    # 4. FIB-4 指数-肝纤维化指数
    `FIB-4` = (HSAGEIR * ASPSI) / (PLPSI * sqrt(ATPSI)),
    
    # 5. HOMA-IR （胰岛素抵抗）
    # 此时 G1P 是 mg/dL, I1P 是 uU/mL
    HOMA_IR = (G1P * I1P) / 405,
    
    # 6. TyG 指数 （甘油三酯-葡萄糖指数）
    # 此时 TGP 是 mg/dL, G1P 是 mg/dL
    TyG = log((TGP * G1P) / 2)
  ) %>%
  select(SEQN, WHtR, `AST/ALT`, NLR, `FIB-4`, HOMA_IR, TyG)

# 将衍生指标拼回 exam_clean 中
exam_clean <- exam_clean %>% left_join(temp_for_derived, by = "SEQN")

# 在最终合并（merged_hguhs_valid）之前，把借用的原始变量删掉
# lab_clean <- lab_clean %>% select(-G1P, -I1P, -TGP)

# ---------- 4.6 死亡数据整理 ----------
lmf_clean <- lmf
names(lmf_clean)[1] <- "SEQN"

str(lmf_clean)
dim(lmf_clean)
summary(lmf_clean)

table(lmf_clean$eligstat, useNA = "ifany")
table(lmf_clean$mortstat, useNA = "ifany")
table(lmf_clean$ucod_leading, useNA = "ifany")
table(lmf_clean$diabetes, useNA = "ifany")
table(lmf_clean$hyperten, useNA = "ifany")
summary(lmf_clean$permth_int)
summary(lmf_clean$permth_exm)

# ============================================================
# 5. 数据合并与发现队列纳排
# ============================================================
# 检查 SEQN 唯一性 (略过重复检查代码)
library(dplyr)
library(purrr)

tbls <- list(
  hguhs = hguhs_clean,
  adult = adult_valid,
  exam  = exam_clean,
  lab   = lab_clean,
  lmf   = lmf_clean
)

check_unique <- function(df, name) {
  n <- sum(duplicated(df$SEQN))
  if (n > 0) warning(name, " 有 ", n, " 个重复 SEQN")
  message(name, ": ", nrow(df), " 行，重复 SEQN = ", n)
  invisible(n)
}

walk2(tbls, names(tbls), check_unique)

# 5.1 处理exam和lab重复的设计/权重列
# 核对exam与lab中相同SEQN的SDPPSU6、SDPSTRA6、WTPFEX6是否一致
common_design <- c("SDPPSU6", "SDPSTRA6", "WTPFEX6")

chk_design <- exam_clean %>%
  select(SEQN, all_of(common_design)) %>%
  inner_join(
    lab_clean %>% select(SEQN, all_of(common_design)),
    by = "SEQN",
    suffix = c("_exam", "_lab")
  )

sum(chk_design$SDPPSU6_exam != chk_design$SDPPSU6_lab, na.rm = TRUE)
sum(chk_design$SDPSTRA6_exam != chk_design$SDPSTRA6_lab, na.rm = TRUE)
sum(chk_design$WTPFEX6_exam != chk_design$WTPFEX6_lab, na.rm = TRUE)

# 从lab_clean剔除重复的设计/权重变量，避免合并后出现 .x / .y 后缀
lab_for_join <- lab_clean %>% select(-SDPPSU6, -SDPSTRA6, -WTPFEX6)

# 5.2 左连接合并全量队列
# 使用hguhs_valid作为基础表进行左连接，保留超声可判读的样本
# 具有腹部超声记录的样本量从14797筛选之后变为13856（GUPHSQC == 1 的人数）
merged_hguhs_valid <- hguhs_valid %>%
  left_join(adult_valid, by = "SEQN") %>%
  left_join(exam_clean, by = "SEQN") %>%
  left_join(lab_for_join, by = "SEQN") %>%
  left_join(lmf_clean, by = "SEQN")

# 核对合并结果
nrow(merged_hguhs_valid)          # 刚好是13856行
sum(duplicated(merged_hguhs_valid$SEQN)) # 还是 0

# 查看是否有意外的 .x / .y 列
names(merged_hguhs_valid)

# 检查关键变量的缺失情况（看看各个表到底匹配上了多少人）
merged_hguhs_valid %>%
  summarise(
    n = n(),
    n_SLD = sum(!is.na(SLD_binary)),
    n_adult = sum(!is.na(HSSEX)),
    n_exam = sum(!is.na(BMPBMI)),
    n_lab = sum(!is.na(ASPSI)),
    n_lmf = sum(!is.na(mortstat))
  )

# 导出保存
save_xlsx(merged_hguhs_valid, "merged_hguhs_valid")


# 5.4 脂肪肝的患病率以及和死亡的关系
# 脂肪肝的分布
table(merged_hguhs_valid$SLD_binary, useNA = "ifany")
prop.table(table(merged_hguhs_valid$SLD_binary))

# 粗略看看有脂肪肝和没脂肪肝的人，死亡率有没有差异（不控制协变量）
table(merged_hguhs_valid$SLD_binary, merged_hguhs_valid$mortstat, useNA = "ifany")


# 5.5 看看不同脂肪肝分组（0=无，1=有）的基线特征
merged_hguhs_valid %>%
  group_by(SLD_binary) %>%
  summarise(
    n = n(),
    Age_Mean_SD = paste0(round(mean(HSAGEIR, na.rm = TRUE), 1), " ± ", round(sd(HSAGEIR, na.rm = TRUE), 1)),
    BMI_Mean_SD = paste0(round(mean(BMPBMI, na.rm = TRUE), 1), " ± ", round(sd(BMPBMI, na.rm = TRUE), 1)),
    Male_Pct = paste0(round(mean(HSSEX == 1, na.rm = TRUE) * 100, 1), "%"), # 1是男，2是女
    Death_Pct = paste0(round(mean(mortstat == 1, na.rm = TRUE) * 100, 1), "%")
  )


# ============================================================
# 6. 逐层排除，提取最终SLD发现队列
# ============================================================
# 初始化数据（使用合并后的全量有效超声人群）
sld_final <- merged_hguhs_valid
message("初始有效超声人群: ", nrow(sld_final), " 人")  #13856

# 1）排除极度消瘦（保留 BMI >= 18 或 BMI 缺失者）
sld_final <- sld_final %>%
  filter(is.na(BMPBMI) | BMPBMI >= 18)
message("1. 排除极度消瘦(BMI < 18)后: ", nrow(sld_final), " 人")  #13688

# 2）排除孕妇（保留未怀孕=2或不适用/缺失=NA）
sld_final <- sld_final %>%
  filter(is.na(MAPF12R) | MAPF12R == 2)
message("2. 排除孕妇后: ", nrow(sld_final), " 人")  #13423

# 3）排除肿瘤患者（保留无皮肤癌=2/NA，且无其他癌症=2/NA）
sld_final <- sld_final %>%
  filter(
    is.na(HAC1N) | HAC1N == 2, 
    is.na(HAC1O) | HAC1O == 2
  )
message("3. 排除肿瘤后: ", nrow(sld_final), " 人")  #12721

# 4）排除病毒性肝炎（严格模式：必须明确有 HBsAg 和 anti-HCV 阴性结果）
sld_final <- sld_final %>%
  filter(HBP == 2, HCP == 2)
message("4. 排除病毒性肝炎后: ", nrow(sld_final), " 人")  #10871

# 5）排除基线心血管疾病（保留无心衰、无中风、无心梗或数据缺失者）
sld_final <- sld_final %>%
  filter(
    is.na(HAC1C) | HAC1C != 1,   # 排除充血性心力衰竭
    is.na(HAC1D) | HAC1D != 1,   # 排除中风
    is.na(HAF10) | HAF10 != 1    # 排除心脏病发作
  )
message("5. 排除基线 CVD 后（提纯后总人群）: ", nrow(sld_final), " 人")  #10317

# 6）最后，从提纯的人群中提取 SLD（脂肪肝）患者
sld_final <- sld_final %>% 
  filter(SLD_binary == 1)
message("6. 最终纳入的 SLD 患者（发现队列）: ", nrow(sld_final), " 人")  #3700

names(sld_final)
save_xlsx(sld_final, "sld_final_discovery_cohort")

# ============================================================
# 6. 导出后续分析专用数据集 (特征池 / 协变量 / 结局)
# ============================================================

# 6.1 定义纳入的候选变量
candidate_vars <- c(
  # 【新增】人口学核心变量 (无NA，直接进池子)
  "HSAGEIR", "HSSEX",
  
  # 体测与血压
  "BMPBMI", "BMPWAIST", "BMPWHR", "BMPWT", "BMPHT",
  "PEPMNK1R", "PEPMNK5R",
  # 血常规
  "WCPSI", "LMP", "MOP", "GRP", "EOP", "BOP",
  "RCPSI", "HGPSI", "HTP", "MVPSI", "MCPSI", "MHPSI", "RWPSI",
  "PLPSI", "DWP", "PVPSI",
  # 肝功能
  "ASPSI", "ATPSI", "GGPSI", "APPSI", "LDPSI",
  "TBPSI", "AMPSI", "TPPSI", "GBPSI",
  # 肾功能与电解质
  "BUPSI", "CEPSI", "UAPSI", "NAPSI", "SKPSI", "CLPSI", 
  "C3PSI", "SCPSI", "PSPSI", "ICPSI",
  # 糖代谢与血脂
  "G1PSI", "GHP", "I1PSI", "TCPSI", "TGPSI", "HDPSI", "LCPSI",
  "AAPSI", "ABPSI", "LPPSI",
  # 炎症
  "CRP",
  # 【保留的衍生指标，剔除 NLR, WHtR, AST/ALT】
  "FIB-4", "HOMA_IR", "TyG" 
)

# 6.2 定义核心标识、生存权重与结局变量
core_vars <- c(
  "SEQN",           # 主键
  "SLD_binary",     # 结局标签
  "SDPPSU6",        # 抽样设计PSU
  "SDPSTRA6",       # 抽样设计Strata
  "WTPFEX6",        # MEC权重（复杂抽样分析用）
  "eligstat",       # 随访资格
  "mortstat",       # 生存结局
  "permth_exm",     # 随访时间
  "ucod_leading"    # 死因编码（区分CVD死亡用）
)

# 6.3 定义用于后续风险分析 (Cox回归) 的基线协变量
risk_covariates <- c(
  "SEQN", 
  # 人口学与社会经济
  "HSAGEIR", "HSSEX", "DMARETHN", "DMPPIR", "HFA8R", 
  # 生活方式
  "HAR1", "MAPE1", 
  # 核心共病
  "HAD1", "HAE2"
)


# 6.4 组装各个模块的数据框
# A. 聚类特征数据框(供给 LASSO及K-means)
# 注意：R语言中带有特殊字符（如 - 和 /）的列名，需要加反引号 ` 
sld_features <- sld_final %>% 
  select(all_of(core_vars), all_of(candidate_vars))

# 检查提取结果
dim(sld_features)  # 3700   67
names(sld_features)

# 保存这个特征池备用
save_xlsx(sld_features, "58_9_sld_features_for_clustering")

# B. 风险分析协变量数据框 (供给 svycoxph 调整混杂)
sld_risk_covariates <- sld_final %>% 
  select(all_of(risk_covariates))

# 6.5 保存最终结果
save_xlsx(sld_final, "sld_final_discovery_cohort")
save_xlsx(sld_features, "58_9_sld_features_for_clustering")
save_xlsx(sld_risk_covariates, "sld_risk_covariates")

message("数据处理完成，当前特征池已加入年龄性别，剔除 NLR/WHtR/AST_ALT。")
