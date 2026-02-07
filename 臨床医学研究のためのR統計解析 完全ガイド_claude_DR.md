# 臨床医学研究のためのR統計解析 完全ガイド

**臨床研究者がRを使って論文レベルの統計解析・グラフ作成を行うために必要な知識を、初学者から上級者まで網羅的にまとめた実践ガイドである。** 観察研究（コホート研究・症例対照研究・横断研究）とシステマティックレビュー・メタアナリシスを中心に、記述統計から傾向スコア、生存時間解析、混合効果モデルまで、医学論文で頻用される手法をすべてカバーする。各トピックには実際に動作するRコード、推奨パッケージ、論文での報告方法、よくある間違いを記載した。

---

## 1. R入門：インストールからデータハンドリングまで

### 1.1 RとRStudioのインストール

Rは [CRAN](https://cran.r-project.org/) から、RStudioは [Posit社公式サイト](https://posit.co/download/rstudio-desktop/) からダウンロードする。**必ずR本体を先にインストールし、その後RStudioをインストールする。** RStudioはRの統合開発環境（IDE）であり、コードの記述・実行・可視化を一画面で行える。

```r
# Rバージョンの確認
R.version.string
# "R version 4.4.x (2024-xx-xx)" 等が表示される
```

### 1.2 基本操作とデータ構造

Rにおける臨床データの基本的なデータ構造は以下の通りである。

```r
# ベクトル（同一型の要素の集合）
age <- c(65, 72, 58, 81, 69)
sex <- factor(c("Male", "Female", "Male", "Female", "Male"))

# データフレーム（臨床データの基本形）
patients <- data.frame(
  patient_id = 1:5,
  age        = c(65, 72, 58, 81, 69),
  sex        = factor(c("M", "F", "M", "F", "M")),
  sbp        = c(142, 158, 135, 167, 148),
  diabetes   = factor(c("Yes", "No", "No", "Yes", "No")),
  egfr       = c(68.2, 45.1, 82.5, 33.8, 71.0)
)

# データの確認
str(patients)      # 構造の確認
head(patients)     # 先頭行の表示
summary(patients)  # 要約統計量
dim(patients)      # 行数・列数
```

**重要：** `factor`型は臨床データのカテゴリ変数（性別、疾患有無、重症度など）に必須の型である。回帰分析で適切にダミー変数化されるには、factor型への変換が不可欠。

### 1.3 tidyverseによるデータハンドリング

**tidyverse** はデータ操作の標準パッケージ群であり、臨床データの前処理に不可欠である。

```r
install.packages("tidyverse")
library(tidyverse)

# CSVファイルの読み込み
clinical_data <- read_csv("clinical_data.csv")

# Excelファイル
library(readxl)
clinical_data <- read_excel("clinical_data.xlsx", sheet = 1)

# SPSSファイル（.sav）/ SASファイル（.sas7bdat）
library(haven)
data_spss <- read_sav("data.sav")
data_sas  <- read_sas("data.sas7bdat")
```

**dplyrの主要関数（臨床データ操作の基本）：**

```r
# パイプ演算子を使ったデータ操作
clinical_data %>%
  filter(age >= 65, diabetes == "Yes") %>%         # 行の抽出
  select(patient_id, age, sex, sbp, egfr) %>%      # 列の選択
  mutate(
    egfr_category = case_when(                      # 新変数の作成
      egfr >= 90 ~ "正常",
      egfr >= 60 ~ "軽度低下",
      egfr >= 30 ~ "中等度低下",
      TRUE       ~ "高度低下"
    ),
    sbp_centered = sbp - mean(sbp, na.rm = TRUE)   # 中心化
  ) %>%
  group_by(sex) %>%                                 # グループ化
  summarise(
    n = n(),
    age_mean = mean(age, na.rm = TRUE),
    age_sd   = sd(age, na.rm = TRUE),
    sbp_median = median(sbp, na.rm = TRUE),
    sbp_iqr    = IQR(sbp, na.rm = TRUE)
  )

# tidyrによるデータ形状の変換（縦横変換）
# Wide → Long（反復測定データ等で必要）
long_data <- clinical_data %>%
  pivot_longer(
    cols = starts_with("visit_"),
    names_to = "visit",
    values_to = "measurement"
  )

# Long → Wide
wide_data <- long_data %>%
  pivot_wider(
    names_from = visit,
    values_from = measurement
  )
```

### 1.4 パッケージ管理

```r
# 基本的なインストールと読み込み
install.packages("survival")
library(survival)

# 複数パッケージの一括管理（pacman）
install.packages("pacman")
pacman::p_load(tidyverse, survival, survminer, tableone, gtsummary, mice)

# プロジェクト単位の依存関係管理（renv）
# install.packages("renv")
renv::init()       # プロジェクト初期化
renv::snapshot()   # 現在のパッケージ状態を記録
renv::restore()    # 記録した状態に復元
```

**よくある間違い：** `library()`と`require()`の混同。スクリプトでは`library()`を使用する（パッケージが存在しない場合エラーで停止するため安全）。`setwd()`でのパス指定はhereパッケージに置き換えること（`here::here("data", "clinical_data.csv")`）。

---

## 2. 観察研究の基本統計

### 2.1 記述統計とTable 1の作成

臨床論文で最も重要な表である **Table 1（ベースライン特性表）** の作成方法を示す。

```r
# サンプルデータの作成
set.seed(2024)
n <- 300
clinical_data <- data.frame(
  patient_id = 1:n,
  group = factor(rep(c("治療群", "対照群"), each = 150)),
  age = c(rnorm(150, 65, 10), rnorm(150, 64, 10)),
  sex = factor(sample(c("男性", "女性"), n, replace = TRUE, prob = c(0.55, 0.45))),
  bmi = c(rnorm(150, 28, 4), rnorm(150, 28.2, 4)),
  sbp = c(rnorm(150, 155, 15), rnorm(150, 154, 15)),
  diabetes = factor(sample(c("あり", "なし"), n, replace = TRUE, prob = c(0.3, 0.7))),
  smoking = factor(sample(c("非喫煙", "過去喫煙", "現在喫煙"), n, replace = TRUE)),
  outcome = c(
    sample(0:1, 150, replace = TRUE, prob = c(0.75, 0.25)),
    sample(0:1, 150, replace = TRUE, prob = c(0.65, 0.35)))
)

# --- tableoneパッケージ ---
library(tableone)
vars <- c("age", "sex", "bmi", "sbp", "diabetes", "smoking")
catVars <- c("sex", "diabetes", "smoking")
tab1 <- CreateTableOne(
  vars = vars, strata = "group",
  data = clinical_data, factorVars = catVars
)
print(tab1, smd = TRUE, nonnormal = "bmi",
      exact = "diabetes", quote = FALSE, noSpaces = TRUE)
# CSV出力
write.csv(print(tab1, smd = TRUE, printToggle = FALSE), "Table1.csv")

# --- gtsummaryパッケージ（より洗練された出力）---
library(gtsummary)
tbl1 <- clinical_data %>%
  select(group, age, sex, bmi, sbp, diabetes, smoking) %>%
  tbl_summary(
    by = group,
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = all_continuous() ~ 1,
    label = list(age ~ "年齢（歳）", sex ~ "性別", bmi ~ "BMI (kg/m²)",
                 sbp ~ "収縮期血圧 (mmHg)", diabetes ~ "糖尿病",
                 smoking ~ "喫煙歴"),
    missing_text = "欠測"
  ) %>%
  add_overall() %>%
  add_p(test = list(
    all_continuous() ~ "t.test",
    all_categorical() ~ "chisq.test"
  )) %>%
  bold_labels() %>%
  italicize_levels()

# Word出力
tbl1 %>% as_gt() %>% gt::gtsave("Table1.docx")
```

### 2.2 検定の選択と実行

**検定選択の指針：**

|状況|正規分布の場合|非正規分布の場合|
|---|---|---|
|2群比較（対応なし）連続変数|Welch's t検定|Mann-Whitney U検定|
|2群比較（対応あり）連続変数|対応のあるt検定|Wilcoxon符号順位検定|
|3群以上の比較 連続変数|一元配置ANOVA|Kruskal-Wallis検定|
|2×2カテゴリ変数|カイ二乗検定|Fisherの正確検定|
|r×cカテゴリ変数|カイ二乗検定|Fisherの正確検定|

```r
# 正規性の検定
shapiro.test(clinical_data$age[clinical_data$group == "治療群"])

# --- 独立2群の比較 ---
# Welch's t検定（デフォルト、等分散を仮定しない）
t.test(sbp ~ group, data = clinical_data)

# Mann-Whitney U検定（Wilcoxon順位和検定）
wilcox.test(sbp ~ group, data = clinical_data, conf.int = TRUE)

# --- 対応のある比較 ---
# 対応のあるt検定
# t.test(pre, post, paired = TRUE)

# --- 3群以上の比較 ---
# 一元配置ANOVA + Tukey HSD
anova_result <- aov(sbp ~ smoking, data = clinical_data)
summary(anova_result)
TukeyHSD(anova_result)

# Kruskal-Wallis検定 + Dunn検定（事後比較）
kruskal.test(sbp ~ smoking, data = clinical_data)
library(dunn.test)
dunn.test(clinical_data$sbp, clinical_data$smoking, method = "bonferroni")

# --- カテゴリ変数の検定 ---
tab <- table(clinical_data$group, clinical_data$diabetes)
chisq.test(tab)     # 期待度数が全て5以上の場合
fisher.test(tab)    # 期待度数が5未満のセルがある場合
```

### 2.3 効果量の計算

**p値だけでなく効果量と信頼区間を必ず報告する。** これはSTROBE声明でも推奨されている。

```r
library(effectsize)

# Cohen's d（連続変数の2群差）
cohens_d(sbp ~ group, data = clinical_data)
# |d| < 0.2: 小, 0.2-0.8: 中, > 0.8: 大

# Hedges' g（小標本補正版）
hedges_g(sbp ~ group, data = clinical_data)

# Cramér's V（カテゴリ変数の関連の強さ）
cramers_v(tab)

# η²（ANOVA の効果量）
eta_squared(anova_result, partial = FALSE)
```

### 2.4 多重比較の補正

```r
# p値の補正
p_vals <- c(0.003, 0.012, 0.041, 0.067, 0.15)

data.frame(
  raw_p       = p_vals,
  bonferroni  = p.adjust(p_vals, method = "bonferroni"),  # 最も保守的
  holm        = p.adjust(p_vals, method = "holm"),         # Bonferroniより検出力が高い
  BH_FDR      = p.adjust(p_vals, method = "BH")           # False Discovery Rate制御
)
```

**論文での報告例：** 「治療群の収縮期血圧は対照群と比較して有意に低かった（平均差 -12.3 mmHg; 95% CI: -16.1 to -8.5; p < 0.001; Cohen's d = 0.85）。」

**よくある間違い：**

1. 小標本（n < 30/群）で正規性を確認せずパラメトリック検定を使用
2. p値のみ報告し効果量と信頼区間を記載しない
3. 多重比較を行いながら補正しない
4. カイ二乗検定の期待度数が5未満のセルがあるのにFisher検定を使わない

---

## 3. 回帰分析：単回帰からポアソン回帰まで

### 3.1 単回帰・重回帰分析

```r
# 単回帰分析
slr <- lm(sbp ~ age, data = clinical_data)
summary(slr)
confint(slr)  # 95%信頼区間

# 重回帰分析
mlr <- lm(sbp ~ age + sex + bmi + diabetes + smoking, data = clinical_data)
summary(mlr)
confint(mlr)

# 多重共線性の確認（VIF）
library(car)
vif(mlr)  # VIF > 5は要注意、> 10は深刻

# 包括的なモデル診断
library(performance)
check_model(mlr)       # 残差プロット、正規性、等分散性等
check_collinearity(mlr)
model_performance(mlr)
```

### 3.2 ロジスティック回帰分析

臨床研究で最も頻用される回帰モデルの一つ。**オッズ比（OR）とその95%信頼区間** を算出する。

```r
# ロジスティック回帰
logit <- glm(outcome ~ age + sex + bmi + sbp + diabetes + smoking,
             data = clinical_data, family = binomial)
summary(logit)

# オッズ比と95%信頼区間
exp(cbind(OR = coef(logit), confint(logit)))

# broom パッケージで整形出力
library(broom)
tidy(logit, conf.int = TRUE, exponentiate = TRUE)

# gtsummary で論文用テーブル作成
library(gtsummary)
logit %>%
  tbl_regression(exponentiate = TRUE) %>%
  bold_p() %>%
  add_global_p()

# モデルの判別能（AUC/ROC曲線）
library(pROC)
roc_obj <- roc(clinical_data$outcome, predict(logit, type = "response"))
auc(roc_obj)
ci.auc(roc_obj)
ggroc(roc_obj) +
  annotate("text", x = 0.3, y = 0.3,
           label = paste0("AUC = ", round(auc(roc_obj), 3))) +
  theme_bw()

# Hosmer-Lemeshow適合度検定
library(ResourceSelection)
hoslem.test(logit$y, fitted(logit), g = 10)
# p > 0.05 はモデルの適合が良好であることを示唆
```

### 3.3 ポアソン回帰（発生率の解析）

```r
# イベント発生回数のデータ（人時間をオフセットに）
pois <- glm(event_count ~ age + diabetes + bmi + offset(log(follow_up_years)),
            data = clinical_data, family = poisson)
summary(pois)

# 発生率比（IRR）
exp(cbind(IRR = coef(pois), confint(pois)))

# 過分散の確認
deviance(pois) / pois$df.residual  # ≈1 であるべき
performance::check_overdispersion(pois)

# 過分散がある場合 → 負の二項回帰
library(MASS)
nb <- glm.nb(event_count ~ age + diabetes + bmi + offset(log(follow_up_years)),
             data = clinical_data)
AIC(pois, nb)  # AICが小さいほうが良い
```

### 3.4 DAGに基づく変数選択

**回帰モデルに含める変数は、データドリブンなステップワイズ法ではなく、DAG（有向非巡回グラフ）と臨床知識に基づいて選択すべきである。**

```r
library(dagitty)

# DAGの定義
cv_dag <- dagitty('dag {
  Age -> SBP; Age -> BMI; Age -> Diabetes; Age -> CV_Event
  Sex -> BMI; Sex -> CV_Event
  BMI -> SBP; BMI -> Diabetes; BMI -> CV_Event
  SBP -> CV_Event
  Diabetes -> CV_Event
  Smoking -> CV_Event; Smoking -> SBP
  Statin -> SBP; Statin -> CV_Event
}')

exposures(cv_dag) <- "Statin"
outcomes(cv_dag)  <- "CV_Event"

# 最小十分調整セットの取得
adjustmentSets(cv_dag, type = "minimal")

# ggdagで可視化
library(ggdag)
ggdag_adjustment_set(cv_dag) + theme_dag()
```

**EPV（Events Per Variable）ルール：** ロジスティック回帰・Cox回帰では、**予測変数1つあたり最低10〜20のイベント** が必要（Peduzzi et al. 1996; van Smeden et al. 2019）。イベント50件なら変数は最大5個まで。

**論文での報告例：** 「多変量ロジスティック回帰分析の結果、糖尿病はCV eventの独立した危険因子であった（調整OR = 2.15; 95% CI: 1.38–3.41; p = 0.001）。モデルの判別能はAUC = 0.78（95% CI: 0.73–0.83）であった。」

---

## 4. 傾向スコアと因果推論

観察研究における **治療効果の推定** には、交絡の制御が不可欠である。傾向スコア法は、交絡因子の調整において最も広く用いられる手法の一つである。

### 4.1 傾向スコアマッチング（PSM）

```r
library(MatchIt)

# 傾向スコアマッチング（最近傍法・キャリパー付き）
m.out <- matchit(
  treatment ~ age + sex + bmi + sbp + diabetes + smoking + egfr,
  data = clinical_data,
  method = "nearest",          # 最近傍法
  distance = "glm",            # ロジスティック回帰でPS推定
  caliper = 0.2,               # PS の SD の0.2倍
  ratio = 1                    # 1:1マッチング
)
summary(m.out)

# マッチング後のデータ取得
matched_data <- match.data(m.out)

# バランスの確認（cobaltパッケージ）
library(cobalt)
love.plot(m.out, binary = "std", thresholds = 0.1,
          title = "Covariate Balance")
# SMD（標準化平均差）が全変数で |0.1| 以下であることを確認

bal.tab(m.out, un = TRUE, thresholds = c(m = 0.1))

# マッチング後の解析
# 注意：マッチドデータではペアの構造を考慮する
library(survival)
fit_matched <- clogit(outcome ~ treatment + strata(subclass),
                      data = matched_data)
summary(fit_matched)
```

### 4.2 逆確率重み付け（IPTW）

```r
library(WeightIt)

# IPTW の重み推定
w.out <- weightit(
  treatment ~ age + sex + bmi + sbp + diabetes + smoking + egfr,
  data = clinical_data,
  method = "ps",              # 傾向スコアベース
  estimand = "ATE"            # 平均処置効果
)
summary(w.out)

# バランスの確認
love.plot(w.out, binary = "std", thresholds = 0.1)

# 重み付き解析（robust SE）
library(survey)
design_iptw <- svydesign(ids = ~1, weights = ~w.out$weights,
                          data = clinical_data)
svyglm(outcome ~ treatment, design = design_iptw, family = binomial) %>%
  tidy(conf.int = TRUE, exponentiate = TRUE)

# 極端な重みのトリミング
w.out_trimmed <- weightit(
  treatment ~ age + sex + bmi + sbp + diabetes + smoking,
  data = clinical_data, method = "ps", estimand = "ATE"
)
trim(w.out_trimmed, at = 0.99)  # 99パーセンタイルでトリム
```

### 4.3 未測定交絡の感度分析（E-value）

```r
library(EValue)

# OR = 2.5, 95% CI下限 = 1.4 の場合のE-value
evalue(OR(2.5, rare = FALSE), lo = 1.4)
# E-value：結果を帰無にするために必要な
# 未測定交絡因子の最小の関連の強さを示す
```

**よくある間違い：**

1. マッチング/重み付け後のバランスを確認しない（SMDを必ずチェック）
2. マッチドデータで通常の回帰を実行（ペアの構造を無視）
3. Positivity違反の無視（一部の共変量パターンで処置確率が0や1に近い）
4. 傾向スコアモデルに操作変数を含めてしまう

---

## 5. 生存時間解析

### 5.1 Kaplan-Meier曲線とLog-rank検定

```r
library(survival)
library(survminer)

# Surv オブジェクトの作成
surv_obj <- Surv(time = clinical_data$follow_up_months,
                 event = clinical_data$event)

# Kaplan-Meier推定
km_fit <- survfit(surv_obj ~ group, data = clinical_data)
summary(km_fit, times = c(12, 24, 36, 60))  # 特定時点の生存率

# 論文用 KM 曲線
ggsurvplot(
  km_fit,
  data = clinical_data,
  risk.table = TRUE,              # リスクテーブル付き
  risk.table.col = "strata",
  pval = TRUE,                    # Log-rank p値
  conf.int = TRUE,                # 信頼区間
  xlab = "Time (months)",
  ylab = "Survival probability",
  palette = c("#E7B800", "#2E9FDF"),  # 色覚配慮カラー
  legend.title = "Group",
  legend.labs = c("Treatment", "Control"),
  ggtheme = theme_bw(),
  font.main = 14, font.x = 12, font.y = 12,
  risk.table.height = 0.25,
  surv.median.line = "hv",        # 中央値の補助線
  break.time.by = 12              # X軸の刻み
)

# Log-rank検定
survdiff(surv_obj ~ group, data = clinical_data)
```

### 5.2 Cox比例ハザードモデル

```r
# 単変量Cox回帰
cox_uni <- coxph(Surv(follow_up_months, event) ~ group, data = clinical_data)
summary(cox_uni)

# 多変量Cox回帰
cox_multi <- coxph(
  Surv(follow_up_months, event) ~ group + age + sex + bmi + diabetes + smoking,
  data = clinical_data
)
summary(cox_multi)

# ハザード比と95% CI
exp(cbind(HR = coef(cox_multi), confint(cox_multi)))

# gtsummaryで論文用テーブル
cox_multi %>%
  tbl_regression(exponentiate = TRUE) %>%
  bold_p()

# 比例ハザード性の検定（極めて重要！）
ph_test <- cox.zph(cox_multi)
print(ph_test)      # p < 0.05 なら PH仮定に違反
plot(ph_test)        # Schoenfeld残差プロット

# PH仮定違反時の対処
# 1. 層別Cox モデル
cox_strat <- coxph(Surv(follow_up_months, event) ~ group + age +
                     strata(diabetes), data = clinical_data)

# 2. 時間依存共変量
# cox_td <- coxph(Surv(follow_up_months, event) ~ group + tt(age),
#                  data = clinical_data,
#                  tt = function(x, t, ...) x * log(t))
```

### 5.3 競合リスク分析

心血管疾患の研究では、**非心血管死亡** が「競合リスク」となる。通常のKaplan-Meier法は競合リスクを無視するためバイアスが生じる。

```r
library(tidycmprsk)

# 競合リスクの累積発生率
cuminc_fit <- cuminc(Surv(follow_up_months, factor(event_type)) ~ group,
                     data = clinical_data)
# event_type: 0=打ち切り, 1=関心イベント, 2=競合イベント

# 累積発生率曲線のプロット
ggcuminc(cuminc_fit, outcome = "1") +
  labs(x = "Time (months)", y = "Cumulative Incidence") +
  theme_bw()

# Fine-Gray サブ分布ハザードモデル
library(cmprsk)
fg_fit <- crr(
  ftime = clinical_data$follow_up_months,
  fstatus = clinical_data$event_type,
  cov1 = model.matrix(~ group + age + sex, data = clinical_data)[, -1]
)
summary(fg_fit)
```

### 5.4 制限平均生存時間（RMST）

比例ハザード性の仮定が成り立たない場合の代替指標。

```r
library(survRM2)
rmst2(
  time = clinical_data$follow_up_months,
  status = clinical_data$event,
  arm = as.numeric(clinical_data$group) - 1,
  tau = 60   # 打ち切り時点（60ヶ月）
)
```

**論文での報告例：** 「多変量Cox回帰分析の結果、治療群は対照群と比較して有意にイベントリスクが低かった（調整HR = 0.62; 95% CI: 0.45–0.85; p = 0.003）。比例ハザード性の仮定はSchoenfeld残差検定にて確認された（全変数でp > 0.05）。」

---

## 6. 論文用グラフ作成：ggplot2の実践

### 6.1 ggplot2の基本と論文用テーマ

```r
library(ggplot2)

# 論文用カスタムテーマ
theme_publication <- theme_bw() +
  theme(
    text = element_text(size = 12, family = "Arial"),
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = "bottom",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey90")
  )
```

### 6.2 主要な図表タイプ

```r
# --- 散布図（回帰直線付き）---
ggplot(clinical_data, aes(x = age, y = sbp)) +
  geom_point(alpha = 0.5, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "steelblue") +
  labs(x = "Age (years)", y = "Systolic BP (mmHg)") +
  annotate("text", x = 45, y = 180,
           label = paste0("r = ", round(cor(clinical_data$age,
                          clinical_data$sbp), 2))) +
  theme_publication

# --- 箱ひげ図 + 個別データ点 ---
ggplot(clinical_data, aes(x = group, y = sbp, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1.5) +
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) +
  labs(x = "Group", y = "Systolic BP (mmHg)") +
  theme_publication +
  theme(legend.position = "none")

# --- バイオリンプロット（箱ひげ図埋め込み）---
ggplot(clinical_data, aes(x = group, y = sbp, fill = group)) +
  geom_violin(alpha = 0.6, trim = FALSE) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) +
  labs(x = "Group", y = "Systolic BP (mmHg)") +
  theme_publication +
  theme(legend.position = "none")

# --- ROC曲線 ---
library(pROC)
roc_obj <- roc(clinical_data$outcome, predict(logit, type = "response"))
ggroc(roc_obj, color = "steelblue", size = 1.2) +
  geom_abline(slope = 1, intercept = 1, linetype = "dashed", color = "grey50") +
  annotate("text", x = 0.3, y = 0.3,
           label = sprintf("AUC = %.3f\n(95%% CI: %.3f–%.3f)",
                           auc(roc_obj), ci.auc(roc_obj)[1], ci.auc(roc_obj)[3])) +
  theme_publication
```

### 6.3 Forest plotの作成

```r
# メタアナリシス結果からのForest plot
library(forestploter)

# データの準備（メタアナリシス結果のサンプル）
forest_data <- data.frame(
  Study = c("Tanaka 2020", "Suzuki 2021", "Yamada 2022",
            "Sato 2023", "Overall"),
  OR = c(1.52, 0.85, 1.23, 1.45, 1.20),
  Lower = c(1.01, 0.62, 0.88, 1.02, 0.95),
  Upper = c(2.28, 1.17, 1.72, 2.06, 1.52),
  Weight = c("22.5%", "28.1%", "24.3%", "25.1%", "100%")
)
forest_data$`OR (95% CI)` <- sprintf("%.2f (%.2f–%.2f)",
                                      forest_data$OR,
                                      forest_data$Lower,
                                      forest_data$Upper)

# forestploter でプロット
forest(
  forest_data[, c("Study", "OR (95% CI)", "Weight")],
  est = forest_data$OR,
  lower = forest_data$Lower,
  upper = forest_data$Upper,
  ci_column = 2,
  ref_line = 1,
  xlim = c(0.4, 3.0),
  ticks_at = c(0.5, 1, 1.5, 2, 2.5)
)
```

### 6.4 色覚多様性への配慮と高解像度出力

```r
# 色覚に配慮したカラーパレット
# Wong (2011) Nature Methods推奨パレット
wong_palette <- c("#E69F00", "#56B4E9", "#009E73",
                  "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

# ggsci パッケージ（ジャーナル指定パレット）
library(ggsci)
# + scale_color_lancet()   # Lancet
# + scale_color_nejm()     # NEJM
# + scale_color_jama()     # JAMA

# viridis（連続値に最適、色覚に完全対応）
# + scale_fill_viridis_d()   # 離散
# + scale_fill_viridis_c()   # 連続

# 高解像度出力（論文投稿用）
ggsave("Figure1.tiff", plot = last_plot(),
       width = 180, height = 120, units = "mm",  # 単カラム幅
       dpi = 300, compression = "lzw")

ggsave("Figure1.pdf", plot = last_plot(),
       width = 7, height = 5)  # インチ指定

# 複数パネルの結合
library(patchwork)
p1 <- ggplot(...) + ...
p2 <- ggplot(...) + ...
p3 <- ggplot(...) + ...

combined <- (p1 | p2) / p3 +
  plot_annotation(tag_levels = 'A')  # A, B, C のラベル

ggsave("Figure_combined.tiff", combined,
       width = 180, height = 240, units = "mm", dpi = 300)
```

**主要ジャーナルの図の仕様：**

|ジャーナル|単カラム幅|ダブルカラム幅|解像度|推奨フォーマット|
|---|---|---|---|---|
|NEJM|86 mm|178 mm|300 DPI|TIFF/EPS|
|Lancet|89 mm|180 mm|300 DPI|TIFF/EPS|
|BMJ|84 mm|174 mm|300 DPI|EPS/PDF|
|JAMA|86 mm|178 mm|300 DPI|TIFF/EPS|

---

## 7. システマティックレビュー・メタアナリシス

### 7.1 metaパッケージによるメタアナリシス

```r
library(meta)

# --- 二値アウトカム（例：死亡率）---
ma_bin <- metabin(
  event.e = events_treatment,    # 治療群のイベント数
  n.e     = n_treatment,         # 治療群のn
  event.c = events_control,      # 対照群のイベント数
  n.c     = n_control,           # 対照群のn
  studlab = study_name,          # 研究名
  data    = meta_data,
  sm      = "OR",                # "OR", "RR", "RD"
  method  = "MH",                # Mantel-Haenszel法
  random  = TRUE,                # 変量効果モデル
  fixed   = TRUE,                # 固定効果モデル
  method.tau = "REML",           # tau²の推定法
  hakn = TRUE                    # Hartung-Knapp補正（推奨）
)
summary(ma_bin)

# Forest plot
forest(ma_bin, sortvar = TE, prediction = TRUE,
       leftcols = c("studlab", "event.e", "n.e", "event.c", "n.c"),
       leftlabs = c("Study", "Events", "Total", "Events", "Total"),
       label.e = "Treatment", label.c = "Control")

# --- 連続アウトカム（例：血圧差）---
ma_cont <- metacont(
  n.e    = n_treatment,
  mean.e = mean_treatment,
  sd.e   = sd_treatment,
  n.c    = n_control,
  mean.c = mean_control,
  sd.c   = sd_control,
  studlab = study_name,
  data    = meta_data,
  sm      = "MD",              # "MD"=平均差, "SMD"=標準化平均差
  random  = TRUE,
  method.tau = "REML"
)
forest(ma_cont)
```

### 7.2 異質性の評価

**I²統計量** はメタアナリシスにおいて最も重要な指標の一つである。

```r
# I², Q, tau² は summary() で自動算出
summary(ma_bin)
# I² < 25%: 低い, 25-75%: 中等度, > 75%: 高い（Cochrane Handbook基準）

# 予測区間（将来の研究の効果量の範囲を示す）
# forest plot で prediction = TRUE を指定すると表示される
```

### 7.3 出版バイアスの評価

```r
# Funnel plot
funnel(ma_bin, studlab = TRUE)

# Egger検定（非対称性の統計的検定）
metabias(ma_bin, method.bias = "Egger")
# p < 0.05 で出版バイアスの存在を示唆
# 注意：研究数が少ない場合（< 10）は検出力が不十分

# Trim and Fill法（欠測研究の補完推定）
tf <- trimfill(ma_bin)
summary(tf)
funnel(tf)
```

### 7.4 サブグループ解析とメタ回帰

```r
# サブグループ解析
ma_sub <- update(ma_bin, subgroup = region, print.subgroup.name = TRUE)
forest(ma_sub)

# メタ回帰（異質性の原因を探る）
meta_reg <- metareg(ma_bin, ~ year + sample_size)
summary(meta_reg)
# バブルプロット
bubble(meta_reg, studlab = TRUE)
```

### 7.5 PRISMA フローダイアグラム

```r
library(PRISMA2020)
prisma_data <- PRISMA_data(found = 1250, found_other = 45,
                            no_dupes = 980, screened = 980,
                            screen_exclusions = 820,
                            full_text = 160,
                            full_text_exclusions = 118,
                            qualitative = 42, quantitative = 38)
PRISMA_flowdiagram(prisma_data, interactive = FALSE)
```

**よくある間違い：**

1. 調整済みORと未調整ORを同じメタアナリシスで混合する
2. 異質性が高い（I² > 75%）のに固定効果モデルのみ報告する
3. 研究数が10未満でEgger検定を実施する（検出力不足）
4. サブグループ解析を事前に登録しない

---

## 8. 欠測データの処理

### 8.1 欠測パターンの確認

```r
# 欠測の割合を確認
colSums(is.na(clinical_data)) / nrow(clinical_data) * 100

# miceパッケージで欠測パターンの可視化
library(mice)
md.pattern(clinical_data, rotate.names = TRUE)

# naniarパッケージ（tidyverse互換の可視化）
library(naniar)
vis_miss(clinical_data)                  # 欠測のヒートマップ
gg_miss_var(clinical_data)               # 変数ごとの欠測割合
gg_miss_upset(clinical_data)             # 欠測パターンの組み合わせ

# VIMパッケージ
library(VIM)
aggr(clinical_data, col = c("navyblue", "red"),
     numbers = TRUE, sortVars = TRUE)
```

### 8.2 多重代入法（MICE）

**多重代入法は、臨床研究における欠測データ処理の標準的手法** である。

```r
library(mice)

# Step 1: 代入モデルの設定と実行
imp <- mice(
  clinical_data,
  m = 20,           # 代入データセット数（最低20推奨）
  method = "pmm",   # 予測平均マッチング（連続変数のデフォルト）
  maxit = 20,       # 反復回数
  seed = 2024       # 再現性のためのシード
)

# 収束の確認（必須！）
plot(imp)  # 各変数の反復による収束を確認

# 代入値の分布確認
densityplot(imp, ~ bmi + sbp + egfr)
# 代入値（赤）が観測値（青）と類似した分布であることを確認

# Step 2: 各代入データセットで解析を実行
fit_imp <- with(imp, glm(outcome ~ age + sex + bmi + sbp + diabetes,
                          family = binomial))

# Step 3: 結果の統合（Rubin's rules）
pooled <- pool(fit_imp)
summary(pooled, conf.int = TRUE, exponentiate = TRUE)

# gtsummaryでの出力
tbl_regression(pooled, exponentiate = TRUE) %>% bold_p()
```

### 8.3 完全情報最尤法（FIML）

構造方程式モデル等で利用される。

```r
library(lavaan)
model <- 'sbp ~ age + bmi + diabetes'
fit_fiml <- sem(model, data = clinical_data, missing = "fiml")
summary(fit_fiml, standardized = TRUE, fit.measures = TRUE)
```

**よくある間違い：**

1. リストワイズ削除（complete case analysis）をデフォルトで使用する → バイアスと検出力低下の原因
2. 単一代入（平均値代入等）を使用する → 不確実性を過小評価
3. MICEの収束を確認しない
4. 欠測メカニズム（MCAR/MAR/MNAR）を考慮しない

**論文での報告例：** 「欠測データ（BMI: 8.2%、eGFR: 5.1%）は、MARの仮定のもと、miceパッケージを用いた多重代入法（代入データセット数m = 20、予測平均マッチング法）で処理した。代入モデルには解析モデルの全変数とアウトカムを含めた。結果はRubinの規則に従い統合した。感度分析として完全ケース分析も実施した。」

---

## 9. 縦断データ・反復測定の解析

### 9.1 線形混合効果モデル

**反復測定データ**（同一患者の経時的測定）の解析では、観測値間の相関を考慮する必要がある。

```r
library(lme4)
library(lmerTest)  # p値を算出

# ランダム切片 + ランダム傾きモデル
lmm <- lmer(
  lab_value ~ time * treatment + age + sex + (1 + time | patient_id),
  data = longitudinal_data
)
summary(lmm)

# 固定効果の信頼区間
confint(lmm, method = "Wald")

# モデル比較（尤度比検定）
lmm_null <- lmer(lab_value ~ time + age + sex + (1 + time | patient_id),
                  data = longitudinal_data)
anova(lmm, lmm_null)  # treatment × time交互作用の検定

# 固定効果の表
library(gtsummary)
tbl_regression(lmm)

# ICCの算出
performance::icc(lmm)

# 予測値のプロット
library(ggeffects)
pred <- ggpredict(lmm, terms = c("time", "treatment"))
plot(pred) + theme_bw()
```

### 9.2 一般化推定方程式（GEE）

GEEは **集団平均（population-averaged）** の効果を推定する。個人レベルの変動ではなく、集団全体の平均的な関連に関心がある場合に適する。

```r
library(geepack)

# GEE（交換可能相関構造）
gee_fit <- geeglm(
  outcome ~ time * treatment + age + sex,
  data = longitudinal_data,
  id = patient_id,
  family = binomial,
  corstr = "exchangeable"   # "independence", "ar1", "unstructured"も可
)
summary(gee_fit)

# ORと信頼区間
exp(cbind(OR = coef(gee_fit), confint(gee_fit)))

# QIC（GEEのモデル選択基準、AICに相当）
library(MuMIn)
QIC(gee_fit)
```

**混合効果モデル vs GEEの使い分け：**

|特徴|混合効果モデル|GEE|
|---|---|---|
|推定する効果|被験者特異的（conditional）|集団平均（marginal）|
|欠測への頑健性|MAR仮定で有効|MCARのみで有効|
|相関構造|ランダム効果で暗黙的に指定|明示的に作業相関構造を指定|
|主な用途|個人レベルの予測、軌跡の推定|集団レベルの介入効果|
|小標本性能|比較的良好|標本サイズが大きい場合に良好|

---

## 10. 再現可能な研究のための実践

### 10.1 R Markdown / Quartoによるレポート作成

```r
# R Markdownファイル（.Rmd）の基本構造
# ---
# title: "心血管イベントの予測因子に関するコホート研究"
# author: "著者名"
# date: "`r Sys.Date()`"
# output:
#   html_document:
#     toc: true
#     toc_float: true
#     code_folding: hide
#   word_document: default
# ---

# コードチャンクの記述例
# ```{r setup, include=FALSE}
# knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)
# library(tidyverse)
# library(gtsummary)
# ```

# インラインコード例：
# 対象者は `r nrow(clinical_data)` 名であった。
```

**Quarto**（R Markdownの後継）では、Python・Juliaとの互換性も確保されている。`.qmd`ファイルとして同様の構文で記述可能。

### 10.2 プロジェクト構造とバージョン管理

```
project/
├── project.Rproj           # RStudioプロジェクトファイル
├── renv.lock               # パッケージバージョン管理
├── R/
│   ├── 01_data_cleaning.R
│   ├── 02_descriptive.R
│   ├── 03_main_analysis.R
│   └── 04_sensitivity.R
├── data/
│   ├── raw/                # 元データ（絶対に編集しない）
│   └── processed/          # 前処理済みデータ
├── output/
│   ├── figures/
│   └── tables/
├── reports/
│   └── manuscript.Rmd
└── README.md
```

```r
# hereパッケージでパス管理（setwd() は使わない）
library(here)
data <- read_csv(here("data", "raw", "clinical_data.csv"))
ggsave(here("output", "figures", "Figure1.tiff"), ...)

# 乱数シードの設定（再現性の確保）
set.seed(12345)

# セッション情報の記録
sessionInfo()
# R version, OS, ロードされたパッケージのバージョンを記録
```

**Git/GitHubの基本：** RStudioには**Git統合機能**が内蔵されている。Tools → Version Control → Project Setup からGitリポジトリを初期化可能。コミットメッセージは「Add Cox regression analysis for primary outcome」のように具体的に記載する。

---

## 臨床研究で必須のRパッケージ一覧

|カテゴリ|パッケージ|主な用途|
|---|---|---|
|**データ操作**|tidyverse, data.table|データ前処理・変換|
|**Table 1**|tableone, gtsummary|ベースライン特性表|
|**回帰分析**|broom, performance, car|モデル整形・診断|
|**ロジスティック**|pROC, ResourceSelection|ROC/AUC、適合度|
|**傾向スコア**|MatchIt, WeightIt, cobalt|PSM、IPTW、バランス評価|
|**生存時間**|survival, survminer|KM曲線、Cox回帰|
|**競合リスク**|cmprsk, tidycmprsk|累積発生率、Fine-Gray|
|**メタアナリシス**|meta, metafor|統合効果量、Forest plot|
|**欠測データ**|mice, naniar, VIM|多重代入、可視化|
|**混合効果**|lme4, lmerTest, geepack|縦断データ、GEE|
|**グラフ**|ggplot2, patchwork, ggsci|論文用図表|
|**因果推論**|dagitty, ggdag, EValue|DAG、感度分析|
|**再現性**|rmarkdown, renv, here|レポート、環境管理|

---

## 学習リソース

### 日本語リソース

**書籍：**

- 新谷歩『**今日から使える医療統計**』（医学書院）— 臨床研究の統計基礎を平易に解説
- 新谷歩『**みんなの医療統計 多変量解析編**』— 回帰分析を中心に臨床応用を解説
- 高橋康介『**再現可能性のすゝめ：RStudioによるデータ解析とレポート作成**』— R Markdownの実践
- 松村優哉ほか『**改訂2版 RユーザのためのRStudio[実践]入門**』（技術評論社）— tidyverseの基礎から応用
- 舟尾暢男『**Rで学ぶ統計学入門**』— R初学者向けの統計入門
- 浜田知久馬『**学会・論文発表のための統計学**』— 医学論文の統計報告に特化

**オンラインリソース：**

- [統計のための R 環境](https://cran.r-project.org/doc/contrib/manuals-jp/) — CRAN公式の日本語マニュアル
- Rjpwiki — 日本語Rコミュニティのウィキ
- [biostatistics](https://www.biostatistics.jp/) — 医療統計オンラインリソース

### 英語リソース

**書籍：**

- Wickham & Grolemund『**R for Data Science (2e)**』— tidyverseの公式テキスト（[r4ds.hadley.nz](https://r4ds.hadley.nz/) で無料公開）
- Harrell『**Regression Modeling Strategies**』— 臨床予測モデルのバイブル
- Therneau & Grambsch『**Modeling Survival Data**』— 生存時間解析の定番
- Little & Rubin『**Statistical Analysis with Missing Data**』— 欠測データ処理の理論的基盤
- Borenstein et al.『**Introduction to Meta-Analysis**』— メタアナリシスの標準テキスト
- Hernán & Robins『**Causal Inference: What If**』— 因果推論の教科書（[無料PDF公開](https://www.hsph.harvard.edu/miguel-hernan/causal-inference-book/)）

**オンラインコース：**

- Coursera「**Biostatistics in Public Health**」（Johns Hopkins） — 生物統計の基礎
- edX「**Statistics and R**」（Harvard） — Rによる統計入門
- DataCamp「**Survival Analysis in R**」— 生存時間解析の実践

**CRAN Task Views（分野別パッケージガイド）：**

- [ClinicalTrials](https://cran.r-project.org/web/views/ClinicalTrials.html) — 臨床試験関連
- [Survival](https://cran.r-project.org/web/views/Survival.html) — 生存時間解析
- [MetaAnalysis](https://cran.r-project.org/web/views/MetaAnalysis.html) — メタアナリシス
- [MissingData](https://cran.r-project.org/web/views/MissingData.html) — 欠測データ

---

## 研究全体を貫く重要な注意点

本ガイド全体を通じて、臨床研究者が特に留意すべき点を最後にまとめる。

**統計的な落とし穴** として最も多いのは、p値のみに依存した結果解釈である。**効果量と95%信頼区間を常に報告する**こと。これはSTROBE声明、PRISMA 2020ガイドラインのいずれでも推奨されている。「統計的に有意」と「臨床的に意味がある」は異なる概念であり、大規模データでは臨床的に無意味な差でもp < 0.05となることを理解しておくべきである。

**解析の透明性** も重要な課題である。事前に解析計画を策定し（SAP: Statistical Analysis Plan）、主解析・副次解析・感度分析を明確に区別する。事後的（post-hoc）な解析はその旨を明記する。R Markdownで解析コードとレポートを一体化することで、解析の再現性と透明性を担保できる。

**報告ガイドラインの遵守** は論文採択率を高める基本戦略である。観察研究にはSTROBE、メタアナリシスにはPRISMA 2020、予測モデルにはTRIPOD、欠測データにはSTROBE拡張版をそれぞれ参照する。これらのチェックリストは [EQUATOR Network](https://www.equator-network.org/) で入手可能である。

本ガイドのコードは全てコピー＆ペーストで実行可能な形式を心がけた。まずは自身のデータに近いサンプルデータで練習し、段階的に実データでの応用へ進むことを推奨する。Rの学習曲線は決して緩やかではないが、一度習得すれば、統計解析からグラフ作成、論文執筆までを一貫して高い再現性で実行できるようになる。