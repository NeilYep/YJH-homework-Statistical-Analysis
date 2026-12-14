# -------- 0. Install / load required packages -------------------
options(width = 140)

packages <- c("car", "emmeans")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste("Cannot load package:", pkg))
  }
}

# -------- 1. Read the original data -----------------------------
input_file <- "Smoking adv.csv"
if (!file.exists(input_file)) {
  stop("Cannot find 'Smoking adv.csv'. Set the R working directory ",
       "to the folder containing the original data file.")
}

df <- read.csv(input_file, header = TRUE, stringsAsFactors = TRUE)
items <- paste0("Satisfaction_", 1:5)
needed <- c("Gender", "Smoking_Status", items)
if (!all(needed %in% names(df))) {
  stop("The CSV is missing one or more columns: ",
       paste(setdiff(needed, names(df)), collapse = ", "))
}

# Correct the typo in the ORIGINAL CSV: "Non-smokder".
df$Smoking_Status <- trimws(as.character(df$Smoking_Status))
df$Smoking_Status[df$Smoking_Status == "Non-smokder"] <- "Non-smoker"
df$Gender <- trimws(as.character(df$Gender))

# Fix the factor order so the outputs always appear in the same order.
df$Smoking_Status <- factor(
  df$Smoking_Status,
  levels = c("Smoker", "Former Smoker", "Non-smoker")
)
df$Gender <- factor(df$Gender, levels = c("Female", "Male"))

if (anyNA(df[, needed])) {
  stop("Missing/unknown categories or missing scores detected; inspect the CSV.")
}
if (!all(vapply(df[, items, drop = FALSE], is.numeric, logical(1)))) {
  stop("All five satisfaction items should be numeric.")
}
if (!all(unlist(df[, items, drop = FALSE]) >= 1 &
         unlist(df[, items, drop = FALSE]) <= 5)) {
  stop("Satisfaction items should be in the 1-to-5 range.")
}

output_dir <- "results"
if (!dir.exists(output_dir)) dir.create(output_dir, showWarnings = FALSE)

# Helper: show each table and save its EXACT displayed values to CSV.
save_table <- function(x, number, filename) {
  cat("\n", strrep("=", 63), "\n",
      "TABLE ", number, "\n", strrep("=", 63), "\n", sep = "")
  print(x, row.names = FALSE)
  write.csv(x, file.path(output_dir, filename),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# Helper: print small p-values as "<0.001".
format_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
}

# Helper: format effect sizes to four decimals so small effects remain visible.
format_eta <- function(x) {
  sprintf("%.4f", x)
}

# Helper: format a 95% confidence interval.
format_ci <- function(lower, upper) {
  sprintf("[%.3f, %.3f]", lower, upper)
}

# -------- 2. Reliability and mean composite score --------------
# Each person has 5 satisfaction items. We average the 5 answers.
# This preserves the original 1-to-5 score interpretation.
score_items <- df[, items, drop = FALSE]
df$Satisfaction <- rowMeans(score_items)

# Cronbach's alpha, using the standard variance formula.
# No additional package is needed for this calculation.
k <- ncol(score_items)
alpha <- k / (k - 1) *
  (1 - sum(vapply(score_items, var, numeric(1))) /
     var(rowSums(score_items)))

cat("Number of respondents:", nrow(df), "\n")
cat("Cronbach's alpha:", sprintf("%.3f", alpha), "\n")
cat("Missing values:", sum(is.na(df[, needed])), "\n")

# -------- 3. Table 1: Sample Distribution -----------------------
count_table <- with(df, table(Smoking_Status, Gender))
table1 <- data.frame(
  "Smoking Status" = rownames(count_table),
  Female = as.integer(count_table[, "Female"]),
  Male = as.integer(count_table[, "Male"]),
  check.names = FALSE
)
save_table(table1, "1. Sample Distribution",
           "Table1_Sample_Distribution.csv")

# -------- 4. Table 2 / 3: Descriptive statistics ---------------
# Table 2 and 3 contain RAW (unadjusted) means and sample SDs.
# n = number of people in the original group.
group_summary <- function(group_var, group_label) {
  group <- df[[group_var]]
  lev <- levels(group)
  n <- vapply(lev, function(g) sum(group == g), integer(1))
  means <- vapply(lev, function(g) {
    mean(df$Satisfaction[group == g])
  }, numeric(1))
  sds <- vapply(lev, function(g) {
    sd(df$Satisfaction[group == g])
  }, numeric(1))

  ans <- data.frame(lev, n,
                    Mean = sprintf("%.3f", means),
                    SD = sprintf("%.3f", sds),
                    check.names = FALSE)
  names(ans)[1] <- group_label
  ans
}

table2 <- group_summary("Gender", "Gender")
save_table(table2, "2. Satisfaction across gender groups",
           "Table2_Satisfaction_by_Gender.csv")

table3 <- group_summary("Smoking_Status", "Smoking status")
save_table(table3, "3. Satisfaction across smoking-status groups",
           "Table3_Satisfaction_by_Smoking_Status.csv")

# -------- 5. Table 4: Type III two-way ANOVA ---------------------
# Main model:
# Satisfaction = Smoking Status + Gender + their interaction.
#
# Sum contrasts are IMPORTANT here:
# With unequal cell sizes, Type III main effects test equality
# of estimated marginal means (equal-weighted category means).
old_contrasts <- getOption("contrasts")
options(contrasts = c("contr.sum", "contr.poly"))

fit <- lm(Satisfaction ~ Smoking_Status * Gender, data = df)
type3 <- car::Anova(fit, type = 3)
anova_df <- as.data.frame(type3)

# Column names may differ slightly between versions of R packages.
f_col <- grep("^F", names(anova_df), value = TRUE)[1]
p_col <- grep("^Pr", names(anova_df), value = TRUE)[1]
ss_col <- grep("^Sum", names(anova_df), value = TRUE)[1]
if (anyNA(c(f_col, p_col, ss_col))) {
  stop("Unexpected ANOVA output columns: ",
       paste(names(anova_df), collapse = ", "))
}

terms <- c("Smoking_Status", "Gender", "Smoking_Status:Gender")
if (!all(c(terms, "Residuals") %in% rownames(anova_df))) {
  stop("The expected ANOVA term names could not be found.")
}

f_values <- as.numeric(anova_df[terms, f_col])
p_values <- as.numeric(anova_df[terms, p_col])
names(p_values) <- terms

# Type III sums of squares and partial eta squared for every effect.
ss_values <- as.numeric(anova_df[terms, ss_col])
ss_error <- as.numeric(anova_df["Residuals", ss_col])
eta_values <- ss_values / (ss_values + ss_error)

# Match Table 4's display precision: 45.78, 0.074, 0.441.
f_display <- ifelse(f_values >= 1,
                    sprintf("%.2f", f_values),
                    sprintf("%.3f", f_values))
decisions <- ifelse(p_values < 0.05, "Supported", "Not supported")

table4 <- data.frame(
  "Effect / hypothesis" =
    c("Smoking status (H1)", "Gender (H2)", "Interaction (H3)"),
  "F statistic" = f_display,
  "p-value" = format_p(p_values),
  "partial eta squared" = format_eta(eta_values),
  "Decision" = decisions,
  check.names = FALSE
)
save_table(table4, paste0("4. Two-way ANOVA (Type III; error df = ",
                          df.residual(fit), ")"),
           "Table4_Two_Way_ANOVA_Type_III.csv")

cat("Partial eta squared (raw):\n")
print(data.frame(Effect = terms, partial_eta_squared = round(eta_values, 4)))

# -------- 6. Table 5: Tukey-adjusted comparisons ----------------
# H1 tells us that SOME smoking-status groups differ.
# Table 5 identifies WHICH pairs differ.
#
# Important: these are NOT the raw means from Table 3.
# emmeans() averages Female and Male equally (50% / 50%) within
# each smoking-status group, using the FULL two-way ANOVA model.
# Average across gender categories with explicitly equal weights.
smoking_emm <- emmeans::emmeans(fit, ~ Smoking_Status, weights = "equal")

# Reverse pairwise contrasts follow the comparison direction in Table 5.
reverse_pairs <- emmeans::contrast(
  smoking_emm, method = "revpairwise"
)
pair_results <- as.data.frame(summary(reverse_pairs, adjust = "tukey"))
pair_ci <- as.data.frame(confint(reverse_pairs, level = 0.95, adjust = "tukey"))

wanted_pairs <- c(
  "Non-smoker - Smoker",
  "Former Smoker - Smoker",
  "Non-smoker - Former Smoker"
)
# Remove automatically added parentheses
clean_labels <- trimws(gsub("[()]", "",
                     as.character(pair_results$contrast)))

# Match comparison names
pair_rows <- match(wanted_pairs, clean_labels)
if (anyNA(pair_rows)) {
  stop("Unexpected pairwise-comparison labels. Found: ",
       paste(pair_results$contrast, collapse = " | "))
}

# Match confidence intervals independently to avoid relying on row order.
ci_labels <- trimws(gsub("[()]", "", as.character(pair_ci$contrast)))
ci_rows <- match(wanted_pairs, ci_labels)
if (anyNA(ci_rows)) stop("Could not match Tukey confidence intervals.")

table5 <- data.frame(
  "Comparison" = wanted_pairs,
  "Mean Difference" =
    sprintf("%+.3f", pair_results$estimate[pair_rows]),
  "95% CI" = format_ci(pair_ci$lower.CL[ci_rows],
                       pair_ci$upper.CL[ci_rows]),
  "Adjusted p-value" = format_p(pair_results$p.value[pair_rows]),
  check.names = FALSE
)
save_table(table5,
           "5. Tukey-Adjusted Pairwise Comparisons of Smoking Status",
           "Table5_Tukey_Pairwise_Comparisons.csv")

# -------- 7. Table 6: Gender comparison before and after --------
# UNADJUSTED: actual Female and Male averages. Welch t-test.
# ADJUSTED: from the full two-way model; each smoking-status
# category gets 1/3 weight for BOTH genders.
#
# The adjusted p-value is the SAME H2 p-value as Table 4:
# it is not a second, independent hypothesis test.
raw_female <- mean(df$Satisfaction[df$Gender == "Female"])
raw_male <- mean(df$Satisfaction[df$Gender == "Male"])
welch_test <- t.test(Satisfaction ~ Gender, data = df)

# Average across all three smoking-status categories equally.
gender_emm_object <- emmeans::emmeans(fit, ~ Gender, weights = "equal")
gender_emm <- as.data.frame(gender_emm_object)
adjusted_female <- gender_emm$emmean[match("Female", gender_emm$Gender)]
adjusted_male <- gender_emm$emmean[match("Male", gender_emm$Gender)]

# 95% CI for the adjusted gender difference (Female - Male).
# The contrast is a single comparison, so no multiplicity adjustment is needed.
gender_ci <- as.data.frame(confint(emmeans::contrast(
  gender_emm_object, method = "pairwise"
), level = 0.95, adjust = "none"))

table6 <- data.frame(
  "Comparison" = c("Unadjusted (Welch)", "Adjusted (Two-way ANOVA, Type III)"),
  "Female" = sprintf("%.3f", c(raw_female, adjusted_female)),
  "Male" = sprintf("%.3f", c(raw_male, adjusted_male)),
  "Difference" = sprintf("%+.3f",
                         c(raw_female - raw_male,
                           adjusted_female - adjusted_male)),
  "95% CI" = c(
    format_ci(welch_test$conf.int[1], welch_test$conf.int[2]),
    format_ci(gender_ci$lower.CL[1], gender_ci$upper.CL[1])
  ),
  "p-value" = format_p(c(welch_test$p.value,
                         p_values["Gender"])),
  check.names = FALSE
)
save_table(table6,
           "6. Gender Differences Before and After Adjustment",
           "Table6_Gender_Unadjusted_vs_Adjusted.csv")

# -------- 8. Assumption checks and supplementary analyses --------
# Levene: equal variances across the six Smoking x Gender cells
levene_p <- car::leveneTest(
  Satisfaction ~ Smoking_Status * Gender,
  data = df, center = median
)[["Pr(>F)"]][1]
cat("Levene p =", format_p(levene_p), "\n")

# Residual normality
shapiro_p <- shapiro.test(residuals(fit))$p.value
cat("Shapiro-Wilk p =", format_p(shapiro_p), "\n")

# Supplementary unadjusted smoking-status comparisons.
# These tests do not adjust for gender and do not directly validate H1.
kw <- kruskal.test(Satisfaction ~ Smoking_Status, data = df)
cat("Kruskal-Wallis: chi2 =", sprintf("%.2f", kw$statistic),
    ", df =", kw$parameter, ", p =", format_p(kw$p.value), "\n")

welch <- oneway.test(Satisfaction ~ Smoking_Status, data = df,
                     var.equal = FALSE)
cat("Welch ANOVA: F =", sprintf("%.2f", welch$statistic),
    ", df =", sprintf("%.1f, %.1f", welch$parameter[1], welch$parameter[2]),
    ", p =", format_p(welch$p.value), "\n")

# Sensitivity analysis using an alternative sums-of-squares approach.
# Type II and Type III main effects test different hypotheses in this design.
# This is not a robustness test for non-normal residuals.
print(car::Anova(fit, type = 2))

# Partial eta squared for H2 and H3
ss <- as.data.frame(car::Anova(fit, type = 3))
ss_error <- ss["Residuals", "Sum Sq"]
for (term in c("Gender", "Smoking_Status:Gender")) {
  cat("Partial eta squared", term, "=",
      sprintf("%.4f",
              ss[term, "Sum Sq"] / (ss[term, "Sum Sq"] + ss_error)), "\n")
}

# Percentage of non-smokers within each gender (reported in Key Findings).
cat("Non-smokers by gender (%):\n")
print(round(100 * prop.table(count_table, margin = 2)["Non-smoker", ], 1))

# Restore the user's contrast option when the script finishes.
options(contrasts = old_contrasts)
