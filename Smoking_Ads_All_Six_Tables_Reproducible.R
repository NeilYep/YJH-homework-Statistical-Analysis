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

# Keep a numeric version of Table 6 for reproducible plotting.
# The displayed table and Figure 1B are both derived from this object.
table6_numeric <- data.frame(
  Comparison = c("Unadjusted (Welch)", "Adjusted (Two-way ANOVA, Type III)"),
  Female = c(raw_female, adjusted_female),
  Male = c(raw_male, adjusted_male),
  Difference = c(raw_female - raw_male,
                 adjusted_female - adjusted_male),
  Lower = c(welch_test$conf.int[1], gender_ci$lower.CL[1]),
  Upper = c(welch_test$conf.int[2], gender_ci$upper.CL[1]),
  P = c(welch_test$p.value, unname(p_values["Gender"])),
  stringsAsFactors = FALSE
)

table6 <- data.frame(
  "Comparison" = table6_numeric$Comparison,
  "Female" = sprintf("%.3f", table6_numeric$Female),
  "Male" = sprintf("%.3f", table6_numeric$Male),
  "Difference" = sprintf("%+.3f", table6_numeric$Difference),
  "95% CI" = format_ci(table6_numeric$Lower, table6_numeric$Upper),
  "p-value" = format_p(table6_numeric$P),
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


# -------- 9. Plot source data: Figure 1A and Figure 1B -------------
# Figure 1A is based on the six OBSERVED cell means, not the three
# smoking-status EMMs in Table 5. Each row represents one combination
# of Smoking_Status and Gender.
# With the full interaction model, fitted cell means equal these
# observed cell means, provided every cell is represented.

status_levels <- levels(df$Smoking_Status)
gender_levels <- levels(df$Gender)

if (any(count_table == 0)) {
  stop("At least one Smoking_Status x Gender cell is empty.")
}

cell_means <- with(df, tapply(Satisfaction,
                            list(Smoking_Status, Gender), mean))
cell_means <- cell_means[status_levels, gender_levels, drop = FALSE]

figure1a_data <- expand.grid(
  Smoking_Status = status_levels,
  Gender = gender_levels,
  stringsAsFactors = FALSE
)
figure1a_data$n <- as.vector(count_table[status_levels, gender_levels])
figure1a_data$Mean <- as.vector(cell_means)
figure1a_data$Interaction_p <- unname(p_values["Smoking_Status:Gender"])

save_table(figure1a_data, "Figure 1A. Observed Cell Means",
           "Figure1A_Cell_Means.csv")

# Figure 1B uses the exact numeric estimates and confidence limits
# behind Table 6. It does not manually enter any reported values.
figure1b_data <- table6_numeric
save_table(figure1b_data, "Figure 1B. Numeric Gender Differences",
           "Figure1B_Gender_Differences_Data.csv")

plot_p <- function(p) {
  ifelse(p < 0.001, "p < .001",
         paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
}

# -------- 10. Figure 1: compact two-panel statistical figure ------
# Base R graphics and the built-in grid package are sufficient.
# Both panel titles and their complete notes are kept inside the PNG.
# The output ratio is 5:1 (3600 x 720 pixels), suitable for A4 reports.

draw_report_figure <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)

  female_color <- "#FF7F0E"
  male_color <- "#1F77B4"
  grid_color <- "#E8E8E8"
  interaction_p <- unname(p_values["Smoking_Status:Gender"])
  x <- seq_along(status_levels)
  x_labels <- c("Current smoker", "Former smoker", "Non-smoker")

  par(mfrow = c(1, 2), oma = rep(0, 4),
      family = "sans", ps = 12, cex = 1,
      mgp = c(1.85, 0.45, 0), tcl = -0.20,
      col.axis = "#111111", col.lab = "#111111")

  # Panel A: observed group means with separate lines by gender.
  par(mai = c(0.60, 0.76, 0.32, 0.16))
  plot(x, cell_means[, "Female"], type = "n",
       xlim = c(0.83, 3.17), ylim = c(1, 5),
       xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  abline(h = 1:5, col = grid_color, lwd = 0.8)
  axis(1, at = x, labels = x_labels, cex.axis = 0.84)
  axis(2, at = 1:5, las = 1, cex.axis = 0.88)
  box(bty = "l", col = "#222222")
  mtext("Mean satisfaction (1\u20135)", side = 2,
        line = 1.8, cex = 0.88)

  lines(x, cell_means[, "Male"], type = "b",
        pch = 15, lty = 2, lwd = 1.8, cex = 0.76, col = male_color)
  lines(x, cell_means[, "Female"], type = "b",
        pch = 16, lty = 1, lwd = 1.8, cex = 0.76, col = female_color)
  legend("topleft", legend = c("Female", "Male"),
         col = c(female_color, male_color),
         pch = c(16, 15), lty = c(1, 2),
         lwd = 1.8, pt.cex = 0.76, cex = 0.82,
         horiz = TRUE, bty = "n", inset = 0.012,
         seg.len = 1.5, x.intersp = 0.5)
  text(3.13, 1.20, labels = paste("Interaction", plot_p(interaction_p)),
       adj = c(1, 0), cex = 0.82)

  # Panel B: Table 6 estimates and 95% confidence intervals.
  par(mai = c(0.60, 1.40, 0.32, 0.16))
  yy <- c(2, 1)
  estimate <- figure1b_data$Difference
  lower <- figure1b_data$Lower
  upper <- figure1b_data$Upper
  p <- figure1b_data$P
  plot_colors <- c(male_color, female_color)

  # Use the selected figure's horizontal scale, but expand it if
  # another dataset produces a wider confidence interval.
  x_limits <- range(c(-0.42, 0.72, lower - 0.04, upper + 0.04))
  ticks <- seq(ceiling(x_limits[1] / 0.2) * 0.2,
               floor(x_limits[2] / 0.2) * 0.2, by = 0.2)

  plot(estimate, yy, type = "n",
       xlim = x_limits, ylim = c(0.48, 2.52),
       xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  abline(v = ticks, col = grid_color, lwd = 0.8)
  abline(v = 0, lty = 2, col = "#759DBA", lwd = 1)
  axis(1, at = ticks, labels = sprintf("%.1f", ticks), cex.axis = 0.84)
  axis(2, at = yy, labels = c("Unadjusted\n(Welch)",
                              "Adjusted\n(Type III EMMs)"),
       las = 1, tick = FALSE, cex.axis = 0.85, line = 0)
  # Only the bottom axis is needed for the confidence-interval plot.
  segments(x_limits[1], 0.48, x_limits[2], 0.48, xpd = NA,
           col = "#222222")
  mtext("Female \u2212 male (points)", side = 1, line = 1.65, cex = 0.88)

  segments(lower, yy, upper, yy, col = plot_colors, lwd = 1.9)
  segments(lower, yy - 0.055, lower, yy + 0.055, col = plot_colors, lwd = 1.3)
  segments(upper, yy - 0.055, upper, yy + 0.055, col = plot_colors, lwd = 1.3)
  points(estimate, yy, pch = 16, cex = 0.88, col = plot_colors)
  text(estimate, yy + 0.22, sprintf("%+.3f", estimate), font = 2, cex = 0.90)
  text(estimate, yy - 0.23, plot_p(p), cex = 0.82)

  # Use absolute page coordinates for the titles and footnotes.
  # Fitting their width explicitly keeps both titles on ONE line.
  fit_grid_text <- function(label, x, y, max_width, fontsize, bold = FALSE) {
    face <- if (bold) "bold" else "plain"
    gp <- grid::gpar(fontfamily = "sans", fontsize = fontsize, fontface = face)
    grob <- grid::textGrob(label, gp = gp)
    measured <- grid::convertWidth(grid::grobWidth(grob), "npc", valueOnly = TRUE)
    if (measured > max_width) fontsize <- fontsize * max_width / measured
    grid::grid.text(label, x = grid::unit(x, "npc"), y = grid::unit(y, "npc"),
                    just = c("left", "centre"),
                    gp = grid::gpar(fontfamily = "sans",
                                    fontsize = fontsize, fontface = face))
  }
  fit_grid_text("A  Satisfaction by Smoking Status \u00d7 Gender",
                0.063, 0.95, 0.425, 11.6, TRUE)
  fit_grid_text("B  Gender Differences Before and After Adjustment",
                0.617, 0.95, 0.365, 11.1, TRUE)
  fit_grid_text("Observed cell means; lines connect categories.",
                0.063, 0.055, 0.425, 9.0)
  fit_grid_text("Points and 95% CIs; adjusted means use equal smoking-status weights.",
                0.518, 0.055, 0.465, 9.0)
}

figure_file <- file.path(output_dir, "Figure1_Interaction_and_Gender_Differences.png")
grDevices::png(figure_file, width = 3600, height = 720, res = 300, bg = "white")
tryCatch(draw_report_figure(), finally = grDevices::dev.off())
cat("Figure 1 saved to:", figure_file, "\n")

# -------- 11. Report image: Tables 1-5 only -----------------------
# Table 6 remains available as a CSV, but Figure 1B replaces it in
# the main report. All five displayed tables use computed values.
# This layout follows the selected report: three small tables on the
# first row, followed by the Type III and Tukey tables.

draw_report_tables <- function() {
  grid::grid.newpage()
  ink <- "#203541"
  header <- "#E7EFF0"

  # Draw a table in a fixed region of the page.
  # Coordinates are fractions of the whole image.
  draw_table <- function(dat, x, top, w, h, widths, title, note = NULL,
                         fontsize = 11, title_size = 11) {
    dat <- as.data.frame(dat, stringsAsFactors = FALSE, check.names = FALSE)
    nrows <- nrow(dat) + 1
    edges <- c(0, cumsum(widths / sum(widths))) * w + x
    centers <- (head(edges, -1) + tail(edges, -1)) / 2
    row_h <- h / nrows

    # Fit each line within the cell/title without wrapping.
    txt <- function(label, cx, cy, max_w, size, bold = FALSE,
                    just = "centre", col = ink) {
      face <- if (bold) "bold" else "plain"
      label <- as.character(label)
      gp <- grid::gpar(fontfamily = "serif", fontsize = size,
                       fontface = face, col = col)
      test <- grid::textGrob(label, gp = gp)
      width <- grid::convertWidth(grid::grobWidth(test), "npc", valueOnly = TRUE)
      if (width > max_w) size <- size * max_w / width
      grid::grid.text(label, x = grid::unit(cx, "npc"), y = grid::unit(cy, "npc"),
                      just = c(just, "centre"),
                      gp = grid::gpar(fontfamily = "serif", fontsize = size,
                                      fontface = face, col = col))
    }

    txt(title, x + w/2, top + 0.045, w - 0.008, title_size, TRUE, col = "#111111")
    grid::grid.rect(x = grid::unit(x + w/2, "npc"),
                    y = grid::unit(top - row_h/2, "npc"),
                    width = grid::unit(w, "npc"),
                    height = grid::unit(row_h, "npc"),
                    gp = grid::gpar(fill = header, col = NA))
    for (j in seq_len(ncol(dat))) {
      txt(names(dat)[j], centers[j], top - row_h/2,
          diff(edges)[j] - 0.005, fontsize, TRUE)
      for (i in seq_len(nrow(dat))) {
        txt(dat[[j]][i], centers[j], top - (i + 0.5)*row_h,
            diff(edges)[j] - 0.005, fontsize)
      }
    }
    if (!is.null(note)) {
      lines <- strsplit(note, "\n", fixed = TRUE)[[1]]
      for (i in seq_along(lines)) {
        txt(lines[i], x + 0.002, top - h - 0.024 - (i-1)*0.034,
            w - 0.005, 8.9, just = "left", col = "#333333")
      }
    }
  }

  # Display-only copies; the CSV output and the underlying models stay unchanged.
  t1 <- table1
  t2 <- table2
  t3 <- table3
  t4 <- table4
  names(t4)[names(t4) == "partial eta squared"] <- "partial \u03b7\u00b2"
  t4[["partial \u03b7\u00b2"]] <- c(
    sub("^0", "", sprintf("%.3f", eta_values[1])),
    sub("^0", "", sprintf("%.4f", eta_values[2])),
    sub("^0", "", sprintf("%.3f", eta_values[3]))
  )
  t5 <- table5
  t5[["Comparison"]] <- gsub(" - ", " \u2212 ", t5[["Comparison"]], fixed = TRUE)
  t5[["Adjusted p-value"]] <- ifelse(
    pair_results$p.value[pair_rows] < 0.001, "< .001",
    sub("^0", "", sprintf("%.3f", pair_results$p.value[pair_rows])))

  draw_table(t1, 0.012, 0.88, 0.228, 0.34, c(0.49,0.255,0.255),
             "Table 1. Sample Distribution")
  draw_table(t2, 0.271, 0.88, 0.245, 0.255, c(0.38,0.16,0.23,0.23),
             "Table 2. Satisfaction across gender groups")
  draw_table(t3, 0.551, 0.88, 0.437, 0.34, c(0.43,0.15,0.21,0.21),
             "Table 3. Satisfaction across smoking-status groups")
  draw_table(t4, 0.012, 0.455, 0.438, 0.33, c(0.28,0.15,0.15,0.18,0.24),
             "Table 4. Two-way ANOVA (Type III)",
             paste0("Note. H1 and H2 compare estimated marginal means (EMMs), equally weighted across\n",
                    "gender and smoking-status categories, respectively, not unadjusted group means."))
  draw_table(t5, 0.462, 0.455, 0.526, 0.33, c(0.38,0.18,0.23,0.21),
             "Table 5. Tukey-Adjusted Pairwise Comparisons of Smoking Status",
             paste0("Note. Mean differences are EMM contrasts from the two-way ANOVA, equally weighted across\n",
                    "the two gender categories, not raw group means."))
}

tables_file <- file.path(output_dir, "Report_Tables_1_to_5.png")
grDevices::png(tables_file, width = 3600, height = 1090, res = 300, bg = "white")
tryCatch(draw_report_tables(), finally = grDevices::dev.off())
cat("Report Tables 1-5 saved to:", tables_file, "\n")

# Caption for the final two-panel figure.
writeLines(
  "Figure 1. Satisfaction by Smoking Status \u00d7 Gender and Gender Differences Before and After Adjustment.",
  file.path(output_dir, "Figure1_Caption.txt")
)

# Restore the user's contrast option when the script finishes.
options(contrasts = old_contrasts)

