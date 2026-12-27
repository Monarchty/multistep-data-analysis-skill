# Statistical method selection and assumption rules

Every inferential result must name the method it used and the assumptions it
checked. Do not run a test "because it is common"; run it because the data
support it, and say so.

## 1. Descriptive statistics

- Numeric columns: n, missing count, mean, sample standard deviation (ddof=1),
  min, Q1, median, Q3, max.
- Categorical/label columns: counts per level and the number of distinct levels.

## 2. Group comparison

- Two groups: Welch's t-test when both groups are approximately normal;
  Mann-Whitney U otherwise.
- Three or more groups: one-way ANOVA when groups are approximately normal and
  variances are roughly homogeneous (Levene median p >= 0.05); Kruskal-Wallis
  otherwise.
- Report the test statistic, the p-value, and the decision at alpha = 0.05.
- Report effect size when computed (eta-squared for ANOVA), and a 95% CI for
  each group mean (t-based).
- Post-hoc pairwise comparisons (only after a significant omnibus test):
  - ANOVA -> Tukey HSD (falls back to Welch t with Bonferroni when unavailable).
  - Kruskal-Wallis -> pairwise Mann-Whitney U with Bonferroni correction (a
    conservative non-parametric post-hoc; Dunn's test would need statsmodels).
- When many comparisons are made, state the correction applied.

Assumption checks actually performed by the pipeline:

- Normality: Shapiro-Wilk per group (skipped for n < 3 or n > 5000, and for
  constant groups it is recorded as "constant, zero variance").
- Homoscedasticity: Levene (median-centered).

## 3. Correlation

- Report Pearson r (with p-value) and Spearman rho (with p-value) for every
  numeric pair. Pearson assumes linear association and approximately normal
  margins; Spearman is the rank-based fallback. Report both so the reader can
  judge robustness, not only one number.

## 4. Regression (when a numeric target is requested or clearly present)

- Ordinary least squares via `numpy.linalg.lstsq`: intercept, per-feature
  unstandardized coefficients, standard errors, t statistics, p-values (two-sided
  t on n-p-1 degrees of freedom), R^2, RMSE, MAE.
- State the caveat: coefficients are unstandardized, multicollinearity is not
  corrected, and the model is linear in the raw features. This is a baseline,
  not a claim of best fit.
- For classification targets (a small non-negative integer code or a string
  class), do **not** run OLS against the code; use group comparison instead.
  The pipeline already excludes small integer class codes from the numeric
  feature set.

## 5. Chart selection

- One continuous variable: histogram.
- Continuous by group: box plot (with means shown).
- Many continuous variables: correlation heatmap (Pearson).
- Categorical counts: bar chart or a table of counts.

Axis labels must use the actual column names and units; aggregation levels and
error representations must match the underlying data.
