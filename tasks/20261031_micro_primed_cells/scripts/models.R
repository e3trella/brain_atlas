# models.R: plan sections 5.1 to 5.3, within-study GLMs and Stouffer combination
suppressPackageStartupMessages(library(data.table))

# 5.1 comparisons: study -> disease levels compared with Healthy
COMPARISONS <- list(
  AD_Multi_CG_1 = "AD", AD_Multi_SA = "AD", AD_RNA_NC_1 = "AD", ALSFTLD_RNA_CNS = c("ALS", "FTLD"),
  ALS_Multi_PNAS_1 = c("ALS", "FTLD", "TDP"), ASD_RNA_CNS = "ASD", COVID_RNA_CNS = "COVID-19",
  MDD_RNA_NC = "MDD", PD_RNA_STM = "PD", Drug_RNA_NC_1 = "Drug", PD_Multi_NA_1 = "PD", PD_RNA_Brain = "PD",
  PD_RNA_MN = "PD", HD_RNA_NC = "Huntington", PDAD_RNA_NA = c("AD", "PD"))
NO_SEX_STUDIES <- "Drug_RNA_NC_1"   # Gender "NA" for 10 samples; sex dropped (researcher decision)
NEURODEG <- c("AD", "PD", "FTLD", "ALS", "Huntington", "TDP")
PSYCH_EXPOSURE <- c("ASD", "MDD", "Drug", "COVID-19")

# Builds the covariate formula for one comparison subset; returns formula and notes
build_formula <- function(d, study, group_var = "group", with_c2 = FALSE) {
  terms <- c(group_var, "age10")
  notes <- character()
  if (study %in% NO_SEX_STUDIES) notes <- c(notes, "sex dropped (Gender NA)")
  else if (uniqueN(d$Gender) > 1) terms <- c(terms, "sex") else notes <- c(notes, "sex dropped (one level)")
  terms <- c(terms, "depth_atac", "depth_rna")
  if (uniqueN(d$SUB_REGION_PRECISE) > 1) terms <- c(terms, "region_sub")
  if (with_c2) terms <- c(terms, "logit_C2")
  list(formula = reformulate(terms, response = "cbind(n_primed, n_cells - n_primed)"), notes = notes)
}

prep_vars <- function(d) {
  d[, `:=`(age10 = AGE / 10, sex = factor(Gender), depth_atac = log(median_nCount_ATAC),
           depth_rna = log(median_nFeature_RNA), region_sub = factor(SUB_REGION_PRECISE))]
}

# Fits one quasibinomial GLM; returns the effect of `level` of the group variable vs its reference
fit_glm <- function(d, f, coef_name) {
  fit <- tryCatch(glm(f, family = quasibinomial(), data = d), error = function(e) NULL)
  if (is.null(fit) || fit$df.residual < 1 || !coef_name %in% rownames(coef(summary(fit))))
    return(data.table(logOR = NA_real_, SE = NA_real_, P = NA_real_, df_resid = if (is.null(fit)) NA else fit$df.residual))
  s <- coef(summary(fit))[coef_name, ]
  data.table(logOR = s[[1]], SE = s[[2]], P = s[[4]], df_resid = fit$df.residual)
}

# 5.2: all comparisons for one sample table (one layer, one score variant, one min-cell filter)
run_disease_models <- function(st, min_cells = 30, models = c("M1", "M2"), mw = TRUE) {
  st <- prep_vars(copy(st[n_cells >= min_cells]))
  rbindlist(lapply(names(COMPARISONS), function(study) {
    rbindlist(lapply(COMPARISONS[[study]], function(dis) {
      d <- st[DATASET == study & DISEASE %in% c("Healthy", dis)]
      d[, group := factor(ifelse(DISEASE == dis, "case", "Healthy"), levels = c("Healthy", "case"))]
      n_case <- sum(d$group == "case"); n_ctrl <- sum(d$group == "Healthy")
      base <- data.table(study = study, comparison = dis, n_case = n_case, n_ctrl = n_ctrl)
      if (n_case < 3 || n_ctrl < 3) return(cbind(base, model = models, skipped = "fewer than 3 cases or controls"))
      mw_p <- if (mw) wilcox.test(primed_prop ~ group, data = d, exact = FALSE)$p.value else NA_real_
      rbindlist(lapply(models, function(m) {
        b <- build_formula(d, study, with_c2 = m == "M2")
        cbind(base, model = m, skipped = NA_character_, fit_glm(d, b$formula, "groupcase"),
              MW_P = mw_p, formula = deparse1(b$formula), notes = paste(b$notes, collapse = "; "))
      }), fill = TRUE)
    }), fill = TRUE)
  }), fill = TRUE)
}

signed_z <- function(logOR, P) sign(logOR) * qnorm(P / 2, lower.tail = FALSE)

# 5.3: Stouffer combination weighted by sample size at three levels
combine_stouffer <- function(eff) {
  e <- eff[(is.na(skipped) | skipped == "") & !is.na(P)]
  e[, `:=`(Z = signed_z(logOR, P), w = n_case + n_ctrl)]
  groups <- c(setNames(as.list(unique(e$comparison)), unique(e$comparison)),
              list(Neurodegenerative = NEURODEG, Psychiatric_exposure = PSYCH_EXPOSURE))
  rbindlist(lapply(names(groups), function(g) {
    x <- e[comparison %in% groups[[g]]]
    if (!nrow(x)) return(NULL)
    x[, .(level = g, combined_Z = sum(w * Z) / sqrt(sum(w^2)), n_positive = sum(logOR > 0), n_comparisons = .N),
      by = .(layer, model)]
  }))[, P := 2 * pnorm(-abs(combined_Z))][]
}

# 6.1: pTDP-43 groups in ALS_Multi_PNAS_1, parsed from sample names (Control samples are not part of this test)
tdp_groups <- function(st) {
  d <- st[DATASET == "ALS_Multi_PNAS_1" & grepl("^TDP(neg|med|high)", batch)]
  d[, tdp := factor(sub("^TDP(neg|med|high).*", "\\1", batch), levels = c("neg", "med", "high"))]
  d
}

# M1 structure with pTDP group in place of disease; covariates are dropped (sex, then age) until df_resid >= 2
run_tdp_test <- function(st, min_cells = 30) {
  d <- prep_vars(tdp_groups(copy(st[n_cells >= min_cells])))
  dm <- d[tdp %in% c("neg", "med")][, tdp := droplevels(tdp)]
  covs <- c("age10", if (uniqueN(dm$Gender) > 1) "sex", "depth_atac", "depth_rna")
  dropped <- if (uniqueN(dm$Gender) > 1) character() else "sex (one level)"
  repeat {
    f <- reformulate(c("tdp", covs), response = "cbind(n_primed, n_cells - n_primed)")
    r <- fit_glm(dm, f, "tdpmed")
    if ((!is.na(r$df_resid) && r$df_resid >= 2 && !is.na(r$P)) || !any(c("sex", "age10") %in% covs)) break
    drop <- intersect(c("sex", "age10"), covs)[1]
    covs <- setdiff(covs, drop); dropped <- c(dropped, drop)
  }
  sp <- suppressWarnings(cor.test(d$primed_prop, as.integer(d$tdp) - 1, method = "spearman", exact = FALSE))
  cbind(data.table(n_neg = sum(dm$tdp == "neg"), n_med = sum(dm$tdp == "med"), n_high = sum(d$tdp == "high")),
        r, MW_P_med_vs_neg = wilcox.test(primed_prop ~ tdp, data = dm, exact = FALSE)$p.value,
        spearman_rho = unname(sp$estimate), spearman_P = sp$p.value,
        formula = deparse1(f), dropped = paste(dropped, collapse = "; "))
}
