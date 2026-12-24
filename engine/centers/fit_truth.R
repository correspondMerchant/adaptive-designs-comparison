# fit_truth.R -- Set B truth anchored in BetterBirth (LAGOtrials::BB_data).
# Outcome: pp3_oxytocin_mother (oxytocin given to mother), the binary outcome of [B] Table 4
# (LAGO item 1: coach3 = coaching per 3 visits, launch_duration, birth_volume_100).
# Step 1: ordinary logistic refit (should give OR 1.08 per 3 visits, 2.79 per launch day, intercept 0.10).
# Step 2: same model with a random intercept per site (glmmTMB; lme4 as a cross-check).
# ICC on the latent logistic scale: s2 / (s2 + pi^2/3).
# Output: engine/centers/truth_setB.json
suppressMessages({library(LAGOtrials); library(glmmTMB); library(lme4); library(jsonlite)})
data(BB_data)
d <- as.data.frame(BB_data)
d <- d[complete.cases(d[, c("pp3_oxytocin_mother", "coach3", "launch_duration", "birth_volume_100", "site_name")]), ]
cat("rows used:", nrow(d), " sites:", length(unique(d$site_name)), "\n")

f0 <- glm(pp3_oxytocin_mother ~ coach3 + launch_duration + birth_volume_100, data = d, family = binomial)
ci0 <- suppressMessages(confint.default(f0))
cat("\nOrdinary logistic (as in [B] Table 4):\n")
print(round(cbind(coef = coef(f0), OR = exp(coef(f0)), lo = exp(ci0[, 1]), hi = exp(ci0[, 2])), 3))

f1 <- glmmTMB(pp3_oxytocin_mother ~ coach3 + launch_duration + birth_volume_100 + (1 | site_name),
              data = d, family = binomial)
b1 <- fixef(f1)$cond
s2 <- as.numeric(VarCorr(f1)$cond$site_name[1, 1])
icc <- s2 / (s2 + pi^2 / 3)
cat("\nRandom-intercept logistic (glmmTMB):\n")
print(round(cbind(coef = b1, OR = exp(b1)), 3))
cat("site SD:", round(sqrt(s2), 3), " ICC (latent):", round(icc, 4), "\n")

f2 <- glmer(pp3_oxytocin_mother ~ coach3 + launch_duration + birth_volume_100 + (1 | site_name),
            data = d, family = binomial, nAGQ = 1)
s2b <- as.numeric(VarCorr(f2)$site_name[1, 1])
cat("lme4 check: coefs", round(fixef(f2), 3), " site SD", round(sqrt(s2b), 3),
    " ICC", round(s2b / (s2b + pi^2 / 3), 4), "\n")

site_z <- tapply(d$birth_volume_100, d$site_name, function(v) v[1])
cat("site birth_volume_100: mean", round(mean(site_z), 3), " sd", round(sd(site_z), 3),
    " range", round(range(site_z), 2), "\n")

out <- list(
  source = "LAGOtrials 1.2.0 BB_data; outcome pp3_oxytocin_mother; model logit p = b0 + b_c*coach3 + b_l*launch_duration + b_z*birth_volume_100 (+ site intercept)",
  n_rows = nrow(d), n_sites = length(site_z),
  glm = list(coef = as.list(coef(f0)), OR = as.list(exp(coef(f0))),
             OR_lo = as.list(exp(ci0[, 1])), OR_hi = as.list(exp(ci0[, 2]))),
  glmm = list(coef = as.list(b1), site_sd = sqrt(s2), icc = icc,
              lme4_coef = as.list(fixef(f2)), lme4_icc = s2b / (s2b + pi^2 / 3)),
  z_mean = mean(site_z), z_sd = sd(site_z),
  per_visit_logOR_glm = unname(coef(f0)["coach3"]) / 3,
  per_visit_logOR_glmm = unname(b1["coach3"]) / 3,
  paper_check = list(OR_coach3 = 1.08, OR_launch = 2.79, intercept = 0.10, source = "Table 4 of the paper"),
  icc_check_values = c(0.02, 0.10)
)
write_json(out, "engine/centers/truth_setB.json", auto_unbox = TRUE, digits = 10, pretty = TRUE)
cat("wrote engine/centers/truth_setB.json\n")
