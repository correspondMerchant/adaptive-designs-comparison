## main_tables.R -- the numbers of Tables 3, 4 and 5 of the paper, from the files in results/ (base R, a few seconds).
## Usage, from the repository root: Rscript analysis/main_tables.R
## Writes output/table3.csv, table4_two_drugs.csv, table4_centers.csv and table5.csv and prints them.
## Marks: * first step of the recommendation (bold in the paper), + interval above 0 (dagger in the paper),
## ~ correct selection would qualify but the shortfall is too high (italic in the paper), s outcome model with a term for each
## stage, n.e. not eligible, - not run.
rd <- function(f) read.csv(file.path("results", f), stringsAsFactors = FALSE, colClasses = c(cell_id = "character"))
half_up <- function(x, d = 3) { r <- floor(round(abs(x) * 10^d, 6) + 0.5) / 10^d; ifelse(x < 0 & r > 0, -r, r) }
num <- function(x) formatC(half_up(x), format = "f", digits = 3)
dif <- function(x) { r <- half_up(x); paste0(ifelse(r > 0, "+", ""), formatC(r, format = "f", digits = 3)) }
with_se <- function(d, m) sprintf("%s (%s)", dif(d), num(m))
dir.create("output", showWarnings = FALSE)
show_table <- function(x, title, file) { cat("\n", title, "\n\n", sep = ""); print(x, row.names = FALSE, right = FALSE)
  write.csv(x, file.path("output", file), row.names = FALSE) }
options(width = 220)

## ---------------------------------------------------------------- Table 3: one drug
S <- rd("one_drug/summary_v6_final.csv"); P <- rd("one_drug/paired_v6_final.csv"); V <- rd("one_drug/verdict_design_final.csv")
P <- P[P$versus_rule == "F1", ]; key <- function(d) paste(d$cell_id, d$rule)
one <- c(F2 = "fixed, interim", F1L = "fixed, LAGO rule", stagewise = "LAGO, stages", threestage = "three-stage", continual = "continual",
         cobe = "correlated Beta", bsa = "stoch. approx.", bqd = "quasi-likelihood", rarlisted = "listed doses")
kinds <- S[S$rule == "F1", ]
kinds <- kinds[order(match(kinds$cell_id, sprintf("A%02d", c(1:17, 19, 18, 20:23)))), ]        # rows in the order of the paper
kinds$group <- with(kinds, ifelse(n_levels == 10, "10 dose levels", ifelse(tox_ratio != 1, "toxicity seen early", ifelse(lim != 0.10,
  sprintf("limit %.2f", lim), ifelse(policy == "pause", "enrollment paused", "enrollment continues")))))
mark3 <- function(id, r, txt) { v <- V[key(V) == paste(id, r), ]; paste0(txt, if (v$step1) "*", if (isTRUE(v$better)) "+") }
T3 <- data.frame(kind = kinds$cell_id, group = kinds$group, patients = kinds$N, delay = kinds$ratio,
                 "fixed design" = mapply(function(id, x) mark3(id, "F1", num(x)), kinds$cell_id, kinds$primary), check.names = FALSE)
for (r in names(one)) T3[[one[[r]]]] <- vapply(kinds$cell_id, function(id) { k <- paste(id, r)
  if (!k %in% key(S)) return("-"); if (!V$eligible[key(V) == k]) return("n.e."); mark3(id, r, dif(P$d_primary[key(P) == k])) }, "")
show_table(T3, "Table 3. One drug: correct selection of the fixed design, difference of each other design from it", "table3.csv")

## ---------------------------------------------------------------- Table 4: two drugs and centers
D <- rd("two_drugs/d2_2d_v6.csv"); C <- rd("two_drugs/cell_2d_v6.csv"); C <- C[C$kind == "tuned", ]; R <- rd("two_drugs/rec_2d_v6.csv")
two <- c(factorial5 = "fixed 5 by 5", stagewise = "LAGO, stages", ewoc2 = "Jimenez, Tighiouart", cei = "Willard et al.")
step1 <- setNames(strsplit(R$step1, "; "), R$cell_id); id2 <- c("T100_010", "T100_005", "T100_020", "T200_010", "T200_005", "T200_020")
T4a <- do.call(rbind, lapply(id2, function(id) { f <- C[C$cell_id == id & C$rule == "factorial", ]
  o <- data.frame(kind = id, patients = f$N, limit = f$lim, "fixed 3 by 3" = paste0(num(f$primary), if ("factorial" %in% step1[[id]]) "*"), check.names = FALSE)
  for (r in names(two)) { q <- D[D$cell_id == id & D$rule == r & D$vs == "factorial", ]
    o[[two[[r]]]] <- if (!q$eligible) "n.e." else paste0(dif(q$d), if (r %in% step1[[id]]) "*", if (q$lo > 0) "+") }
  o }))
show_table(T4a, "Table 4, upper part. Two drugs: difference from the fixed 3 by 3 factorial", "table4_two_drugs.csv")

Q <- rd("centers/verdicts_centers_v6.csv"); Q <- Q[Q$lim == 0.10, ]
cen <- c(B2L = "factorial, LAGO rule", B2m = "screening, roll-out", B3 = "LAGO, 3 stages", `B3-2` = "LAGO, 2 stages", B1 = "fixed package",
         B5 = "listed packages", B5s = "second list")
idc <- c("B_main_icc0.020", "B_main_icc0.100", "B_main_icc0.362", "B_large_icc0.020", "B_large_icc0.100", "B_large_icc0.362")
mark4 <- function(q, txt) paste0(txt, if (isTRUE(q$recommended)) "*", if (isTRUE(q$tradeoff)) "~", if (isTRUE(q$better)) "+", if (identical(q$stage_term, "yes")) "s")
T4b <- do.call(rbind, lapply(idc, function(id) { q <- Q[Q$cell_id == id, ]; f <- q[q$rule == "B2", ]
  o <- data.frame(kind = id, centers = f$centers, icc = f$icc, "fixed factorial" = mark4(f, num(f$primary)), check.names = FALSE)
  for (r in names(cen)) { x <- q[q$rule == r, ]; o[[cen[[r]]]] <- if (!nrow(x)) "-" else mark4(x, dif(x$d_B2)) }
  b <- q[q$cand & q$eligible, ]; b <- b[which.max(b$primary), ]
  o[["shortfall fixed"]] <- num(f$shortfall); o[["shortfall best"]] <- sprintf("%s (%s)", num(b$shortfall), b$rule); o }))
show_table(T4b, "Table 4, lower part. Center trials: difference from the fixed factorial design", "table4_centers.csv")

## ---------------------------------------------------------------- Table 5: recommendation, one row for each of the 35 kinds of trial
ADA <- setdiff(names(one), c("F2", "F1L")); K <- rd("one_drug/verdict_kind_final.csv")
label <- c(F1 = "fixed design", one, factorial = "fixed 3 by 3", two, B2 = "fixed factorial", cen)
names_of <- function(x) paste(label[x], collapse = " or ")
r1 <- lapply(K$cell_id, function(id) { v <- V[V$cell_id == id & V$rule %in% ADA & V$eligible, ]; b <- v[which.max(v$primary), ]
  rec <- strsplit(K$recommended[K$cell_id == id], "+", fixed = TRUE)[[1]]
  data.frame(type = "one drug", kind = id, recommended = names_of(rec), adaptive = any(rec %in% ADA), "better designs" = names_of(strsplit(K$better[K$cell_id == id], "+", fixed = TRUE)[[1]]),
    "best eligible adaptive design" = if (nrow(b)) label[[b$rule]] else "none", "difference from the fixed design" = if (nrow(b)) with_se(b$d_F1, b$mcse_F1) else "", check.names = FALSE) })
r2 <- lapply(id2, function(id) { rec <- R$final[R$cell_id == id]; a <- strsplit(R$eligible_adaptive[R$cell_id == id], "; ")[[1]]
  b <- if (rec %in% names(two)[-1]) rec else a[which.max(C$primary[match(paste(id, a), paste(C$cell_id, C$rule))])]
  d <- function(vs) { q <- D[D$cell_id == id & D$rule == b & D$vs == vs, ]; with_se(q$d, q$mcse) }
  data.frame(type = "two drugs", kind = id, recommended = names_of(rec), adaptive = rec %in% names(two)[-1], "better designs" = if (R$better[R$cell_id == id] == "none") "" else names_of(R$better[R$cell_id == id]),
    "best eligible adaptive design" = label[[b]], "difference from the fixed design" = sprintf("%s, from the 5 by 5: %s", d("factorial"), d("factorial5")), check.names = FALSE) })
r3 <- lapply(idc, function(id) { q <- Q[Q$cell_id == id, ]; rec <- q$rule[q$final]; a <- q[q$rule %in% c("B2m", "B3", "B3-2") & q$eligible, ]; b <- a[which.max(a$primary), ]
  data.frame(type = "centers", kind = id, recommended = names_of(rec), adaptive = any(rec %in% c("B2m", "B3", "B3-2")), "better designs" = names_of(q$rule[q$better]),
    "best eligible adaptive design" = label[[b$rule]], "difference from the fixed design" = with_se(b$d_B2, b$m_B2), check.names = FALSE) })
T5 <- do.call(rbind, c(r1, r2, r3))
show_table(T5, "Table 5. Recommended design in each kind of trial (the paper joins kinds with the same recommendation)", "table5.csv")
n <- tapply(T5$adaptive, factor(T5$type, c("one drug", "two drugs", "centers")), sum); N <- table(factor(T5$type, names(n)))
cat(sprintf("\nAn adaptive design is better than every fixed design and recommended in %d of %d kinds of trial (%s). A fixed design is recommended in %d.\n",
            sum(n), nrow(T5), paste(sprintf("%s %d of %d", names(n), n, N), collapse = ", "), sum(!T5$adaptive)))
stopifnot(identical(T5$adaptive, T5[["better designs"]] != ""))
