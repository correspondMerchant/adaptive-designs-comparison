## rec_rows_2d_v6.R -- V6: first step of the recommendation, unchanged.
## Header of the file it was copied from:
## rec_rows_2d_v3.R -- the recommendation inputs of the two-drug set in the form of, one row
## per cell, from out/cell_2d_v3.csv and out/paired_2d_v3.csv: eligible designs, best, recommended (best + eligible
## designs whose paired 95% interval of the difference from the best lies above -0.03), listed with fewer decision
## meetings first; "better than the fixed design" (lower bound of the paired 95% interval above 0); and whether the
## recommendation changes when the limit moves from 0.10 to 0.05 or 0.20 (flag). If the fixed design is not eligible
## and no design is, the row reads "no design keeps false selection near the limit at this size" with the smallest
## held-out false selection reached and by which design. The fixed-design sample size with the same primary score
## (section 4) needs the fixed design at N 60-300 and is not available with two cells (N 100, 200); the row gives the
## fixed design's primary score at both N instead.
## Output out/rec_rows_2d_v3.csv. Usage: Rscript --no-init-file two_drugs/v3/rec_rows_2d_v3.R
## V4: copy reading out/cell_2d_v4<tag>.csv, out/paired_2d_v4<tag>.csv of two_drugs/v4 (summarize_2d_v4.R) and
## writing out/rec_rows_2d_v4<tag>.csv. Usage: Rscript --no-init-file two_drugs/v4/rec_rows_2d_v4.R tag=_x
## V5: copy of rec_rows_2d_v4.R reading out/cell_2d_v5<tag>.csv, out/paired_2d_v5<tag>.csv of two_drugs/v5
## (summarize_2d_v5.R) and writing out/rec_rows_2d_v5<tag>.csv; the rule is unchanged (step 1: eligible designs, best
## and recommended; step 2: better than the fixed design, gain of the best, change with the limit).
## Usage: Rscript --no-init-file two_drugs/v5/rec_rows_2d_v5.R tag=_x
source("two_drugs/v6/lib_2d_v6.R")
tag <- sub("^tag=", "", c(grep("^tag=", commandArgs(TRUE), value = TRUE), "tag=")[1])
cw <- read.csv(file.path(OUT6, paste0("cell_2d_v6", tag, ".csv")), stringsAsFactors = FALSE)
pd <- read.csv(file.path(OUT6, paste0("paired_2d_v6", tag, ".csv")), stringsAsFactors = FALSE)
NAMES <- c(factorial = "factorial 3x3", factorial5 = "factorial 5x5", stagewise = "stagewise", ewoc2 = "ewoc2", cei = "cei")
tc <- cw[cw$kind == "tuned", ]
rec_of <- function(cid) {
  x <- tc[tc$cell_id == cid, ]
  r <- x[x$recommended, ]; r <- r[order(r$meetings, -r$primary), ]
  paste(NAMES[r$rule], collapse = "; ")
}
out <- list()
for (cid in unique(tc$cell_id)) {
  x <- tc[tc$cell_id == cid, ]; N <- x$N[1]; lim <- x$lim[1]
  el <- x[x$eligible, ]
  best <- if (nrow(el)) el$rule[which.max(el$primary)] else NA
  fx <- x[x$rule == "factorial", ]
  rec <- rec_of(cid)
  if (!nrow(el)) {
    j <- which.min(x$max_false_held)
    rec <- sprintf("no design keeps false selection near the limit at this size (smallest held-out false selection %.3f, %s)",
                   x$max_false_held[j], NAMES[x$rule[j]])
  }
  btf <- x$rule[!is.na(x$better_than_fixed) & x$better_than_fixed & x$eligible]
  gain <- pd[pd$cell_id == cid & pd$kind == "tuned" & pd$vs == "fixed" & pd$measure == "primary" & pd$rule == best, ]
  base <- sub("_0(05|10|20)$", "", cid)
  others <- vapply(c("005", "020"), function(s) { k <- paste0(base, "_", s); if (k %in% tc$cell_id) rec_of(k) else NA_character_ }, "")
  flip <- if (lim == 0.10) any(!is.na(others) & others != rec) else NA
  out[[length(out) + 1]] <- data.frame(cell_id = cid, N = N, lim = lim, eligible = paste(NAMES[el$rule], collapse = "; "),
    best = if (is.na(best)) "none" else NAMES[best], best_primary = if (is.na(best)) NA else max(el$primary),
    recommended = rec, better_than_fixed = paste(NAMES[btf], collapse = "; "),
    gain_best_vs_fixed = if (nrow(gain)) gain$d else NA, gain_lo95 = if (nrow(gain)) gain$lo95 else NA,
    gain_hi95 = if (nrow(gain)) gain$hi95 else NA, fixed_primary = fx$primary, fixed_eligible = fx$eligible,
    fixed_heldF = fx$max_false_held, rec_lim_005 = others[1], rec_lim_020 = others[2], flips_with_limit = flip,
    stringsAsFactors = FALSE)
}
rr <- do.call(rbind, out)
write.csv(rr, file.path(OUT6, paste0("rec_rows_2d_v6", tag, ".csv")), row.names = FALSE)
op <- options(width = 220); print(rr[, c("cell_id", "best", "best_primary", "recommended", "better_than_fixed", "gain_best_vs_fixed",
                                          "fixed_primary", "flips_with_limit")], row.names = FALSE, digits = 3)
cat(sprintf("REC_ROWS_2D_V6%s cells=%d\n", tag, nrow(rr)))
