# Conover (homo vs hetero) por grupo, EN SERIE, con lectura eficiente en memoria.
# Uso:  Rscript Conover_samemean_birthdeath_serial.r
suppressPackageStartupMessages({
  library(ANSM5)
  library(data.table)
})

# ============================== CONFIG ==============================
BASE_DIR    <- "/home/adminc/Documents/admin_cc3d"
INPUT_CSV   <- file.path(BASE_DIR, "Output/tda_same_mean/5x5x5/bettifrombd.csv")
OUTPUT_DIR  <- file.path(BASE_DIR, "Figures/stats/5_samemean_topo_bd/5x5x5")
OUTPUT_CSV  <- file.path(OUTPUT_DIR, "conover_results.csv")

GROUP_COLS  <- c("adh_comb", "celltype", "dimension", "radius")
VALUE_COLS  <- c("morphospace_type", "Betti")
ALTERNATIVE <- "less"

SEED           <- NULL     # NULL = sin semilla (como el script original); numero = reproducible
PROGRESS_EVERY <- 1000     # imprime progreso y ETA cada N grupos
# ====================================================================

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (!is.null(SEED)) set.seed(SEED)

samemean_betti <- fread(INPUT_CSV, select = c(GROUP_COLS, VALUE_COLS))
print(head(samemean_betti))

groups <- samemean_betti[, .(
  homo   = list(Betti[morphospace_type == "homo"]),
  hetero = list(Betti[morphospace_type == "hetero"])
), by = GROUP_COLS]
rm(samemean_betti); invisible(gc())

n_groups <- nrow(groups)
cat(sprintf("Groups to test: %s\n", format(n_groups, big.mark = ",")))

or_na <- function(x) if (is.null(x)) NA_real_ else x

run_one <- function(i) {
  homo_var   <- groups$homo[[i]]
  hetero_var <- groups$hetero[[i]]
  a  <- groups$adh_comb[i]
  ct <- groups$celltype[i]
  d  <- groups$dimension[i]
  r  <- groups$radius[i]

  stat_test <- tryCatch(
    conover(homo_var, hetero_var, alternative = ALTERNATIVE),
    error = function(e) {
      message(sprintf("Skipped %s | %s | dim %s | r %s (n_homo=%d, n_hetero=%d): %s",
                      a, ct, d, r, length(homo_var), length(hetero_var), conditionMessage(e)))
      NULL
    }
  )
  if (is.null(stat_test)) return(NULL)

  list(
    adh_comb  = a,
    celltype  = ct,
    dimension = d,
    radius    = r,
    n_homo    = length(homo_var),
    n_hetero  = length(hetero_var),
    n_unique  = length(unique(c(homo_var, hetero_var))),  # 1 => todos los valores iguales
    t_stat    = or_na(stat_test$pval.mc.stat),
    p_value   = or_na(stat_test$pval.mc),
    mc_nsims  = or_na(stat_test$nsims.mc)
  )
}

results <- vector("list", n_groups)
t_start <- proc.time()[["elapsed"]]
for (i in seq_len(n_groups)) {
  results[i] <- list(run_one(i))
  if (i %% PROGRESS_EVERY == 0) {
    el  <- proc.time()[["elapsed"]] - t_start
    eta <- el / i * (n_groups - i)
    message(sprintf("[%s] %d/%d (%.1f%%) | transcurrido %.1f min | ETA %.1f min",
                    format(Sys.time(), "%H:%M:%S"), i, n_groups, 100 * i / n_groups,
                    el / 60, eta / 60))
  }
}

results_df <- rbindlist(results[!vapply(results, is.null, logical(1))])

results_df[, significance := fcase(
  is.na(p_value),  NA_character_,
  p_value <= 0.01, "\u2264 0.01",
  p_value <= 0.05, "0.01 < p \u2264 0.05",
  default = "> 0.05"
)]

print(results_df)
cat(sprintf("Tested: %d | skipped: %d | NaN p-values: %d\n",
            nrow(results_df), n_groups - nrow(results_df), sum(is.na(results_df$p_value))))

fwrite(results_df, OUTPUT_CSV)
