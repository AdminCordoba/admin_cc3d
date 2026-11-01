# Benchmark: tiempo por grupo de la prueba de Conover y estimado del total
# Uso:  Rscript benchmark_conover.r [ruta/a/bettifrombd.csv]
suppressPackageStartupMessages({
  library(ANSM5)
  library(data.table)
})

# ============================== CONFIG ==============================
DEFAULT_INPUT_CSV <- "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/bettifrombd_05radii_rmax.csv"

GROUP_COLS  <- c("adh_comb", "celltype", "dimension", "radius")
VALUE_COLS  <- c("morphospace_type", "Betti")
ALTERNATIVE <- "less"

N_BENCH     <- 300                 # grupos aleatorios a medir
N_WARMUP    <- 5                   # grupos de calentamiento (no cuentan)
SEED        <- 42                  # semilla para elegir los grupos y para el Monte Carlo
CORES_TO_ESTIMATE <- c(1, 8, 14, 16)  # escenarios para estimar el tiempo en paralelo ideal
# ====================================================================

args <- commandArgs(trailingOnly = TRUE)
INPUT_CSV <- if (length(args) >= 1) args[1] else DEFAULT_INPUT_CSV
set.seed(SEED)

cat("Leyendo:", INPUT_CSV, "\n")
t_read0 <- proc.time()[["elapsed"]]
dt <- fread(INPUT_CSV, select = c(GROUP_COLS, VALUE_COLS))
cat(sprintf("Filas: %s | lectura: %.1f s\n", format(nrow(dt), big.mark = ","),
            proc.time()[["elapsed"]] - t_read0))

groups <- dt[, .(
  homo   = list(Betti[morphospace_type == "homo"]),
  hetero = list(Betti[morphospace_type == "hetero"])
), by = GROUP_COLS]
rm(dt); invisible(gc())

n_groups <- nrow(groups)
cat(sprintf("Grupos totales: %s\n", format(n_groups, big.mark = ",")))

time_one <- function(i) {
  start <- proc.time()[["elapsed"]]
  ok <- tryCatch({
    conover(groups$homo[[i]], groups$hetero[[i]], alternative = ALTERNATIVE)
    TRUE
  }, error = function(e) FALSE)
  c(elapsed = proc.time()[["elapsed"]] - start, ok = ok)
}

# Calentamiento (la primera llamada suele ser mas lenta)
invisible(lapply(sample(n_groups, N_WARMUP), time_one))

idx <- sample(n_groups, min(N_BENCH, n_groups))
cat(sprintf("Midiendo %d grupos aleatorios...\n", length(idx)))
res <- t(vapply(idx, time_one, numeric(2)))
times <- res[, "elapsed"]
n_err <- sum(res[, "ok"] == 0)

m   <- mean(times)
se  <- sd(times) / sqrt(length(times))
fmt_h <- function(sec) sprintf("%.2f h (%.0f min)", sec / 3600, sec / 60)

cat("\n=========== RESULTADOS ===========\n")
cat(sprintf("Grupos medidos: %d (con error: %d)\n", length(times), n_err))
cat(sprintf("Tiempo por grupo [s]  media: %.4f | mediana: %.4f | p90: %.4f | max: %.4f\n",
            m, median(times), quantile(times, 0.9), max(times)))

cat("\nEstimado del total (media x n_grupos), IC95% de la media:\n")
cat(sprintf("  Serial (1 core): %s   [%s - %s]\n",
            fmt_h(m * n_groups),
            fmt_h((m - 1.96 * se) * n_groups),
            fmt_h((m + 1.96 * se) * n_groups)))

cat("\nParalelo ideal (sin overhead; en la practica suma ~10-30% mas):\n")
for (k in CORES_TO_ESTIMATE[CORES_TO_ESTIMATE > 1]) {
  cat(sprintf("  %2d cores: %s\n", k, fmt_h(m * n_groups / k)))
}
