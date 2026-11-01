# Conover (homo vs hetero) por grupo, en PARALELO dentro de un nodo del cluster.
# Uso (lo llama run_conover_5x5x5.slurm):  Rscript Conover_samemean_birthdeath_5x5x5_hpc.r
suppressPackageStartupMessages({
  library(ANSM5)
  library(data.table)
  library(parallel)
})

# ============================== CONFIG ==============================
# Cada valor puede sobreescribirse con una variable de entorno (las pone el .slurm).
INPUT_CSV  <- Sys.getenv("CONOVER_INPUT",  "/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/5x5x5/bettifrombd_05radii_rmax.csv")
OUTPUT_DIR <- Sys.getenv("CONOVER_OUTDIR", "/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/5x5x5/radii0_5_rmax/conover_results")

GROUP_COLS  <- c("adh_comb", "celltype", "dimension", "radius")
VALUE_COLS  <- c("morphospace_type", "Betti")
ALTERNATIVE <- "less"                      # H1: varianza homo < varianza hetero

N_CORES     <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))  # lo que Slurm te asigno
CHUNK_SIZE  <- 250L                        # grupos por bloque (reparto dinamico entre cores)
SEED        <- 42L                         # semilla del Monte Carlo (reproducible)
MAX_GROUPS  <- as.integer(Sys.getenv("CONOVER_MAX_GROUPS", "0"))   # 0 = todos; >0 = prueba rapida
# ====================================================================

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUTPUT_CSV <- file.path(OUTPUT_DIR,
                        if (MAX_GROUPS > 0) "conover_results_TEST.csv" else "conover_results.csv")

cat(sprintf("[%s] Inicio | cores: %d | entrada: %s\n", format(Sys.time(), "%H:%M:%S"), N_CORES, INPUT_CSV))
t_all <- proc.time()[["elapsed"]]

samemean_betti <- fread(INPUT_CSV, select = c(GROUP_COLS, VALUE_COLS), nThread = N_CORES)
cat(sprintf("Filas leidas: %s\n", format(nrow(samemean_betti), big.mark = ",")))

groups <- samemean_betti[, .(
  homo   = list(Betti[morphospace_type == "homo"]),
  hetero = list(Betti[morphospace_type == "hetero"])
), by = GROUP_COLS]
rm(samemean_betti); invisible(gc())

if (MAX_GROUPS > 0) groups <- groups[seq_len(min(MAX_GROUPS, nrow(groups)))]
n_groups <- nrow(groups)
cat(sprintf("Grupos a probar: %s\n", format(n_groups, big.mark = ",")))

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

# Se reparten bloques de CHUNK_SIZE grupos; cada core toma el siguiente bloque libre.
# (Asi los cores E, mas lentos, no frenan a los P.)
chunks   <- split(seq_len(n_groups), ceiling(seq_len(n_groups) / CHUNK_SIZE))
n_chunks <- length(chunks)

run_chunk <- function(k) {
  out <- lapply(chunks[[k]], run_one)
  message(sprintf("[%s] bloque %d/%d listo", format(Sys.time(), "%H:%M:%S"), k, n_chunks))
  out
}

RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)
chunk_res <- mclapply(seq_len(n_chunks), run_chunk,
                      mc.cores = N_CORES, mc.preschedule = FALSE, mc.set.seed = TRUE)

# Si algun proceso murio (p. ej. falta de memoria), mclapply devuelve un "try-error"
failed <- vapply(chunk_res, function(x) inherits(x, "try-error"), logical(1))
if (any(failed)) {
  stop(sprintf("Fallaron %d bloques (%s). Revisa memoria (--mem) y el .err.",
               sum(failed), paste(which(failed), collapse = ", ")))
}

results    <- unlist(chunk_res, recursive = FALSE)
results_df <- rbindlist(results[!vapply(results, is.null, logical(1))])

results_df[, significance := fcase(
  is.na(p_value),  NA_character_,
  p_value <= 0.01, "\u2264 0.01",
  p_value <= 0.05, "0.01 < p \u2264 0.05",
  default = "> 0.05"
)]

fwrite(results_df, OUTPUT_CSV)
cat(sprintf("Probados: %d | saltados: %d | p-values NaN: %d\n",
            nrow(results_df), n_groups - nrow(results_df), sum(is.na(results_df$p_value))))
cat(sprintf("Escrito: %s\n[%s] Fin | tiempo total: %.1f min\n", OUTPUT_CSV,
            format(Sys.time(), "%H:%M:%S"), (proc.time()[["elapsed"]] - t_all) / 60))
