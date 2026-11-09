library(ANSM5)
library(dplyr)

# Conover test for equality of variance #
# Subset each unique combination of adh_comb, morphospace_type and radius, then perform test between homo and hetero samples of any given adh_comb
samemean_betti <- read.csv("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/bettifrombd.csv")
print(head(samemean_betti))

grouped_data <- samemean_betti %>%
  group_by(adh_comb, celltype, dimension, radius) %>%
  group_split()

group_keys_df <- samemean_betti %>%
  group_by(adh_comb, celltype, dimension, radius) %>%
  group_keys()

results <- list()

for (i in seq_along(grouped_data)) {
  subset_data <- grouped_data[[i]]
  a  <- group_keys_df$adh_comb[i]
  ct <- group_keys_df$celltype[i]
  d  <- group_keys_df$dimension[i]
  r  <- group_keys_df$radius[i]

  homo_var   <- subset_data %>% filter(morphospace_type == "homo") %>% pull(Betti)
  hetero_var <- subset_data %>% filter(morphospace_type == "hetero") %>% pull(Betti)

  stat_test <- tryCatch(
    conover(homo_var, hetero_var, alternative = "less"),
    error = function(e) {
      message(sprintf("Skipped %s | %s | dim %s | r %s (n_homo=%d, n_hetero=%d): %s",
                       a, ct, d, r, length(homo_var), length(hetero_var), conditionMessage(e)))
      NULL
    }
  )

  if (is.null(stat_test)) next

  results[[length(results) + 1]] <- list(
    adh_comb  = a,
    celltype  = ct,
    dimension = d,
    radius    = r,
    n_homo    = length(homo_var),
    n_hetero  = length(hetero_var),
    t_stat    = stat_test$pval.mc.stat,
    p_value   = stat_test$pval.mc,
    mc_nsims  = stat_test$nsims.mc
  )
}

results_df <- dplyr::bind_rows(results)

results_df <- results_df %>%
  mutate(significance = case_when(
    is.na(p_value)   ~ NA_character_,
    p_value <= 0.01  ~ "≤ 0.01",
    p_value <= 0.05  ~ "0.01 < p ≤ 0.05",
    TRUE              ~ "> 0.05"
  ))

print(results_df)

write.csv(results_df, "/home/adminc/Documents/admin_cc3d/Figures/stats/5_samemean_topo_bd/conover_results.csv", row.names = FALSE)
