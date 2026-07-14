library(ANSM5)
library(dplyr)

# Conover test for equality of variance #
# Subset each unique combination of adh_comb, morphospace_type and radius, then perform test between homo and hetero samples of any given adh_comb

sm_topo <- read.csv("/home/adminc/Documents/admin_cc3d/Output/tda_same_mean/resultados_topologicos_same_mean/simplices.csv")

ADH_COMB_VAR <- unique(sm_topo$adh_comb)
print(ADH_COMB_VAR)
TEST_VAR <- colnames(sm_topo)[6:ncol(sm_topo)]
print(TEST_VAR)

results <- list()

for (a in ADH_COMB_VAR) {
  sub_a <- sm_topo[sm_topo$adh_comb == a, ]
  RAD <- unique(sub_a$radius)
  for (r in RAD) {
    adh_homo <- sub_a[(sub_a$morphospace_type == "homo") & (sub_a$radius == r), ]
    adh_hetero <- sub_a[(sub_a$morphospace_type == "hetero") & (sub_a$radius == r), ]
    for (t in TEST_VAR) {
      homo_var <- unlist(adh_homo[t])
      hetero_var <- unlist(adh_hetero[t])
      stat_test <- conover(homo_var, hetero_var, alternative = "less")
      results[[length(results) + 1]] <- list(
        adh_comb = a,
        radius = r,
        tested_var = t,
        t_stat  = stat_test$pval.mc.stat,
        p_value = stat_test$pval.mc,
        mc_nsims = stat_test$nsims.mc
      )
      print(length(results))
    }
  }
}

results_df <- dplyr::bind_rows(results)

assign_category <- function(p) {
  if (p <= 0.01) {
    return("≤ 0.01")
  } else if (p <= 0.05) {
    return("0.01 < p ≤ 0.05")
  } else {
    return("> 0.05")
  }
}
results_df$significance <- sapply(results_df$p_value, assign_category)
print(results_df)

write.csv(results_df, "/home/adminc/Documents/admin_cc3d/Figures/stats/samemean_topo/conover_results.csv", row.names = FALSE)
