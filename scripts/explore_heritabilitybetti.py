import pandas as pd

heritability_betti = pd.read_csv("/home/adminc/Documents/admin_cc3d/Output/tda_heritability/bettifrombd.csv")
print(heritability_betti.head())
print(heritability_betti.groupby(["adh_comb", "celltype", "morphospace_type", "cohort", "radius"]).size().eq(100).all())
print(heritability_betti.groupby(["adh_comb", "celltype", "morphospace_type", "cohort", "radius"])["sim_id"].nunique().eq(100).all())
# table = (
#     heritability_betti
#     .groupby(["adh_comb", "celltype", "morphospace_type", "cohort", "radius"])["sim_id"]
#     .unique()
#     .explode()
#     .reset_index()
#     .rename(columns={"sim_id": "sim_id"})
# )
# with pd.option_context("display.max_rows", None, "display.max_colwidth", None): print(table)

def radii_have_same_sim_ids(df):
    """For each (adh_comb, celltype, morphospace_type, cohort) group,
    check whether every radius has the same set of unique sim_id."""
    results = []
    for keys, group in df.groupby(["adh_comb", "celltype", "morphospace_type", "cohort"]):
        sim_sets = group.groupby("radius")["sim_id"].apply(set)
        # compare all radius sets to the first one
        ref = sim_sets.iloc[0]
        all_equal = all(s == ref for s in sim_sets)
        results.append({
            "adh_comb": keys[0],
            "celltype": keys[1],
            "morphospace_type": keys[2],
            "cohort": keys[3],
            "n_radii": len(sim_sets),
            "all_radii_equal": all_equal,
        })
    return pd.DataFrame(results)

summary = radii_have_same_sim_ids(heritability_betti)
print(summary.to_string())


