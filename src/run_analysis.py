from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"/"demo"; RESOURCES=ROOT/"data"/"resources"; RESULTS=ROOT/"results"
RESULTS.mkdir(parents=True, exist_ok=True)
stage_order=["early_embryo","cotyledon_expansion","storage_accumulation","maturation","desiccation"]
reg_like={"VfLEC1_demo","VfABI3_demo","VfFUS3_demo","VfWRI1_demo","VfNAC_seed_demo","VfTT8_seedcoat_demo","VfMYB_flavonoid_demo"}

def main():
    expr=pd.read_csv(DATA/"seed_expression_demo.csv"); markers=pd.read_csv(DATA/"gwas_marker_demo.csv"); resources=pd.read_csv(RESOURCES/"public_resources.csv")
    means=expr.groupby(["gene_id","stage"])["expression_tpm_demo"].mean().unstack("stage")[stage_order]
    means.to_csv(RESULTS/"stage_means_table.csv"); means.to_csv(RESULTS/"stage_means.csv")
    marker_support=markers.groupby("nearest_candidate")["marker_support_score"].max().to_dict()
    rows=[]
    for gene,vals in means.iterrows():
        arr=vals.to_numpy(); dyn=arr.max()-arr.min(); spec=arr.max()/(arr.mean()+1e-9); peak=vals.idxmax(); m=marker_support.get(gene,.35); reg=1 if gene in reg_like else .45
        score=.32*dyn+.23*spec+.25*m+.20*reg
        rows.append({"candidate_gene":gene,"peak_stage":peak,"dynamic_range":dyn,"stage_specificity":spec,"marker_support_score":m,"regulator_like_score":reg,"shortlist_score":score,"data_status":"synthetic_demo"})
    short=pd.DataFrame(rows).sort_values("shortlist_score",ascending=False)
    short.to_csv(RESULTS/"candidate_shortlist_table.csv",index=False); short.to_csv(RESULTS/"candidate_shortlist.csv",index=False)
    top=short.head(12)["candidate_gene"].tolist(); mat=means.loc[top]
    fig,ax=plt.subplots(figsize=(8,5)); im=ax.imshow(mat.values,aspect="auto"); ax.set_xticks(range(len(stage_order))); ax.set_xticklabels(stage_order,rotation=35,ha="right"); ax.set_yticks(range(len(mat.index))); ax.set_yticklabels(mat.index); ax.set_title("Synthetic seed-stage regulator heatmap"); fig.colorbar(im,ax=ax); fig.tight_layout(); fig.savefig(RESULTS/"regulator_heatmap.png",dpi=180); plt.close(fig)
    storage=[g for g in ["VfVICILIN_demo","VfLEGUMIN_demo","VfOLEOSIN_demo","VfSWEET_storage_demo"] if g in means.index]
    regs=[g for g in ["VfLEC1_demo","VfABI3_demo","VfWRI1_demo","VfNAC_seed_demo"] if g in means.index]
    traj=pd.DataFrame({"stage":stage_order,"storage_program_index":means.loc[storage].mean(axis=0).values,"regulator_program_index":means.loc[regs].mean(axis=0).values})
    traj.to_csv(RESULTS/"developmental_trajectory_table.csv",index=False)
    fig,ax=plt.subplots(figsize=(7,4.5)); ax.plot(traj["stage"],traj["storage_program_index"],marker="o",label="storage program"); ax.plot(traj["stage"],traj["regulator_program_index"],marker="o",label="regulator program"); ax.set_ylabel("Mean synthetic expression index"); ax.set_title("Synthetic seed-development trajectory"); ax.tick_params(axis="x",rotation=30); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(RESULTS/"developmental_trajectory_plot.png",dpi=180); fig.savefig(RESULTS/"developmental_trajectory.png",dpi=180); plt.close(fig)
    markers.merge(short,left_on="nearest_candidate",right_on="candidate_gene",how="left").to_csv(RESULTS/"marker_candidate_mapping_demo.csv",index=False)
    print(f"Wrote seed analysis outputs to {RESULTS}")
if __name__=="__main__": main()
