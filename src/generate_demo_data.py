from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"/"demo"; RESOURCES=ROOT/"data"/"resources"
DATA.mkdir(parents=True, exist_ok=True); RESOURCES.mkdir(parents=True, exist_ok=True)
rng=np.random.default_rng(77)
stages=["early_embryo","cotyledon_expansion","storage_accumulation","maturation","desiccation"]
genes=["VfLEC1_demo","VfABI3_demo","VfFUS3_demo","VfWRI1_demo","VfNAC_seed_demo","VfSWEET_storage_demo","VfAAP_transport_demo","VfVICILIN_demo","VfLEGUMIN_demo","VfOLEOSIN_demo","VfLEA_demo","VfVPE_demo","VfTT8_seedcoat_demo","VfMYB_flavonoid_demo"]
base={g:np.array([.5,1.2,2.0,1.8,.9]) for g in genes}
base["VfLEC1_demo"]=np.array([3.2,2.6,1.3,.7,.4]); base["VfABI3_demo"]=np.array([.9,1.4,2.4,3.4,2.7]); base["VfWRI1_demo"]=np.array([.8,1.8,3,2,1]); base["VfVICILIN_demo"]=np.array([.2,.8,2.6,3.5,2.9]); base["VfLEGUMIN_demo"]=np.array([.2,.7,2.8,3.7,3.1]); base["VfLEA_demo"]=np.array([.1,.3,.8,2.8,4.2]); base["VfMYB_flavonoid_demo"]=np.array([1.2,2.4,1.8,.9,.5])
rows=[]
for si,stage in enumerate(stages):
    for rep in range(1,5):
        for gene in genes:
            rows.append({"sample_id":f"{stage}_rep{rep}","stage":stage,"replicate":rep,"gene_id":gene,"expression_tpm_demo":round(max(0,base[gene][si]+rng.normal(0,.22)),4),"data_status":"synthetic_demo"})
pd.DataFrame(rows).to_csv(DATA/"seed_expression_demo.csv",index=False)
pd.DataFrame([
{"resource_name":"Faba bean genome paper","resource_type":"reference genome publication","url":"https://www.nature.com/articles/s41586-023-05791-5","why_useful":"Genome context for candidate mapping.","workflow_use":"Background reading."},
{"resource_name":"NCBI Hedin2 assembly","resource_type":"genome assembly record","url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_948472305.1/","why_useful":"Assembly metadata and accession tracking.","workflow_use":"Version anchor."},
{"resource_name":"Ensembl Plants Vicia faba","resource_type":"genome browser","url":"https://plants.ensembl.org/Vicia_faba/Info/Index","why_useful":"Gene annotation lookup.","workflow_use":"Candidate checks."},
{"resource_name":"Phytozome Vicia faba","resource_type":"plant genomics portal","url":"https://phytozome-next.jgi.doe.gov/info/Vfaba_v1_1","why_useful":"Comparative genomics and gene families.","workflow_use":"Orthology reading."},
{"resource_name":"LegumeInfo Vicia faba","resource_type":"legume genomics directory","url":"https://data.legumeinfo.org/Vicia/faba/genomes/","why_useful":"Legume-focused genome resources.","workflow_use":"Cross-legume context."},
{"resource_name":"PulseDB Vicia faba","resource_type":"crop genome resource","url":"https://www.pulsedb.org/Analysis/3162712","why_useful":"Annotation and browser links.","workflow_use":"Candidate annotation."}
]).to_csv(RESOURCES/"public_resources.csv",index=False)
pd.DataFrame([
{"marker_id":"Vf_marker_001","chromosome":"chr1","position_bp":12850000,"trait":"seed protein content","nearest_candidate":"VfWRI1_demo","marker_support_score":.78},
{"marker_id":"Vf_marker_002","chromosome":"chr2","position_bp":88210000,"trait":"seed weight","nearest_candidate":"VfSWEET_storage_demo","marker_support_score":.74},
{"marker_id":"Vf_marker_003","chromosome":"chr3","position_bp":451200000,"trait":"storage protein accumulation","nearest_candidate":"VfLEGUMIN_demo","marker_support_score":.70},
{"marker_id":"Vf_marker_004","chromosome":"chr4","position_bp":239000000,"trait":"maturation timing","nearest_candidate":"VfABI3_demo","marker_support_score":.83}
]).to_csv(DATA/"gwas_marker_demo.csv",index=False)
print(f"Wrote faba bean demo data to {DATA}")
