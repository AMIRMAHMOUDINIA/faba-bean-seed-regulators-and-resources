from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
def test_schema():
    df = pd.read_csv(ROOT / "data/demo/seed_expression_demo.csv")
    assert {"sample_id", "stage", "replicate", "gene_id", "expression_tpm_demo"}.issubset(df.columns)
def test_resource_file_is_separate():
    assert (ROOT / "data/resources/public_resources.csv").exists()
