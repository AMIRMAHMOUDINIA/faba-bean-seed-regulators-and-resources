from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def test_outputs_exist():
    for rel in ["results/regulator_heatmap.png", "results/developmental_trajectory_plot.png", "results/candidate_shortlist_table.csv", "data/resources/public_resources.csv"]:
        path = ROOT / rel
        assert path.exists()
        assert path.stat().st_size > 0
