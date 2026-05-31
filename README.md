# faba-bean-seed-regulators-and-resources

![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![License: MIT](https://img.shields.io/badge/License-MIT-green)
![Data](https://img.shields.io/badge/Data-synthetic%20demo-orange)

## Why I made this

I made this repository to organize my reading around faba bean seed development and to practice a small candidate-prioritization workflow. The resource table collects useful genome, annotation, and seed-development links; the expression and marker tables are synthetic examples used to test the analysis code.

The synthetic outputs should not be read as biological findings.

## Resource map

`data/resources/public_resources.csv` collects genome, annotation, comparative genomics, and seed-development resources for faba bean. It is not exhaustive; it is a starting map for keeping useful links in one place.

## Seed-stage demo

The scripts generate a small seed-development expression table across stages and replicates. The analysis summarizes stage means, plots a developmental trajectory, builds a regulator heatmap, and creates a transparent candidate shortlist.

## Preview

![Regulator heatmap](results/regulator_heatmap.png)

![Developmental trajectory](results/developmental_trajectory_plot.png)

## Running the workflow

```bash
pip install -r requirements.txt
make reproduce
make test
```

## Outputs

- `results/stage_means_table.csv`
- `results/candidate_shortlist_table.csv`
- `results/marker_candidate_mapping_demo.csv`
- `results/regulator_heatmap.png`
- `results/developmental_trajectory_plot.png`

## Notes and limitations

The candidate genes, expression values, marker effects, and scores are simulated. The shortlist is a test of reproducible prioritization logic, not evidence for real faba bean biology.
