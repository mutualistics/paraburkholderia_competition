# Paraburkholderia competition

Data and R scripts accompanying:

**Endosymbiotic *Paraburkholderia* with streamlined genomes are poor interspecific competitors**

Calum J. Stephenson, Elle Belperio, David C. Queller and Joan E. Strassmann

Preprint: https://doi.org/10.64898/2026.11.24.769019

## Repository contents

- `raw data/`: Raw experimental data.
- `scripts/processing/`: Data import and processing.
- `scripts/statistics/`: Statistical analyses.
- `scripts/visualisation/`: Scripts for generating main and supplementary figures.

## Running the analyses

Download the repository, extract the raw data archives and
update the data directory paths in the import scripts.
Required R packages are specified within the scripts.

### Main competition experiment

Run `START_import_comp_data.R` first.

For relative competitive performance, subsequently run
`stats_comp_AUC_EMMs.R`.

For growth trait analyses, run `K_umax_data_processing.R`
followed by `K_umax_stats.R`.

### Starting-ratio experiment

Run `starting_ratio_import.R`.

### Conditioned-supernatant experiment

Run `supernatant_import_and_stats.R`.

### Figures

The visualisation scripts are named according to their
corresponding manuscript figures. Run these in the same R
session as the relevant data processing and statistical
analysis scripts.

## Contact

Calum J. Stephenson (c.j.stephenson@wustl.edu)
