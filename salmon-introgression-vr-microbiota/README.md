# Domestication reduces seasonal metabolic plasticity and alters gut microbiota in Atlantic salmon

Analysis code for: [Author names], [Journal — under review]

---

## Overview

Fry of four origins spanning a domestication gradient (wild, W; hybrid wild-female × farmed-male, HWF; hybrid farmed-female × wild-male, HFF; farmed, F) were released into the Srahrevagh River, Ireland, as part of a field-based common garden experiment. Ventilation rate and gut bacterial community composition were characterised at four timepoints across one annual cycle.

---

## Data

Download all data files from **https://doi.org/10.5281/zenodo.21428869** and place them as follows:

```
data/raw/
├── Meta_VR.csv
├── asv_table_trimmed.csv
├── taxonomy_table_trimmed.csv
└── ASV_sequences_trimmed.csv

data/processed/
└── ps_gut_final.rds
```

Raw 16S sequences are deposited in NCBI SRA under accession number PRJNA1470682.

---

## How to run

Install required packages:

```r
install.packages(c(
  "tidyverse", "patchwork", "ggrepel", "ggnewscale",
  "ggh4x", "ggdist", "vegan", "car", "emmeans",
  "gt", "svglite", "effectsize"
))

if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("phyloseq", "decontam", "Maaslin2"))
```

Run scripts in order:

```r
source("R/00_setup.R")       # Packages, palettes, themes, functions
source("R/01_VR_analysis.R") # VR models, figures, tables
source("R/02_QC.R")          # Phyloseq construction, decontamination, filtering
source("R/03_community.R")   # Alpha diversity, beta diversity, water-gut overlap
source("R/04_maaslin2.R")    # Differential abundance analysis
```

All figures and tables are saved to `outputs/figures/` and `outputs/tables/`.

---

## Citation

[Add once published]

## Contact

Patrick Schaal; patrick.schaal@uksh.de; Institute of Medical Microbiology, University of Luebeck, Germany

## License

Code: MIT License
Data: available for research use; please cite the manuscript if used.
