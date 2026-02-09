This repository contains the code and data necessary to regenerate analyses done in the keju manuscript. Note that all data has been gzipped, and before running analyses you will need to run
```
cd data
gunzip *
```

# Directory Structure
```
config/ - contains snakemake config files
notebooks/figures/ - contains jupyter notebooks to recreate paper figures
workflow/ - contains snakemake pipeline for simulations and analyses
```
