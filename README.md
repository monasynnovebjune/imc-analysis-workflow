# IMC Analysis Workflow
This repository demonstrates a reproducible workflow for imaging mass cytometry (IMC) data analysis in R.

The project includes data preprocessing, quality control, clustering, batch correction, spatial analysis, and visualization workflows commonly used in high-dimensional single-cell and spatial biology datasets.

## Analytical components
- Data import and preprocessing
- Quality control
- Phenograph clustering
- Harmony batch correction
- Cell population annotation
- Heatmap generation
- Cellular neighborhood analysis
- Cell-cell interaction analysis
- Spatial segregation analysis
- Statistical testing and visualization

## Main R packages
- SingleCellExperiment
- SpatialExperiment
- imcRtools
- Rphenograph
- harmony
- lisaClust
- ggplot2
- dplyr
- cytomapper


## Repository Structure
```markdown
data/      Input datasets and metadata
scripts/   R analysis scripts
figures/   Generated figures
results/   Analysis outputs
