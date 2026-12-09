# IMC Analysis Workflow
This repository demonstrates a reproducible workflow for imaging mass cytometry (IMC) data analysis in R.

The project includes data preprocessing, quality control, clustering, batch correction, spatial analysis, and visualization workflows commonly used in high-dimensional single-cell and spatial biology datasets.

## Purpose
This repository serves as a portfolio project demonstrating reproducible analysis workflows for high-dimensional spatial biology data using R. The workflow combines data preprocessing, clustering, visualization, batch correction, and spatial analysis techniques commonly used in data science and computational biology.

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

## Analytical Workflow
### 1. Data Import and Quality Control
- Import Steinbock output files
- Load metadata
- Calculate quality control metrics
- Filter low-quality cells
- Transform expression values

### 2. Marker Selection
- Select informative markers
- Exclude segmentation and DNA channels
- Prepare data for downstream analysis

### 3. Clustering and Dimensionality Reduction
- UMAP dimensionality reduction
- Phenograph clustering
- Cluster visualization

### 4. Batch Correction
- Harmony integration
- Assessment of batch effects
- Re-clustering after correction

### 5. Cell Population Annotation
- Marker-based cell type identification
- Cluster annotation
- Cell type color mapping

### 6. Spatial Analysis
- Spatial graph construction
- Cellular neighborhood analysis
- Neighborhood composition analysis
- Cell-cell interaction analysis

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

## Example Research Questions
The workflow can be adapted to investigate questions such as:
- Which cellular populations are present within a tissue sample?
- How can cells be grouped based on shared protein expression profiles?
- Are there distinct cellular states or phenotypes within a population?
- How do cell populations differ across samples, conditions, or experimental groups?
- Can batch effects be removed while preserving biological variation?
- Which markers best characterize individual cell clusters?
- Are specific cell types enriched or depleted within particular tissue regions?
- Do certain cell populations preferentially interact with each other?
- Are there spatially organized cellular neighborhoods within the tissue?
- How does tissue architecture contribute to biological or disease-associated processes?

## Transferable Data Science Concepts
Although developed for spatial single-cell data, the workflow demonstrates several core data science techniques that are broadly applicable across domains.

Examples include:
- Clustering to identify groups with similar characteristics, analogous to customer segmentation, user profiling, or market segmentation.
- Dimensionality reduction (UMAP) to visualize high-dimensional datasets, similar to approaches used in recommendation systems, customer analytics, and anomaly detection.
- Feature selection to identify informative variables prior to modelling.
- Network and graph analysis to explore relationships between entities, similar to social network analysis and recommendation engines.
- Batch correction and data harmonization to integrate data collected from multiple sources, platforms, or time points.
- Pattern discovery and exploratory analysis to identify hidden structures within complex datasets.
- Data visualization for communicating insights from high-dimensional data.

Although the examples in this repository are derived from imaging mass cytometry data, the underlying analytical approaches are widely applicable to other domains that involve complex, high-dimensional datasets. Similar methods are used in customer segmentation, marketing analytics, recommendation systems, fraud detection, healthcare analytics, and business intelligence.

## Example Outputs
The figures below illustrate examples of outputs generated throughout the workflow.

### UMAP Clustering Before and After Batch Correction
Phenograph clustering was performed on high-dimensional single-cell data before and after Harmony batch correction.

This example demonstrates:
- Dimensionality reduction (UMAP)
- Clustering (Phenograph)
- Batch correction (Harmony)
- Visualization of high-dimensional data

![01_umap_clusters_before_harmony](01_umap_clusters_before_harmony.png)
<img width="4032" height="247" alt="image" src="https://github.com/user-attachments/assets/66f666ca-d17d-4caa-a250-03270ee73630" />



![02_umap_clusters_after_harmony](02_umap_clusters_after_harmony.png)
<img width="4032" height="258" alt="image" src="https://github.com/user-attachments/assets/d958e3cb-c061-4bfa-a49e-f0d767f47b8b" />


### Cluster Marker Expression Heatmap
Heatmaps are used to characterize cluster-specific marker expression patterns and support biological interpretation of cell populations.

This example demonstrates:
- Aggregation of single-cell expression data
- Cluster characterization
- Pattern recognition
- High-dimensional data visualization

![03_heatmap_clusters_maxscaled_k30](03_heatmap_clusters_maxscaled_k30.png)
<img width="4032" height="370" alt="image" src="https://github.com/user-attachments/assets/d41e0aee-17a6-4764-9095-cd6a86237f27" />

### Cluster Marker Expression Heatmap (Z-score Scaling)
Z-score scaling highlights relative marker enrichment and depletion across clusters, facilitating comparison of cellular phenotypes.

![04_heatmap_clusters_zscore_k30](04_heatmap_clusters_zscore_k30.png)
<img width="4032" height="424" alt="image" src="https://github.com/user-attachments/assets/ef5d2c9b-6397-48c4-96a9-ce5838593aec" />

### Cellular Neighborhood Analysis
Spatial neighborhood analysis identifies local tissue environments based on the composition of neighboring cells.

This example demonstrates:
- Spatial graph construction
- Neighborhood definition
- Spatial pattern discovery
- Tissue organization analysis
- Neighborhood composition heatmap

![05_neighborhood_heatmap_by_cell_clusters](05_neighborhood_heatmap_by_cell_clusters.png)
<img width="4032" height="331" alt="image" src="https://github.com/user-attachments/assets/ecdef8e4-260a-45d1-950c-2e8e2180083a" />

## Repository Structure
- data/: Input datasets and metadata
- scripts/: R analysis scripts
- figures/: Generated figures
- results/: Analysis outputs

## Status
Work in progress.
