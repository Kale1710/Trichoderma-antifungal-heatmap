# Trichoderma antifungal activity heatmap

Reproducible analysis of dual-culture assays of 11 Trichoderma isolates against seven fungal pathogens.

## Input
`data/colony_diameters.csv` contains 252 measurements (11 isolates plus one pathogen-only control, seven pathogens, three replicates). Values were transcribed from the raw measurement cells of `Testovi antagonizma 01.04.2025.(1).xlsx`, Sheet2. The spelling Bortytis was corrected to Botrytis; zeros were retained exactly as recorded. No inoculum diameter was subtracted. The experimental meaning of zero should be confirmed by the authors before publication.

## Run
With Python 3.11 or later (tested environment: see requirements), from the repository directory:

```bash
python -m pip install -r requirements.txt
python heatmap.py
```

## Analysis
For each pathogen and isolate, compute the mean of three recorded colony diameters. Inhibition (%) = 100 × (1 − treatment mean / pathogen-only control mean). Recompute from raw measurements rather than relying on spreadsheet formulas. In particular, the original cell U49 incorrectly references I46; recalculation gives T9–Aspergillus flavus = 58.431372549%, rather than the cached 47.058823529%.

Cluster rows using SciPy hierarchical agglomerative clustering, Euclidean distance on unscaled seven-dimensional inhibition profiles, average linkage, and optimal leaf ordering. The tree is globally rotated if needed to display the higher-mean endpoint first; this does not change the clustering. Pathogen columns retain original workbook order. Values displayed to one decimal; clustering uses full precision. No significance testing is performed.

## Outputs
`output/` contains the figure (PDF, SVG, PNG, 600 dpi TIFF), full-precision inhibition matrix, mean diameters, linkage matrix and row order. The linkage matrix uses SciPy's zero-based leaf indexing (alphabetically ordered isolate names before clustering).

## Suggested manuscript methods
Growth inhibition percentages were visualized in Python using Matplotlib. Hierarchical agglomerative clustering of Trichoderma isolates was performed using SciPy with Euclidean distance, average linkage and optimal leaf ordering, based on unscaled inhibition profiles across the seven fungal pathogens. Pathogen columns were kept in their original order.

## Authors

- Andrijana Pavlović – Agrounik, Serbia
- Nikola Ðorđević – Agrounik, Serbia
- Jovana Kaljević – Agrounik, Serbia
- Milica Baloš – Agrounik, Serbia
- Predrag Milovanović – Agrounik, Serbia
- Snežana Nikola Ðorđević – Agrounik, Serbia

## Citation

If you use this code or dataset, please cite the associated
conference publication and this GitHub repository.
