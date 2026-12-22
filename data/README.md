# Data

The data is not stored in git. `python download_data.py` downloads it from Zenodo: [10.5281/zenodo.25342883](https://doi.org/10.5281/zenodo.25342883).

| Archive | Size | Unpacks to | Needed for |
|---|---|---|---|
| `simulations` | 76 MB | `simulations/`, `processed/simulations/` | figures |
| `experimental` | 91 MB | `processed/experimental/` | figures |
| `raw-experimental` | 314 MB | `raw_experimental/` (2 GB) | redoing the experimental processing |

Areas in the tables are in voxels. One voxel is 0.3 µm wide, so multiply by 0.09 for µm².

## `simulations/<condition>/<rule>/`

The last time point (36 h) of each simulation, as written by ARCADE: one `CELLS.json` and one `LOCATIONS.json` per seed. Cell types (`pop`) are 1 = neuroblast (NB), 2 = ganglion mother cell (GMC), 3 = neuron. Conditions are listed in `../simulation_setup_files/simulations.csv`.

The rule has two parts:

- `vcv0` or `vcv1`: the volume at which an NB divides is fixed (`vcv0`) or a multiple of its volume at birth with a fixed minimum (`vcv1`).
- `noreg`, `nb_abm` or `vol_abm`: growth is unregulated, NB growth is slowed by contact with other NBs, or NB and GMC growth scale with cell volume.

## `processed/simulations/metrics.csv`

One row per simulation: counts and areas of each cell type, the fraction of the NB perimeter that faces empty space rather than another cell, including another NB (`nb_exposed_fraction`), and whether all NBs touch, directly or through other NBs (`nbs_connected`, `n_nb_groups`). Progeny are GMCs and neurons.

## `raw_experimental/<genotype>/`

Surface meshes (`.wrl`) exported from segmented images, three per brain lobe: lineages, Dpn⁺ nuclei (NBs) and Pros⁺ nuclei (progeny). Genotypes are `wt` and `mudmut` (*mud* mutant).

## `processed/experimental/`

- `metrics.csv`: one row per lineage, with the same columns as the simulations. `nbs_connected` is measured differently: NBs count as neighbors when their Dpn⁺ nuclei are at most 5 µm apart in 3D, because nuclei are smaller than cells. `nb_exposed_fraction` skips sides shared by two NBs, because the grids do not separate NBs; this only affects *mud* lineages, whose experimental values are not used in the paper. `lineage_id` is the number shown in the figures.
- `wt_grids.npz`, `mudmut_grids.npz`: each lineage drawn on a 200 × 200 grid, with one layer for NBs and one for progeny. `grid_row` in the table gives the position.
- `lineages/`: the meshes, outline, cell centers and projection plane of each lineage.
- `rejected_lineages.csv`: lineages that were not used, and why.
