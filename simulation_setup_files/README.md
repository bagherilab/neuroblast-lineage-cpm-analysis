# Simulation setups

Each `.xml` file is one ARCADE setup: one set of rules, run with 50 random seeds (1 to 50). The folders follow the figures in the paper. A setup used in several figures is stored once, in the first figure that uses it.

| Folder | Contents |
|---|---|
| `fig1/` | WT |
| `fig2/` | WT with a changing apical axis or more variable division orientation |
| `fig3/` | WT with other rules for NB identity and other division offsets |
| `fig4/` | No setups: reuses Figures 1 to 3 |
| `fig5/` | *mud* mutant without growth regulation |
| `fig6/` | *mud* mutant under each growth rule and division threshold |
| `fig7/` | *mud* mutant with different NB adhesion and apical axis reorientation |
| `figS/` | Simulations used only in the supplement or text |
| `initial_cells/` | The starting cell for each size of simulation space |

`simulations.csv` lists every simulation: the figure and panels that use it, its setup file, its starting cell and its output folder. Simulations marked `no` under `shown` were run but not plotted.

## File names

Files are named `<condition>_<rule>.xml`, for example `wt_divMean0Stdev8_reorientMean0Stdev30_vcv1_noreg.xml`. Angles are in degrees.

| Part | Meaning |
|---|---|
| `wt`, `mudmut` | genotype |
| `divMean0Stdev8` | division plane angle relative to the apical axis: mean 0, SD 8 |
| `reorientMean5Stdev0` | rotation of the apical axis at each division: mean 5, SD 0 |
| `reorientStdev30` | the same with mean 0 |
| `rotMean0Stdev30` | rotation of a new NB's apical axis after a symmetric division |
| `yoffset50` | division plane 50% of the way from the apical to the basal end (93% if not given). Growth rates and target volumes are recalibrated for each offset |
| `apicalgmc`, `randomnb` | the basal daughter, or a random one, stays an NB (the apical daughter if not given) |
| `adh40` | contact energy J between NBs; lower is stickier (50 if not given) |
| `sizerule` | WT divisions follow the *mud* rule: daughters of similar size both stay NBs |
| `vcv0`, `vcv1` | NBs divide at a fixed volume, or at a multiple of their volume at birth with a fixed minimum |
| `noreg`, `nb_abm`, `vol_abm` | growth is unregulated; NB growth is slowed by contact with other NBs; or NB and GMC growth scale with cell volume |
