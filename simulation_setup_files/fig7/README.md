# Figure 7: NB–NB adhesion and apical-axis reorientation

*mud* lineages with birth-size-dependent division volumes and volume-based growth regulation. In the file names, `adh` is the NB–NB adhesion energy *J* (lower is stickier; 50 is the baseline) and `reorientStdev` is the SD of apical-axis reorientation per division.

As in Figure 6, a new NB's apical axis is also rotated after a symmetric division (SD 30°). This is the same in every setup here, so it is not in the file names.

| NB–NB adhesion (*J*) | Plotted | Run, not plotted |
|---|---|---|
| 60 | 0°, 30°, 60° | 90° |
| 50 | 0°, 30°, 60° | 15°, 45°, 90° |
| 45 | | 0°, 30°, 60°, 90° |
| 40 | 0°, 30°, 60° | 15°, 45°, 90° |
| 30 | | 0°, 15°, 30°, 45°, 60°, 90° |

`./run_simulations.sh --only fig7` runs the nine plotted conditions. Add `--include-extra` to run all 26.
