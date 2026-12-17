# Figure 2: stability of the apical axis

All setups start from the WT setup in `../fig1/`, which is the baseline in each panel.

| Panel | Rule | Setups |
|---|---|---|
| A | Apical-axis reorientation: the axis turns by a random angle at each division (SD 15°, 30°, 45°) | `..._reorientMean0Stdev{15,30,45}_...` |
| B | Persistent rotation: the axis turns by the same angle at each division (5°, 10°, 15°) | `..._reorientMean{5,10,15}Stdev0_...` |
| C | Division orientation range: the axis stays fixed and only the division plane varies (SD 24°, 41°, 57°, 74°, 90°) | `wt_divMean0Stdev{24,41,57,74,90}_...` |
