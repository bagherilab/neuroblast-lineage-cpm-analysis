# Figure 4: NB exposure across all rules

There are no setup files here. Figure 4 measures NB exposure in the simulations already run for Figures 1–3, so nothing new needs to be run.

| Rule group | Conditions | Setup files |
|---|---|---|
| Baseline | WT | `../fig1/` |
| Apical-axis reorientation | SD 15°, 30°, 45° per division | `../fig2/` |
| Persistent rotation | 5°, 10°, 15° per division | `../fig2/` |
| Division orientation range | SD 24°, 41°, 57°, 74°, 90° | `../fig2/` |
| Differentiation rule | apical, basal, random | `../fig3/` |
| Division offset | 50%, 22%, 7% | `../fig3/` |

The apical differentiation rule and the 50% offset are the same setup, so this is 17 simulations in total.

To run only these: `./run_simulations.sh --only fig4`
