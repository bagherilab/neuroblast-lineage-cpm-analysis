# Figure 3: differentiation rule and division offset

| Panel | Condition | Setup |
|---|---|---|
| A, B | NB identity to the apical daughter; 50% offset | `..._yoffset50_...` |
| A | NB identity to the basal daughter; 50% offset | `..._yoffset50_apicalgmc_...` |
| A | NB identity to a random daughter; 50% offset | `..._yoffset50_randomnb_...` |
| B | 22% offset | `..._yoffset22_...` |
| B | 7% offset | `..._yoffset7_...` |
| B | 93% offset (WT baseline) | `../fig1/` |

With another offset, the daughters are born at different sizes, so the critical volumes, the NB size target and the growth rates also differ from WT. They were recalibrated for each offset to keep cell-cycle times similar; compare the setup files, or see the Methods. The three 50% setups differ only in which daughter stays an NB.

These lineages grow larger than WT, so some setups use a bigger grid with matching starting cells.
