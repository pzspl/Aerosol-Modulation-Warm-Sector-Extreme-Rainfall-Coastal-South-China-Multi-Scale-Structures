# Reproducibility Status and Remaining Inputs

This document distinguishes absent implementation details from unavailable
inputs. A missing rendering contract is not replaced with an inferred method.

| Output | Status | Requirement for full regeneration |
| --- | --- | --- |
| Figure 7 | Maintained from a versioned reference table | Re-run the upstream WRF budget reduction only when replacing the distributed input table. |
| Figures 11-12 | Maintained WRF adapter | `wrf-python`, the ten configured WRF cases, and the boundary shapefile. |
| Figure 13 | Not computationally reproducible | Original editable conceptual-model artwork, or an approved redraw specification. |
| Supplementary Figure 1 | Incomplete contract | Domain/terrain script or WPS `geo_em` inputs and final panel styling. |
| Supplementary Figure 2 | Incomplete contract | Final background-field script, time/level selections, and contour specification. |
| Supplementary Figure 3 | Legacy snapshot only | Aerosol-conversion inputs and all distribution/profile parameters. |
| Supplementary Figure 4 | Incomplete display contract | Final DCT panel layout, contour levels, and annotations. |
| Supplementary Figure 5 | Maintained tracking workflow | Intermediate-scale MCE tracking is implemented with intensity-squared overlap scoring, centroid-distance and area-similarity terms, global maximum-score matching, deterministic highest-score tie handling, and explicit split/merge primary-branch policy. |
| Supplementary Figures 8-12 | Incomplete map contract | Reflectivity definition, panel time sequence, contours, and final styling. |

Historical snapshots are retained as traceability material only. They are not
validated software and may require manual reconstruction of notebook state.
