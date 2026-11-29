# Package validation

## Checks completed

| Check | Result |
| --- | --- |
| Script syntax | All 43 R scripts parsed, and all 11 Python scripts passed Python syntax parsing. |
| Data inventory | Verified the sizes and SHA-256 digests of the listed files, CSV row counts and local documentation links. Confirmed the released GMS screen and revision gene tables contain the same 44 genes in the same order. The retained GMS–hypoxia workbook is a valid OOXML archive with the expected sheets and no external workbook links. |
| GMS–hypoxia reanalysis | Reran with the archived bulk expression and clinical object and the six source GMT files. All seven released CSV tables matched within numerical tolerance. |
| Fib_5 and TEps_4 spatial analyses | Recomputed the within-spot and first-ring correlation table for both sections and marker panels. Recomputed the 12 COMMOT subtype summaries from the included spot scores and sparse edge matrices. The outputs matched the archived tables within numerical tolerance. |
| SP1–DDIT4 | Reran the HeLa probe analysis using the GEO matrix and SOFT files, and the TCGA regression using the archived expression object, ABSOLUTE purity estimates and source gene sets. The released probe, sample signal, regression, coverage and correlation tables matched within numerical tolerance. |
| Revision survival model | Reloaded the five released fold checkpoints and applied the saved training-fold normalization to the archived TCGA inputs. Each fold reproduced the out-of-fold scores to a maximum absolute difference below 1 × 10⁻¹⁵. |

## Scope

The checks cover the archived outputs and the selected reruns above. Full figure regeneration requires study-specific intermediate objects and external resources described in the [workflow guide](docs/WORKFLOW.md). See the [release audit](docs/RELEASE_AUDIT.md) for the changes to historical computations and release contents. The GMS verification used a UTF-8 R session. The original DeepSurv training and the clinical RT-qPCR panel were outside the validation scope.
