# HER2 data audit

Generated 2026-12-02 03:55 UTC by `te her2 audit`. **Usable** = DNA, RNA and protein all present and a definite clinical label (positive or negative).

## Tumors per cohort

| cohort | tumors | DNA | RNA | protein | all 3 assays | HER2+ | HER2- | equivocal | no label | usable | usable HER2+ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cptac2020 | 122 | 122 | 122 | 122 | 122 | 13 | 82 | 8 | 19 | 95 | 13 |
| tcga | 1098 | 1080 | 1093 | 887 | 868 | 197 | 760 | 21 | 120 | 762 | 164 |

## cptac2020

### Research DNA vs clinical label (usable tumors)

| DNA (GISTIC2) | negative | positive |
|---|---|---|
| amplified | 4 | 13 |
| not amplified | 78 | 0 |

### DNA amplified, protein lowest

Robust z-scores within the cohort. Candidates for the demo case.

| patient_id | dna_call | z_dna | z_rna | z_protein | her2_status | her2_decided_by |
|---|---|---|---|---|---|---|
| X11BR019 | 2 | 4.55 | 0.81 | -1.22 | negative | clinical record |
| X03BR013 | 2 | 2.74 | 0.09 | -1.03 | negative | clinical record |
| X09BR007 | 2 | 1.84 | 0.24 | -0.62 | positive | clinical record |
| X06BR003 | 2 | 11.92 | 1.19 | 0.44 | equivocal | clinical record |
| X11BR056 | 2 | 2.08 | 0.78 | 0.48 | negative | clinical record |
| X05BR043 | 2 | 2.22 | 0.26 | 0.60 | negative | clinical record |
| X06BR006 | 2 | 12.18 | 3.04 | 1.94 | equivocal | clinical record |
| X21BR001 | 2 | 8.43 | 3.33 | 2.15 | unknown | - |

### Protein highest, DNA not amplified

| patient_id | dna_call | z_dna | z_rna | z_protein | her2_status | her2_decided_by |
|---|---|---|---|---|---|---|
| X11BR075 | -1 | -0.32 | 0.52 | 1.72 | negative | clinical record |
| X01BR023 | 1 | 2.08 | 1.29 | 1.49 | equivocal | clinical record |
| X01BR026 | -1 | -0.93 | -0.76 | 1.07 | unknown | - |
| X11BR050 | 0 | -0.03 | -0.73 | 0.93 | negative | clinical record |
| X11BR017 | -1 | -0.70 | 0.15 | 0.91 | negative | clinical record |
| X03BR006 | 1 | 2.20 | 1.30 | 0.91 | unknown | - |
| X11BR036 | 1 | 1.12 | 1.07 | 0.84 | negative | clinical record |
| X01BR008 | 0 | -0.08 | -1.87 | 0.83 | unknown | - |

## tcga

### Research DNA vs clinical label (usable tumors)

| DNA (GISTIC2) | negative | positive |
|---|---|---|
| amplified | 10 | 88 |
| not amplified | 588 | 76 |

### Which clinical test decided the label (usable tumors)

FISH is a DNA test, so FISH-decided labels agree with research DNA partly by construction. IHC and FISH disagreed outright for 15 tumors.

| decided by | negative | positive |
|---|---|---|
| FISH | 160 | 30 |
| IHC | 348 | 103 |
| IHC+FISH | 90 | 31 |

### DNA amplified, protein lowest

Robust z-scores within the cohort. Candidates for the demo case.

| patient_id | dna_call | z_dna | z_rna | z_protein | her2_status | her2_decided_by |
|---|---|---|---|---|---|---|
| TCGA-AR-A1AX | 2 | 4.62 | 2.32 | -1.29 | positive | IHC |
| TCGA-OL-A5S0 | 2 | 3.71 | -0.08 | -1.05 | positive | FISH |
| TCGA-BH-A0BW | 2 | 1.70 | -0.19 | -0.62 | negative | FISH |
| TCGA-D8-A1X5 | 2 | 12.96 | 2.78 | -0.41 | positive | IHC |
| TCGA-B6-A0RG | 2 | 1.55 | 0.49 | -0.33 | unknown | - |
| TCGA-AO-A03L | 2 | 2.96 | 0.76 | -0.19 | positive | IHC |
| TCGA-E2-A1B0 | 2 | 12.96 | 4.26 | -0.15 | positive | IHC |
| TCGA-AC-A2FB | 2 | 10.60 | 3.56 | -0.10 | positive | IHC |

### Protein highest, DNA not amplified

| patient_id | dna_call | z_dna | z_rna | z_protein | her2_status | her2_decided_by |
|---|---|---|---|---|---|---|
| TCGA-D8-A1JG | 1 | 2.58 | 1.60 | 3.22 | negative | FISH |
| TCGA-C8-A1HI | -1 | -0.76 | 0.70 | 3.10 | negative | IHC |
| TCGA-C8-A1HN | 1 | 1.82 | 0.56 | 3.02 | equivocal | IHC |
| TCGA-S3-AA12 | 0 | -0.07 | 1.10 | 2.59 | negative | IHC+FISH |
| TCGA-C8-A3M8 | 1 | 1.97 | 1.51 | 2.52 | positive | IHC |
| TCGA-BH-A8FY | 0 | 0.01 | -0.19 | 2.51 | negative | IHC |
| TCGA-E2-A3DX | 0 | 0.09 | 1.95 | 2.43 | positive | FISH |
| TCGA-D8-A1X6 | 0 | 0.08 | -0.45 | 2.23 | negative | IHC |
