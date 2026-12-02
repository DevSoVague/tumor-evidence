# HER2 reveal benchmark

TCGA BRCA, 5-fold stratified CV (seed 0), logistic regression on within-cohort robust z-scores. `assays` = mean assays revealed beyond DNA (0–2). Decision threshold 0.5. CIs: 1000 bootstrap resamples of tumors. Adaptive policies reveal when |P(HER2+ | DNA) − 0.5| < band, and reveal the second assay if still inside the band. Label sets: **original** = `tcga_label` (IHC/FISH status); **strict** = `tcga_strict_label` (internally consistent IHC score, IHC status, FISH status and ratio; clinical fields only). CPTAC labels are the same in both.

## Summary

AUC = single assay alone (z-score as the score). BA = balanced accuracy.

| labels | data | n | HER2+ | AUC DNA | AUC RNA | AUC protein | BA DNA only | BA +RNA | BA +protein | BA everything |
|---|---|---|---|---|---|---|---|---|---|---|
| original | TCGA CV | 762 | 164 | 0.80 | 0.81 | 0.76 | 0.75 | 0.75 | 0.75 | 0.75 |
| original | CPTAC replay | 95 | 13 | 0.99 | 0.96 | 0.95 | 0.96 | 0.96 | 0.96 | 0.96 |
| strict | TCGA CV | 459 | 88 | 0.92 | 0.93 | 0.86 | 0.85 | 0.86 | 0.85 | 0.86 |
| strict | CPTAC replay | 95 | 13 | 0.99 | 0.96 | 0.95 | 0.96 | 0.96 | 0.96 | 0.96 |

# Labels: original

## Model quality (TCGA, out-of-fold)

| model | AUC | Brier | ECE |
|---|---|---|---|
| D | 0.79 | 0.10 | 0.03 |
| DR | 0.80 | 0.09 | 0.03 |
| DP | 0.79 | 0.10 | 0.03 |
| DRP | 0.80 | 0.09 | 0.04 |

## all usable tumors

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.753 (0.714–0.791) | 0.51 | 0.99 | 762 | 164 |
| always RNA | - | 1 | 0.747 (0.708–0.786) | 0.50 | 0.99 | 762 | 164 |
| always protein | - | 1 | 0.750 (0.711–0.787) | 0.51 | 0.99 | 762 | 164 |
| everything | - | 2 | 0.747 (0.707–0.788) | 0.50 | 0.99 | 762 | 164 |
| adaptive: RNA first | 0.10 | 0.02 | 0.747 (0.711–0.784) | 0.50 | 0.99 | 762 | 164 |
| adaptive: RNA first | 0.20 | 0.06 | 0.747 (0.707–0.784) | 0.50 | 0.99 | 762 | 164 |
| adaptive: RNA first | 0.30 | 0.16 | 0.747 (0.710–0.785) | 0.50 | 0.99 | 762 | 164 |
| adaptive: RNA first | 0.50 | 2 | 0.747 (0.706–0.785) | 0.50 | 0.99 | 762 | 164 |
| adaptive: protein first | 0.10 | 0.03 | 0.747 (0.707–0.783) | 0.50 | 0.99 | 762 | 164 |
| adaptive: protein first | 0.20 | 0.06 | 0.747 (0.707–0.787) | 0.50 | 0.99 | 762 | 164 |
| adaptive: protein first | 0.30 | 0.16 | 0.747 (0.711–0.787) | 0.50 | 0.99 | 762 | 164 |
| adaptive: protein first | 0.50 | 2 | 0.747 (0.712–0.785) | 0.50 | 0.99 | 762 | 164 |
| adaptive: choose | 0.10 | 0.02 | 0.747 (0.706–0.784) | 0.50 | 0.99 | 762 | 164 |
| adaptive: choose | 0.20 | 0.06 | 0.747 (0.708–0.786) | 0.50 | 0.99 | 762 | 164 |
| adaptive: choose | 0.30 | 0.16 | 0.747 (0.708–0.784) | 0.50 | 0.99 | 762 | 164 |
| adaptive: choose | 0.50 | 2 | 0.747 (0.708–0.785) | 0.50 | 0.99 | 762 | 164 |

## DNA-uncertain (0.2 < P(HER2+ | DNA) < 0.8)

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.601 (0.506–0.693) | 0.25 | 0.95 | 65 | 24 |
| always RNA | - | 1 | 0.559 (0.486–0.653) | 0.17 | 0.95 | 65 | 24 |
| always protein | - | 1 | 0.580 (0.498–0.672) | 0.21 | 0.95 | 65 | 24 |
| everything | - | 2 | 0.559 (0.483–0.642) | 0.17 | 0.95 | 65 | 24 |
| adaptive: RNA first | 0.10 | 0.28 | 0.559 (0.479–0.647) | 0.17 | 0.95 | 65 | 24 |
| adaptive: RNA first | 0.20 | 0.68 | 0.559 (0.482–0.646) | 0.17 | 0.95 | 65 | 24 |
| adaptive: RNA first | 0.30 | 1.86 | 0.559 (0.480–0.640) | 0.17 | 0.95 | 65 | 24 |
| adaptive: RNA first | 0.50 | 2 | 0.559 (0.478–0.641) | 0.17 | 0.95 | 65 | 24 |
| adaptive: protein first | 0.10 | 0.31 | 0.559 (0.484–0.650) | 0.17 | 0.95 | 65 | 24 |
| adaptive: protein first | 0.20 | 0.72 | 0.559 (0.482–0.650) | 0.17 | 0.95 | 65 | 24 |
| adaptive: protein first | 0.30 | 1.91 | 0.559 (0.477–0.645) | 0.17 | 0.95 | 65 | 24 |
| adaptive: protein first | 0.50 | 2 | 0.559 (0.482–0.647) | 0.17 | 0.95 | 65 | 24 |
| adaptive: choose | 0.10 | 0.28 | 0.559 (0.477–0.646) | 0.17 | 0.95 | 65 | 24 |
| adaptive: choose | 0.20 | 0.68 | 0.559 (0.484–0.647) | 0.17 | 0.95 | 65 | 24 |
| adaptive: choose | 0.30 | 1.86 | 0.559 (0.481–0.652) | 0.17 | 0.95 | 65 | 24 |
| adaptive: choose | 0.50 | 2 | 0.559 (0.478–0.643) | 0.17 | 0.95 | 65 | 24 |

## HER2+ without amplification, plus all negatives

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.510 (0.495–0.528) | 0.03 | 0.99 | 674 | 76 |
| always RNA | - | 1 | 0.510 (0.495–0.529) | 0.03 | 0.99 | 674 | 76 |
| always protein | - | 1 | 0.510 (0.495–0.531) | 0.03 | 0.99 | 674 | 76 |
| everything | - | 2 | 0.510 (0.496–0.531) | 0.03 | 0.99 | 674 | 76 |
| adaptive: RNA first | 0.10 | 0.02 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: RNA first | 0.20 | 0.05 | 0.510 (0.495–0.528) | 0.03 | 0.99 | 674 | 76 |
| adaptive: RNA first | 0.30 | 0.15 | 0.510 (0.496–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: RNA first | 0.50 | 2 | 0.510 (0.496–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: protein first | 0.10 | 0.02 | 0.510 (0.495–0.528) | 0.03 | 0.99 | 674 | 76 |
| adaptive: protein first | 0.20 | 0.05 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: protein first | 0.30 | 0.15 | 0.510 (0.496–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: protein first | 0.50 | 2 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: choose | 0.10 | 0.02 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: choose | 0.20 | 0.05 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: choose | 0.30 | 0.15 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |
| adaptive: choose | 0.50 | 2 | 0.510 (0.495–0.530) | 0.03 | 0.99 | 674 | 76 |

## label decided by IHC only

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.754 (0.708–0.803) | 0.51 | 0.99 | 451 | 103 |
| always RNA | - | 1 | 0.750 (0.704–0.798) | 0.50 | 0.99 | 451 | 103 |
| always protein | - | 1 | 0.750 (0.702–0.795) | 0.50 | 0.99 | 451 | 103 |
| everything | - | 2 | 0.750 (0.701–0.795) | 0.50 | 0.99 | 451 | 103 |
| adaptive: RNA first | 0.10 | 0.01 | 0.750 (0.701–0.796) | 0.50 | 0.99 | 451 | 103 |
| adaptive: RNA first | 0.20 | 0.04 | 0.750 (0.701–0.800) | 0.50 | 0.99 | 451 | 103 |
| adaptive: RNA first | 0.30 | 0.10 | 0.750 (0.702–0.797) | 0.50 | 0.99 | 451 | 103 |
| adaptive: RNA first | 0.50 | 2 | 0.750 (0.699–0.800) | 0.50 | 0.99 | 451 | 103 |
| adaptive: protein first | 0.10 | 0.01 | 0.750 (0.702–0.799) | 0.50 | 0.99 | 451 | 103 |
| adaptive: protein first | 0.20 | 0.04 | 0.750 (0.703–0.799) | 0.50 | 0.99 | 451 | 103 |
| adaptive: protein first | 0.30 | 0.10 | 0.750 (0.705–0.801) | 0.50 | 0.99 | 451 | 103 |
| adaptive: protein first | 0.50 | 2 | 0.750 (0.702–0.802) | 0.50 | 0.99 | 451 | 103 |
| adaptive: choose | 0.10 | 0.01 | 0.750 (0.705–0.797) | 0.50 | 0.99 | 451 | 103 |
| adaptive: choose | 0.20 | 0.04 | 0.750 (0.703–0.798) | 0.50 | 0.99 | 451 | 103 |
| adaptive: choose | 0.30 | 0.10 | 0.750 (0.700–0.800) | 0.50 | 0.99 | 451 | 103 |
| adaptive: choose | 0.50 | 2 | 0.750 (0.703–0.799) | 0.50 | 0.99 | 451 | 103 |

## label decided by FISH only

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.714 (0.623–0.806) | 0.43 | 0.99 | 190 | 30 |
| always RNA | - | 1 | 0.714 (0.627–0.803) | 0.43 | 0.99 | 190 | 30 |
| always protein | - | 1 | 0.714 (0.625–0.809) | 0.43 | 0.99 | 190 | 30 |
| everything | - | 2 | 0.714 (0.625–0.806) | 0.43 | 0.99 | 190 | 30 |
| adaptive: RNA first | 0.10 | 0.05 | 0.714 (0.628–0.803) | 0.43 | 0.99 | 190 | 30 |
| adaptive: RNA first | 0.20 | 0.07 | 0.714 (0.621–0.806) | 0.43 | 0.99 | 190 | 30 |
| adaptive: RNA first | 0.30 | 0.28 | 0.714 (0.621–0.808) | 0.43 | 0.99 | 190 | 30 |
| adaptive: RNA first | 0.50 | 2 | 0.714 (0.617–0.805) | 0.43 | 0.99 | 190 | 30 |
| adaptive: protein first | 0.10 | 0.05 | 0.714 (0.625–0.805) | 0.43 | 0.99 | 190 | 30 |
| adaptive: protein first | 0.20 | 0.07 | 0.714 (0.627–0.806) | 0.43 | 0.99 | 190 | 30 |
| adaptive: protein first | 0.30 | 0.29 | 0.714 (0.626–0.803) | 0.43 | 0.99 | 190 | 30 |
| adaptive: protein first | 0.50 | 2 | 0.714 (0.625–0.800) | 0.43 | 0.99 | 190 | 30 |
| adaptive: choose | 0.10 | 0.05 | 0.714 (0.622–0.802) | 0.43 | 0.99 | 190 | 30 |
| adaptive: choose | 0.20 | 0.07 | 0.714 (0.629–0.801) | 0.43 | 0.99 | 190 | 30 |
| adaptive: choose | 0.30 | 0.28 | 0.714 (0.626–0.805) | 0.43 | 0.99 | 190 | 30 |
| adaptive: choose | 0.50 | 2 | 0.714 (0.630–0.803) | 0.43 | 0.99 | 190 | 30 |

## label decided by IHC + FISH

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.785 (0.691–0.872) | 0.58 | 0.99 | 121 | 31 |
| always RNA | - | 1 | 0.769 (0.675–0.861) | 0.55 | 0.99 | 121 | 31 |
| always protein | - | 1 | 0.785 (0.691–0.864) | 0.58 | 0.99 | 121 | 31 |
| everything | - | 2 | 0.769 (0.667–0.857) | 0.55 | 0.99 | 121 | 31 |
| adaptive: RNA first | 0.10 | 0.05 | 0.769 (0.677–0.857) | 0.55 | 0.99 | 121 | 31 |
| adaptive: RNA first | 0.20 | 0.12 | 0.769 (0.682–0.855) | 0.55 | 0.99 | 121 | 31 |
| adaptive: RNA first | 0.30 | 0.17 | 0.769 (0.677–0.860) | 0.55 | 0.99 | 121 | 31 |
| adaptive: RNA first | 0.50 | 2 | 0.769 (0.680–0.859) | 0.55 | 0.99 | 121 | 31 |
| adaptive: protein first | 0.10 | 0.05 | 0.769 (0.672–0.861) | 0.55 | 0.99 | 121 | 31 |
| adaptive: protein first | 0.20 | 0.11 | 0.769 (0.677–0.847) | 0.55 | 0.99 | 121 | 31 |
| adaptive: protein first | 0.30 | 0.18 | 0.769 (0.682–0.857) | 0.55 | 0.99 | 121 | 31 |
| adaptive: protein first | 0.50 | 2 | 0.769 (0.680–0.857) | 0.55 | 0.99 | 121 | 31 |
| adaptive: choose | 0.10 | 0.05 | 0.769 (0.686–0.857) | 0.55 | 0.99 | 121 | 31 |
| adaptive: choose | 0.20 | 0.12 | 0.769 (0.678–0.852) | 0.55 | 0.99 | 121 | 31 |
| adaptive: choose | 0.30 | 0.17 | 0.769 (0.682–0.856) | 0.55 | 0.99 | 121 | 31 |
| adaptive: choose | 0.50 | 2 | 0.769 (0.678–0.854) | 0.55 | 0.99 | 121 | 31 |

## CPTAC replay (external: mass-spec protein)

Models refit on all TCGA; band 0.05 chosen on TCGA (smallest band where 'choose' is within 0.01 of revealing everything). Nothing tuned on CPTAC. On TCGA at this band, the chosen first assay was: {'RNA': 5}.

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.962 (0.868–1.000) | 0.92 | 1 | 95 | 13 |
| always RNA | - | 1 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |
| always protein | - | 1 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |
| everything | - | 2 | 0.962 (0.867–1.000) | 0.92 | 1 | 95 | 13 |
| adaptive: RNA first | 0.05 | 0 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |
| adaptive: protein first | 0.05 | 0 | 0.962 (0.864–1.000) | 0.92 | 1 | 95 | 13 |
| adaptive: choose | 0.05 | 0 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |

### CPTAC tumors where the chosen reveal fixed the call

_None at this band._

# Labels: strict

## Model quality (TCGA, out-of-fold)

| model | AUC | Brier | ECE |
|---|---|---|---|
| D | 0.91 | 0.05 | 0.02 |
| DR | 0.93 | 0.05 | 0.02 |
| DP | 0.92 | 0.05 | 0.02 |
| DRP | 0.93 | 0.05 | 0.01 |

## all usable tumors

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.854 (0.805–0.899) | 0.72 | 0.99 | 459 | 88 |
| always RNA | - | 1 | 0.860 (0.813–0.907) | 0.73 | 0.99 | 459 | 88 |
| always protein | - | 1 | 0.854 (0.803–0.901) | 0.72 | 0.99 | 459 | 88 |
| everything | - | 2 | 0.860 (0.811–0.906) | 0.73 | 0.99 | 459 | 88 |
| adaptive: RNA first | 0.10 | 0.02 | 0.860 (0.812–0.904) | 0.73 | 0.99 | 459 | 88 |
| adaptive: RNA first | 0.20 | 0.04 | 0.860 (0.812–0.906) | 0.73 | 0.99 | 459 | 88 |
| adaptive: RNA first | 0.30 | 0.10 | 0.860 (0.814–0.907) | 0.73 | 0.99 | 459 | 88 |
| adaptive: RNA first | 0.50 | 2 | 0.860 (0.808–0.902) | 0.73 | 0.99 | 459 | 88 |
| adaptive: protein first | 0.10 | 0.02 | 0.854 (0.806–0.896) | 0.72 | 0.99 | 459 | 88 |
| adaptive: protein first | 0.20 | 0.04 | 0.854 (0.806–0.899) | 0.72 | 0.99 | 459 | 88 |
| adaptive: protein first | 0.30 | 0.11 | 0.860 (0.809–0.903) | 0.73 | 0.99 | 459 | 88 |
| adaptive: protein first | 0.50 | 2 | 0.860 (0.810–0.906) | 0.73 | 0.99 | 459 | 88 |
| adaptive: choose | 0.10 | 0.02 | 0.860 (0.812–0.904) | 0.73 | 0.99 | 459 | 88 |
| adaptive: choose | 0.20 | 0.04 | 0.860 (0.808–0.906) | 0.73 | 0.99 | 459 | 88 |
| adaptive: choose | 0.30 | 0.10 | 0.860 (0.813–0.905) | 0.73 | 0.99 | 459 | 88 |
| adaptive: choose | 0.50 | 2 | 0.860 (0.813–0.905) | 0.73 | 0.99 | 459 | 88 |

## DNA-uncertain (0.2 < P(HER2+ | DNA) < 0.8)

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.603 (0.469–0.750) | 0.27 | 0.93 | 26 | 11 |
| always RNA | - | 1 | 0.648 (0.479–0.818) | 0.36 | 0.93 | 26 | 11 |
| always protein | - | 1 | 0.603 (0.462–0.750) | 0.27 | 0.93 | 26 | 11 |
| everything | - | 2 | 0.648 (0.500–0.798) | 0.36 | 0.93 | 26 | 11 |
| adaptive: RNA first | 0.10 | 0.31 | 0.648 (0.494–0.831) | 0.36 | 0.93 | 26 | 11 |
| adaptive: RNA first | 0.20 | 0.69 | 0.648 (0.476–0.813) | 0.36 | 0.93 | 26 | 11 |
| adaptive: RNA first | 0.30 | 1.81 | 0.648 (0.497–0.819) | 0.36 | 0.93 | 26 | 11 |
| adaptive: RNA first | 0.50 | 2 | 0.648 (0.492–0.806) | 0.36 | 0.93 | 26 | 11 |
| adaptive: protein first | 0.10 | 0.42 | 0.603 (0.469–0.750) | 0.27 | 0.93 | 26 | 11 |
| adaptive: protein first | 0.20 | 0.73 | 0.603 (0.467–0.756) | 0.27 | 0.93 | 26 | 11 |
| adaptive: protein first | 0.30 | 1.88 | 0.648 (0.492–0.808) | 0.36 | 0.93 | 26 | 11 |
| adaptive: protein first | 0.50 | 2 | 0.648 (0.500–0.788) | 0.36 | 0.93 | 26 | 11 |
| adaptive: choose | 0.10 | 0.31 | 0.648 (0.497–0.804) | 0.36 | 0.93 | 26 | 11 |
| adaptive: choose | 0.20 | 0.69 | 0.648 (0.491–0.818) | 0.36 | 0.93 | 26 | 11 |
| adaptive: choose | 0.30 | 1.81 | 0.648 (0.500–0.808) | 0.36 | 0.93 | 26 | 11 |
| adaptive: choose | 0.50 | 2 | 0.648 (0.497–0.808) | 0.36 | 0.93 | 26 | 11 |

## HER2+ without amplification, plus all negatives

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.538 (0.493–0.606) | 0.08 | 0.99 | 395 | 24 |
| always RNA | - | 1 | 0.538 (0.495–0.615) | 0.08 | 0.99 | 395 | 24 |
| always protein | - | 1 | 0.538 (0.493–0.601) | 0.08 | 0.99 | 395 | 24 |
| everything | - | 2 | 0.538 (0.495–0.601) | 0.08 | 0.99 | 395 | 24 |
| adaptive: RNA first | 0.10 | 0.01 | 0.538 (0.495–0.606) | 0.08 | 0.99 | 395 | 24 |
| adaptive: RNA first | 0.20 | 0.03 | 0.538 (0.495–0.606) | 0.08 | 0.99 | 395 | 24 |
| adaptive: RNA first | 0.30 | 0.09 | 0.538 (0.495–0.606) | 0.08 | 0.99 | 395 | 24 |
| adaptive: RNA first | 0.50 | 2 | 0.538 (0.495–0.595) | 0.08 | 0.99 | 395 | 24 |
| adaptive: protein first | 0.10 | 0.02 | 0.538 (0.494–0.603) | 0.08 | 0.99 | 395 | 24 |
| adaptive: protein first | 0.20 | 0.03 | 0.538 (0.493–0.605) | 0.08 | 0.99 | 395 | 24 |
| adaptive: protein first | 0.30 | 0.09 | 0.538 (0.493–0.604) | 0.08 | 0.99 | 395 | 24 |
| adaptive: protein first | 0.50 | 2 | 0.538 (0.495–0.600) | 0.08 | 0.99 | 395 | 24 |
| adaptive: choose | 0.10 | 0.01 | 0.538 (0.495–0.608) | 0.08 | 0.99 | 395 | 24 |
| adaptive: choose | 0.20 | 0.03 | 0.538 (0.493–0.597) | 0.08 | 0.99 | 395 | 24 |
| adaptive: choose | 0.30 | 0.09 | 0.538 (0.494–0.603) | 0.08 | 0.99 | 395 | 24 |
| adaptive: choose | 0.50 | 2 | 0.538 (0.495–0.599) | 0.08 | 0.99 | 395 | 24 |

## label decided by IHC only

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.898 (0.842–0.946) | 0.81 | 0.99 | 235 | 52 |
| always RNA | - | 1 | 0.908 (0.859–0.957) | 0.83 | 0.99 | 235 | 52 |
| always protein | - | 1 | 0.898 (0.842–0.951) | 0.81 | 0.99 | 235 | 52 |
| everything | - | 2 | 0.908 (0.853–0.955) | 0.83 | 0.99 | 235 | 52 |
| adaptive: RNA first | 0.10 | 0.01 | 0.908 (0.854–0.957) | 0.83 | 0.99 | 235 | 52 |
| adaptive: RNA first | 0.20 | 0.03 | 0.908 (0.855–0.954) | 0.83 | 0.99 | 235 | 52 |
| adaptive: RNA first | 0.30 | 0.07 | 0.908 (0.859–0.955) | 0.83 | 0.99 | 235 | 52 |
| adaptive: RNA first | 0.50 | 2 | 0.908 (0.853–0.960) | 0.83 | 0.99 | 235 | 52 |
| adaptive: protein first | 0.10 | 0.01 | 0.898 (0.843–0.949) | 0.81 | 0.99 | 235 | 52 |
| adaptive: protein first | 0.20 | 0.03 | 0.898 (0.837–0.955) | 0.81 | 0.99 | 235 | 52 |
| adaptive: protein first | 0.30 | 0.09 | 0.908 (0.852–0.959) | 0.83 | 0.99 | 235 | 52 |
| adaptive: protein first | 0.50 | 2 | 0.908 (0.854–0.958) | 0.83 | 0.99 | 235 | 52 |
| adaptive: choose | 0.10 | 0.01 | 0.908 (0.856–0.955) | 0.83 | 0.99 | 235 | 52 |
| adaptive: choose | 0.20 | 0.03 | 0.908 (0.854–0.957) | 0.83 | 0.99 | 235 | 52 |
| adaptive: choose | 0.30 | 0.07 | 0.908 (0.854–0.957) | 0.83 | 0.99 | 235 | 52 |
| adaptive: choose | 0.50 | 2 | 0.908 (0.851–0.955) | 0.83 | 0.99 | 235 | 52 |

## label decided by FISH only

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.706 (0.594–0.833) | 0.41 | 1 | 127 | 17 |
| always RNA | - | 1 | 0.706 (0.588–0.824) | 0.41 | 1 | 127 | 17 |
| always protein | - | 1 | 0.706 (0.583–0.833) | 0.41 | 1 | 127 | 17 |
| everything | - | 2 | 0.706 (0.594–0.825) | 0.41 | 1 | 127 | 17 |
| adaptive: RNA first | 0.10 | 0.04 | 0.706 (0.591–0.824) | 0.41 | 1 | 127 | 17 |
| adaptive: RNA first | 0.20 | 0.09 | 0.706 (0.591–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: RNA first | 0.30 | 0.18 | 0.706 (0.583–0.824) | 0.41 | 1 | 127 | 17 |
| adaptive: RNA first | 0.50 | 2 | 0.706 (0.588–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: protein first | 0.10 | 0.06 | 0.706 (0.583–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: protein first | 0.20 | 0.09 | 0.706 (0.588–0.825) | 0.41 | 1 | 127 | 17 |
| adaptive: protein first | 0.30 | 0.18 | 0.706 (0.583–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: protein first | 0.50 | 2 | 0.706 (0.583–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: choose | 0.10 | 0.04 | 0.706 (0.600–0.824) | 0.41 | 1 | 127 | 17 |
| adaptive: choose | 0.20 | 0.09 | 0.706 (0.583–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: choose | 0.30 | 0.18 | 0.706 (0.583–0.833) | 0.41 | 1 | 127 | 17 |
| adaptive: choose | 0.50 | 2 | 0.706 (0.571–0.826) | 0.41 | 1 | 127 | 17 |

## label decided by IHC + FISH

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.855 (0.745–0.955) | 0.72 | 0.99 | 96 | 18 |
| always RNA | - | 1 | 0.855 (0.750–0.956) | 0.72 | 0.99 | 96 | 18 |
| always protein | - | 1 | 0.855 (0.746–0.956) | 0.72 | 0.99 | 96 | 18 |
| everything | - | 2 | 0.855 (0.744–0.954) | 0.72 | 0.99 | 96 | 18 |
| adaptive: RNA first | 0.10 | 0 | 0.855 (0.742–0.961) | 0.72 | 0.99 | 96 | 18 |
| adaptive: RNA first | 0.20 | 0.01 | 0.855 (0.744–0.952) | 0.72 | 0.99 | 96 | 18 |
| adaptive: RNA first | 0.30 | 0.08 | 0.855 (0.745–0.963) | 0.72 | 0.99 | 96 | 18 |
| adaptive: RNA first | 0.50 | 2 | 0.855 (0.735–0.958) | 0.72 | 0.99 | 96 | 18 |
| adaptive: protein first | 0.10 | 0 | 0.855 (0.744–0.959) | 0.72 | 0.99 | 96 | 18 |
| adaptive: protein first | 0.20 | 0.01 | 0.855 (0.738–0.950) | 0.72 | 0.99 | 96 | 18 |
| adaptive: protein first | 0.30 | 0.06 | 0.855 (0.744–0.958) | 0.72 | 0.99 | 96 | 18 |
| adaptive: protein first | 0.50 | 2 | 0.855 (0.744–0.958) | 0.72 | 0.99 | 96 | 18 |
| adaptive: choose | 0.10 | 0 | 0.855 (0.744–0.952) | 0.72 | 0.99 | 96 | 18 |
| adaptive: choose | 0.20 | 0.01 | 0.855 (0.744–0.956) | 0.72 | 0.99 | 96 | 18 |
| adaptive: choose | 0.30 | 0.08 | 0.855 (0.744–0.952) | 0.72 | 0.99 | 96 | 18 |
| adaptive: choose | 0.50 | 2 | 0.855 (0.743–0.956) | 0.72 | 0.99 | 96 | 18 |

## CPTAC replay (external: mass-spec protein)

Models refit on all TCGA; band 0.05 chosen on TCGA (smallest band where 'choose' is within 0.01 of revealing everything). Nothing tuned on CPTAC. On TCGA at this band, the chosen first assay was: {'RNA': 1}.

| strategy | band | assays | balanced acc (95% CI) | sens | spec | n | n_pos |
|---|---|---|---|---|---|---|---|
| DNA only | - | 0 | 0.962 (0.868–1.000) | 0.92 | 1 | 95 | 13 |
| always RNA | - | 1 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |
| always protein | - | 1 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |
| everything | - | 2 | 0.962 (0.867–1.000) | 0.92 | 1 | 95 | 13 |
| adaptive: RNA first | 0.05 | 0.01 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |
| adaptive: protein first | 0.05 | 0.01 | 0.962 (0.864–1.000) | 0.92 | 1 | 95 | 13 |
| adaptive: choose | 0.05 | 0.01 | 0.962 (0.875–1.000) | 0.92 | 1 | 95 | 13 |

### CPTAC tumors where the chosen reveal fixed the call

_None at this band._
