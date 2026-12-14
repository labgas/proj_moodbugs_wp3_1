# MoodBugs WP3.1 — analysis code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25202282.svg)](https://doi.org/10.5281/zenodo.25202282)

**Manuscript:** *Inter-Individual Differences in Multi-Modal Stress Responses are associated with Circulating Short-Chain Fatty Acids and Gut Microbial Genera in Healthy Men*
**Journal:** Translational Psychiatry (manuscript 2026TP002569), revised submission
**Author:** Annalena Fuchs, KU Leuven — Laboratory for Brain-Gut Axis Studies (LaBGAS)
**Software:** SAS 9.4 (`PROC MI`, `PROC MIXED`, `PROC MULTTEST`, `PROC TRANSREG`, `PROC STDIZE`,
`PROC SGPLOT`, ODS RTF)
**Data:** not included in this repository — see [§8](#8-data-availability). **License and citation:** see [§9](#9-license-and-citation).

All analyses pool three cohorts of healthy men:

| Cohort | Internal name | Trial registration | `ppNrs` range |
|---|---|---|---|
| A | `SCFA` | NCT03688854 | 300–399 |
| B | `vezel` | NCT04522258 | < 100 |
| C | `butyrate` (stored as `butyr`) | NCT04722549 | > 400 |

Cohort is assigned from `ppNrs` in `data_prep.sas`. Note that the `cohort` variable has length 5,
fixed by the first assignment (`"vezel"`), so `"butyrate"` is truncated to `butyr`. Code that tests
cohort membership therefore compares the first four characters.

---

## 1. Pipeline

Every script writes its outputs to the data folder and the next script reads them back from Excel,
so the stages are fully separable and can be re-run independently.

```
  metadata.xlsx
  ap1_serum_scfas.xlsx        (cohort A)
  fiber_serum_scfas.xlsx      (cohort B)
  butyrate_serum_scfas.xlsx   (cohort C)
  microbiota.xlsx
          |
          v
  [1] imputation.sas
          |---> masterfile_raw.xlsx        (cleaned, NOT imputed)
          '---> masterfile_imputed.xlsx    (mean over 50 imputations)
                      |
          .-----------'-----------.
          v                       v
  [2] data_prep.sas       data_prep_cc.sas
          |                       |
          v                       v
   bc_std_masterfile.xlsx   bc_std_masterfile_cc.xlsx
   bc_AUC_mast.xlsx         bc_AUC_mast_cc.xlsx
   bc_AUC_car.xlsx          bc_AUC_car_cc.xlsx
   bc_questionnaires.xlsx   bc_questionnaires_cc.xlsx
          |                       |
          v                       v
  [3] analyses.sas        analyses_cc.sas  (sets MODE=cc, %includes analyses.sas)
          |                       |
          v                       v
   results_all.xlsx         results_cc.xlsx
   corr_partial.xlsx        corr_partial_cc.xlsx
   corr_unadjusted.xlsx     corr_unadjusted_cc.xlsx
   enterotype_lsmeans.xlsx  enterotype_lsmeans_cc.xlsx
   figures\                 figures\cc\
          |                       |
          v                       v
  [4] report_tables.sas   report_tables_cc.sas
          |                       |
          v                       v
   Supplementary_tables_    Supplementary_tables_
   new_SASdraft.docx        cc_SASdraft.docx
```

The imputed pipeline produces the results reported in the main text; the complete-case (`_cc`)
pipeline is the sensitivity analysis reported in the supplement.

---

## 2. Scripts

### `imputation.sas` (678 lines)

Builds one participant-level (wide) masterfile from the three cohorts, then imputes.

- **Inputs:** `metadata.xlsx` (questionnaires, cortisol `s0`–`s7` and `as1`–`as5`, VAS ratings, diet,
  age, BMI, fecal SCFAs), the three serum SCFA files, `microbiota.xlsx` (QMP genera, microbial load,
  diversity, enterotype).
- **Outputs:** `masterfile_raw.xlsx` (sheet `raw`) and `masterfile_imputed.xlsx` (sheet `imputed`).

Key decisions implemented in the code:

- Only serum samples of test day 1 and microbiota of timepoint 1 are used.
- Serum SCFAs are reshaped to wide: `acetate_k`, `propionate_k`, `butyrate_k`, where *k* is the
  sample number (cohort A has samples 1–4; cohorts B and C up to 12).
- Participant numbers are made unique across cohorts by adding 300 (cohort A) and 500 (cohort C);
  cohort B is unchanged.
- Only participants present in the serum **and** microbiota **and** metadata files are kept
  (inner merge).
- Imputation: `PROC MI`, MCMC under a multivariate normal model, EM starting values,
  `maxiter=1000`, ridge prior 0.75, `nimpute=50`, `seed=5623`. One joint model across all cohorts
  (study is not itself in the model). The model includes serum SCFAs (all 12 samples), alpha
  diversity, enterotype as a numeric code, moisture, microbial load, a subset of QMP genera,
  calprotectin, PANAS, PSS, BSS, cortisol, fecal SCFAs, diet variables, BMI, age and the VAS ratings.
- Implausible imputed values are clamped to the observed min/max of that variable **within the same
  cohort**.
- Serum samples 5–12 do not exist in cohort A; their imputed values are reset to missing.
- The 50 imputations are combined by taking the per-participant **mean** across datasets.

### `data_prep.sas` (1,174 lines) and `data_prep_cc.sas` (1,213 lines)

Turn the masterfile into analysis-ready variables. `data_prep_cc.sas` is the same script reading
`masterfile_raw.xlsx` and writing `*_cc.xlsx`.

- **Outputs:** `bc_std_masterfile`, `bc_AUC_mast`, `bc_AUC_car`, `bc_questionnaires` (`.xlsx`).

Processing steps, in order:

1. **Cohort assignment** from `ppNrs`; duplicate `ppNrs` dropped (`nodupkey`).
2. **Enterotype:** non-integer (imputed) values set to missing — one participant, `ppNrs` 521.
3. **Serum SCFA summaries per cohort:**
   - Cohort A: pre-stress = mean of samples 1–2; "all" = mean of samples 1–4; fasted = missing
     (no fasting sample exists).
   - Cohorts B and C: pre-stress = mean of samples 1–8; "all" = mean of samples 1–12;
     fasted = sample 1.
4. **Box-Cox transforms.** Lambdas were selected with `PROC TRANSREG` on the pooled data
   (dummy predictor `z = 0`) and are then **hard-coded** in the data steps. Serum and fecal SCFAs
   take no offset; fiber, alpha diversity, moisture, microbial load, QMP genera, PSS/PA/NA and AUCg
   take a `+1` offset; AUCi (which can be negative) takes `+211` (MAST) or `+337` (CAR).
   Lambda = 0 is implemented as `log()`. Simpson is logit-transformed; inverse Simpson is `1/Simpson`.
5. **Standardization** (`PROC STDIZE`, `method=std`, i.e. z-scores):
   - serum SCFAs, fecal SCFAs and fiber: **within cohort** (`by cohort`), because measurement
     methods and dietary instructions differed between cohorts;
   - alpha diversity, moisture and QMP genera: **across cohorts**.
   - Microbial load, PSS/PA/NA and the AUC variables are not standardized here.
6. **Composite totals** are sums of the already standardized components and are *not*
   re-standardized: serum SCFA totals (pre, all, fasted), fecal SCFA total, and the
   propionate-producer and butyrate-producer QMP totals.
7. **Sparse genera** are recoded to `*_qmp_bin` (1 = detected, 0 = undetected, missing preserved).
8. **Cortisol AUCs** (Pruessner et al., 2003) for the CAR (`as1`–`as5`) and the MAST (`s0`–`s7`).
   AUC is set to missing if any sample is missing.
9. **MAST file:** 11 participants with vasovagal reactions are removed
   (`ppNrs` 305, 316, 319, 338, 343, 344, 346, 349, 352, 360, 374). The CAR file keeps everyone.

### `analyses.sas` (2,012 lines) — the main analysis script

Runs in one of two modes. `%let mode = cc` (set by `analyses_cc.sas`) switches the input suffix to
`_cc`, the results file to `results_cc.xlsx` and the figure folder to `figures\cc`; the default mode
is `imputed`. The mode is resolved once by `%_set_mode` and persists for the SAS session, so the
complete-case run needs a **fresh session**.

Section order:

| Section | Content |
|---|---|
| 0 | Settings: paths (`&root`, `&labgascore`), `MODE`, `&ddir`, `&gpath`, `&sfx`, `&resfile`; `%include` of `%mixed_effectsize` |
| 1 | Import of the four `bc_*` analysis files |
| 2 | Exploratory correlations (listing only), then the correlation analysis behind Figure 2 |
| 3 | Cohort effects: one-way ANOVA with Tukey post hoc tests (listing only) |
| 4 | Model macros 1–4b (see §3) |
| 5 | SCFA models: MAST, CAR, VAS, then the seven cross-sectional outcomes |
| 6 | Binary-predictor macros 5–7 |
| 7 | Genus models via `%bact_outcome` |
| 8 | Alpha diversity and enterotype via `%alpha_outcome` |
| 9 | Exploratory (not preregistered): microbial load |
| 10 | Enterotype adjusted means; export of `results_all.xlsx` |

Section 5 also contains a block headed `INTERNAL COMPARISON ONLY: ORIGINAL (PUBLISHED)
SPECIFICATION`, which re-runs the propionate models the way they were specified in the original
submission. It is for checking the effect of the re-specification and is not reported.

### `analyses_cc.sas` (27 lines)

A wrapper: sets `%let mode = cc` and `%include`s `analyses.sas` from `&codedir`. Nothing else.

### `report_tables.sas` / `report_tables_cc.sas` (285 lines each)

Build the supplementary tables from `results_all.xlsx` / `results_cc.xlsx` and write them to Word
via ODS RTF. Output files are named `*_SASdraft.docx` so a run can never overwrite the hand-edited
supplement.

- Every model is classified into a **domain** (`FIBER`, `SCFA`, `FASTED`, `PRODUCERS`, `MOOD`,
  `ALPHA`, `ENTEROTYPE`) and an **outcome group** from its model tag; anything unclassified is
  dropped, which is how the exploratory models stay out of the tables.
- Layout per table: predictor row, a `× timepoint` row for repeated-measures models, then indented
  rows for cohort (F only), age, BMI, fiber and fecal moisture.
- Columns: F (df), Estimate ± SE, p, pHolm or pFDR, partial η².
  Estimate for the predictor is the slope averaged over timepoints (for binary predictors, detected
  minus undetected); multi-df tests (interactions, cohort, enterotype) show "–".
  Partial η² is shown only for predictor effects with p < .05.
- The script aborts if the results file cannot be read — e.g. if it is open in Excel — rather than
  writing an empty Word file.

---

## 3. Macro reference (`analyses.sas`)

All models are `PROC MIXED` with Kenward-Roger denominator degrees of freedom (`ddfm=kr2`).
Repeated-measures models use an unstructured within-participant covariance
(`repeated Snum / subject=ppNrs type=un`).

### Model macros

| Macro | Line | Purpose |
|---|---|---|
| `%long_mod` | 586 | Repeated-measures model, **continuous** predictor |
| `%cs_mod` | 636 | Cross-sectional model, continuous predictor |
| `%long_bin` | 1242 | Repeated-measures model, **categorical** predictor |
| `%cs_bin` | 1291 | Cross-sectional model, categorical predictor |

`%long_mod(data=, dv=, pred=, cov=, out=, label=, levels=-2 -1 0 1 2)`
Fits `dv = cov + Snum + pred + Snum*pred`. One `lsmeans Snum / at pred = <value>` statement per
value in `levels=`, which exists to generate the plotted simple slopes; genus and load models are
called with `levels=-2 0 2`. The `ESTIMATE 'avg'` is the predictor slope averaged over the *k*
timepoints — this is the quantity reported as the estimate, and it corresponds to what the
main-effect F tests.

`%long_bin(data=, dv=, pred=, cov=, out=, label=, ref=)`
Same model structure — `dv = cov + Snum + pred + Snum*pred` — but the predictor goes in the `CLASS`
statement and LS means are requested as `lsmeans Snum*pred`, i.e. one profile per group rather than
at fixed SD values. With `ref=` empty, `ESTIMATE 'avg'` is detected minus undetected averaged over
timepoints. With `ref=` given (enterotype, `ref=1`) no estimate is requested, so the effect is tested
only by its omnibus F and Est/SE stay missing. `%cs_bin` is the cross-sectional counterpart and adds
`lsmeans pred / diff cl`.

All four macros also write residual diagnostics to WORK (histogram, QQ plot, residual-vs-predicted),
compute partial η² via `%mixed_effectsize`, and append their results through `%collect`.

### Wrapper macros

| Macro | Line | Purpose |
|---|---|---|
| `%cs_outcome` | 1167 | All 13 SCFA/fiber models for one cross-sectional outcome |
| `%bact_outcome` | 1556 | All genus models for one outcome, both FDR families |
| `%alpha_outcome` | 1701 | Alpha diversity (3 metrics) + enterotype for one outcome |
| `%add_bact` / `%add_alpha` / `%add_load` | 1514 / 1668 / 1870 | Merge participant-level predictors onto the long outcome datasets |

`%bact_outcome(data=, dv=, tag=, lab=, kind=)` picks `%long_mod`/`%long_bin` for `kind=long` and
`%cs_mod`/`%cs_bin` for `kind=cs`, then runs:

- the propionate- and butyrate-producer composites (reported, not in any family);
- the 8 SCFA producers → family `&tag._prod` — six continuous, with **Prevotella** and
  **Akkermansia** as detected/undetected;
- 11 continuous plus 11 detected/undetected other genera → family `&tag._oth`.

### Correlation macros (Figure 2 and Supplementary)

| Macro | Line | Purpose |
|---|---|---|
| `%pcorr` | 246 | One correlation panel, unadjusted or partial |
| `%hm` | 300 | Heatmap of a panel |
| `%corr_set` | 340 | Both panels + labels + Holm + export |

`%corr_set(partial=0)` produces the unadjusted Pearson correlations of **Figure 2**;
`%corr_set(partial=1)` produces the partial correlations reported in the supplement, adjusted for
cohort (two dummies), age,
BMI, fiber intake and fecal moisture. Two panels: four butyrate producers plus the composite against
serum (pre-stress) and fecal butyrate; four propionate producers plus the composite against serum
and fecal propionate. Listwise complete cases within each panel. Stars on the heatmaps are
uncorrected p; the exported tables carry Holm correction within each SCFA over the four genera
(composites excluded, so the family size is 4).


### Bookkeeping macros

| Macro | Line | Purpose |
|---|---|---|
| `%fdr` | 752 | Multiple-testing correction over a family of models |
| `%collect` | 803 | Append one model's results to `RESULTS_ALL` |
| `%ent_lsm` | 1928 | Adjusted means per enterotype |

`%fdr(name=, sets=)` stacks the `t3_*` datasets of a family, deletes the time, cohort and covariate
rows so that only the predictor main effect (and `Snum*predictor` in repeated models) remains, and
runs `PROC MULTTEST` with both `fdr` and `holm`. Both adjusted p-values are always computed and
exported; **which one is reported** differs by family — Holm for the SCFA families, Benjamini-Hochberg
FDR for the genus, diversity and load families.

`%collect(out=, label=, cov=)` assigns every Type 3 effect a ROLE (time, cohort, covariate,
interaction, predictor), fills Est/SE for covariates from the solution and for the predictor from
the averaged estimate, and computes `partial_eta2 = NumDF*F / (NumDF*F + DenDF)`. `MSEQ` records the
run order of the model and `ORDER` the row within it, which is what makes the exported table
reproduce the intended order.

### Graph macros

`%graph_long` (682) plots LS means ± 1 SE per timepoint at −2 SD / mean / +2 SD;
`%graph_bin` (1338) does the same with one line per detection group; `%graph_ent` (1723) one line per
enterotype. All write EMF at 500 DPI to `&gpath` and reset `ods listing gpath` to WORK afterwards, so
that stray plots never land in OneDrive.

---

## 4. Naming conventions

| Pattern | Meaning |
|---|---|
| `bc_*` | Box-Cox transformed (and, for most predictors, standardized) |
| `*_qmp` | Quantitative microbiome profiling abundance |
| `*_qmp_bin` | Detected (1) / undetected (0) recode of a sparse genus |
| `*_pre` | Pre-stress serum average (samples 1–2 in cohort A, 1–8 in B and C) |
| `*_fast` | Fasting serum sample (sample 1; cohorts B and C only) |
| `*_total` | Sum of standardized components, not re-standardized |
| `Snum` | Timepoint index within participant |
| `ppNrs` | Participant number (unique across cohorts after `imputation.sas`) |
| `&sfx` | Empty in imputed mode, `_cc` in complete-case mode |

Per-model output datasets, where `<out>` is the model's `out=` name:

| Dataset | Content |
|---|---|
| `<out>` | LS means |
| `t3_<out>` | Type 3 tests |
| `sf_<out>` | Fixed-effect solution |
| `est_<out>` | The averaged `'avg'` estimate |
| `pm_<out>` | Predicted values and studentized residuals |
| `es_<out>` | Partial η² |
| `d_<out>` | Pairwise differences (cross-sectional categorical models only) |

Model tags: a bare tag (`mast`, `aucg`, `pss`, …) is an SCFA/fiber model, `…b` a genus model
(`mastb`, `aucgb`), `…a` an alpha-diversity or enterotype model (`masta`, `aucga`), `…l` a microbial
load model (`mastl`). The genus suffix identifies the predictor (`_prev`, `_akk`, `_bac`, `_ali`, …).

---

## 5. Statistical conventions

**Covariate sets** (all include cohort as a fixed effect, plus age and BMI):

| Macro variable | Adds | Used for |
|---|---|---|
| `&cov_fib` | — | Fiber intake models |
| `&cov_scfa` | fiber | Serum SCFA models |
| `&cov_fecal` | fiber, fecal moisture | Fecal SCFA models |
| `&cov_bact` | fiber, fecal moisture | Genus models |
| `&cov_alpha` | fiber, fecal moisture | Alpha diversity, enterotype |
| `&cov_load` | fiber, fecal moisture | Microbial load (exploratory) |

**Correction families.** Holm within each SCFA family (the three individual SCFAs per sample type:
`&tag._pre`, `&tag._fast`, `&tag._fecal`); Benjamini-Hochberg FDR within the genus families
(`&tag._prod`, `&tag._oth`), the alpha-diversity family (`&tag._alpha`) and the load family.
Totals, composites, fiber and enterotype are reported uncorrected and sit in no family — in the
exported results their `family`, `p_fdr` and `p_holm` are missing.

**Effect sizes.** Partial η², computed in `%collect` as `NumDF*F / (NumDF*F + DenDF)`.

---

## 6. Running the code

The data are not in this repository (see §8). With access to them:

0. Set the paths at the top of each script (see **Paths** below).
1. `imputation.sas`
2. `data_prep.sas`, then `data_prep_cc.sas`
3. `analyses.sas` — then **start a fresh SAS session** and run `analyses_cc.sas`
   (`MODE` is global and persists within a session)
4. `report_tables.sas` and `report_tables_cc.sas`

Close `results_all.xlsx` in Excel before step 4, or the script will abort by design.

### External dependencies

- **SAS 9.4 with SAS/STAT.**
- **`%mixed_effectsize`** from LaBGAScore
  ([`stats_tools/sas_macros/mixed_effectsize.sas`](https://github.com/labgas/LaBGAScore/tree/main/stats_tools/sas_macros)),
  `%include`d by `analyses.sas` from `&labgascore`. Clone
  [labgas/LaBGAScore](https://github.com/labgas/LaBGAScore) and point `&labgascore` at the clone.
  The results were produced with the version at LaBGAScore commit `521a91e` (2 September 2026);
  `git checkout 521a91e -- stats_tools/sas_macros` restores exactly that version. LaBGAScore is
  licensed under GPL-3.0 and is not included here.

### Paths

All paths are set at the top of the scripts; nothing further down needs editing.

| Script | Macro variable | Points at |
|---|---|---|
| `imputation.sas`, `data_prep.sas`, `data_prep_cc.sas`, `analyses.sas`, `report_tables.sas`, `report_tables_cc.sas` | `&root` | the folder that holds `data\` (all input and output `.xlsx` files) and `figures\` (`figures\cc\` for the complete-case run); the Word drafts from `report_tables*.sas` are written to `&root` itself |
| `analyses.sas` | `&labgascore` | a local clone of LaBGAScore |
| `analyses_cc.sas` | `&codedir` | the folder that holds `analyses.sas` (this repository) |

`analyses.sas` derives `&ddir` (`&root\data`) and `&gpath` (`&root\figures` or `&root\figures\cc`)
from `&root`. The scripts themselves can live anywhere; the data folder must be called `data`.

If a path contains an apostrophe, write it as `%'` inside `%str()`, e.g.
`%let root = %str(C:\Users\me\Jane Doe%'s files\rebuttal);`. A bare apostrophe leaves SAS waiting
for a closing quote.

---

## 7. Where each result comes from

### Figures

| Figure | Produced by | Output file |
|---|---|---|
| 1 — study design | Not generated by code (drawn separately) | — |
| 2 — correlation heatmaps, butyrate (a) and propionate (b) | `%corr_set(partial=0)` → `%hm` | `figures\graphs\butyrate_unadjusted_correlations.svg`, `propionate_unadjusted_correlations.svg` |
| 3 — cortisol at ±2 SD of pre-stress propionate, MAST (a) and CAR (b) | `%graph_long` on `mast_pro_pre` / `car_pro_pre` | `mast_propionate_pre.emf`, `car_propionate_pre.emf` |
| 4 — MAST cortisol by propionate-producing genera (a) and composite (b) | `%graph_bin` on `mastb_akk`, `mastb_prev`; `%graph_long` on `mastb_ali`, `mastb_bac`, `mastb_ptot` | `mast_akkermansia.emf`, `mast_prevotella.emf`, `mast_alistipes.emf`, `mast_bacteroides.emf`, `mast_propionateprod.emf` |
| 5 — self-reported stress by *Dialister* detection | `%graph_bin(lsm=vasb_dia)` | `vas_dialister.emf` |

### Supplementary tables

`report_tables.sas` emits one table per **predictor domain × outcome group**, in the order below,
numbering them `S1`, `S2`, … sequentially as it goes (`&tabno`). Outcome groups within each domain
are always in this order: MAST cortisol, MAST AUCs, CAR cortisol, CAR AUCs, VAS stress,
PSS/PANAS — so the position of any table follows from its domain and outcome.

| Order | Domain | Content | Correction reported |
|---|---|---|---|
| 1 | `FIBER` | Dietary fiber intake | none |
| 2 | `SCFA` | Pre-stress serum and fecal SCFAs | Holm |
| 3 | `FASTED` | Fasting serum SCFAs (cohorts B and C) | Holm |
| 4 | `PRODUCERS` | SCFA-producing genera + composites | BH FDR |
| 5 | `MOOD` | Mood-related genera | BH FDR |
| 6 | `ALPHA` | Alpha diversity metrics | BH FDR |
| 7 | `ENTEROTYPE` | Enterotype (reference: *Bacteroides* 1) | none |

A domain × outcome combination with no rows is skipped, so the numbering is contiguous but the
count is not fixed at 42.

**The numbers in the SAS draft are not the numbers in the submitted supplement.** The draft starts
at `S1`; in the supplement these tables sit inside a longer sequence. Match them by caption, not by
number.

### Supplementary content from elsewhere

| Content | Source |
|---|---|
| Partial correlations of producers with SCFAs | `%corr_set(partial=1)` → `corr_partial.xlsx` |
| Complete-case versions of all of the above | the `_cc` pipeline → `*_cc.xlsx`, `figures\cc\` |

### Main text

Every F, p, partial η² and estimate quoted in the Results comes from `results_all.xlsx`, which
holds one row per effect per model with both corrected p-values attached. `results_cc.xlsx` is its
complete-case counterpart.

---

## 8. Data availability

This repository contains the analysis code only. Due to the sensitive nature of the health data,
ethical approval conditions and the EU General Data Protection Regulation (GDPR), raw data are not
publicly available. Pseudonymized data and analysis outputs are available to qualified researchers
for non-commercial research under a data transfer agreement with KU Leuven
(contact: [boushra.dalile@kuleuven.be](mailto:boushra.dalile@kuleuven.be)).

---

## 9. License and citation

The code is released under the [MIT License](LICENSE), © 2026 KU Leuven. The `%mixed_effectsize`
macro it depends on is part of LaBGAScore (GPL-3.0) and is not distributed here.

If you use this code, please cite the article above. Citation metadata for the code itself are in
[`CITATION.cff`](CITATION.cff); GitHub shows them under **Cite this repository**. Each release is
archived on Zenodo: [10.5281/zenodo.25202282](https://doi.org/10.5281/zenodo.25202282) for all
versions, [10.5281/zenodo.25202283](https://doi.org/10.5281/zenodo.25202283) for v1.0.0, the
version that produced the published results.
