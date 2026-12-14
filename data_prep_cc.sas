
/*=====================================================================
  data_prep_cc.sas

  PROJECT:
  Inter-Individual Differences in Multi-Modal Stress Responses are associated with Short-Chain Fatty Acids and Gut Microbial Genera in Healthy Men
  (Translational Psychaitry Resubmission)

  Data preparation of the IMPUTED pooled dataset
  Author: Annalena Fuchs, 30.11.2026

  PURPOSE:
    Complete-case version of data_prep.sas
 	Prepare analysis-ready variables (transformed, standardized,
    summarized) from the imputed masterfile of three pooled cohorts of
    healthy men:
      SCFA     = cohort A (NCT03688854), ppNrs 300-399
      Vezel    = cohort B (NCT04522258), ppNrs below 100
      Butyrate = cohort C (NCT04722549), ppNrs above 400

  PIPELINE POSITION:
    imputation.sas -> data_prep_cc.sas (this script) -> analyses_cc.sas
    (complete-case counterpart of imputed pipeline)

  INPUT:
    masterfile_raw.xlsx (cleaned, non-imputed data, exported from imputation.sas)

  OUTPUTS (all in the same data folder):
    bc_std_masterfile_cc.xlsx  transformed + standardized predictors
                              (SCFAs, fiber, alpha diversity, moisture,
                               QMP genera, binary genera, totals) and
                               Box-Cox PSS/PA/NA
    bc_AUC_mast_cc.xlsx        as above + cortisol AUCg/AUCi for the MAST
                               and the CAR; participants with vasovagal
                               reactions removed
    bc_AUC_car_cc.xlsx         as above + cortisol AUCg/AUCi, all
                               participants
    bc_questionnaires_cc.xlsx  copy of the masterfile after the PSS/PA/NA
                               Box-Cox transforms

  MISSING DATA: values are left missing. No listwise deletion is done here; 
                each model in analyses_cc.sas uses the participants with an 
                observed predictor and covariates.                     
                - SCFA means use MEAN(), i.e. the available samples only.      
                - Sums of z-scores (totals) are missing if any part is missing.
                - Cortisol AUCs are missing if any sample is missing.          
                - Detected/undetected genus flags are missing if QMP missing.

  KEY PROCESSING DECISIONS (as implemented below):
    - Cohort assigned from ppNrs; duplicate ppNrs removed (nodupkey).
    - Enterotype_num: non-integer (imputed) values set to missing.
    - Serum SCFA summaries per cohort:
        SCFA cohort:           pre = mean of samples 1-2,
                               all = mean of samples 1-4,
                               fasted = missing (not available)
        Vezel/Butyrate cohort: pre = mean of samples 1-8,
                               all = mean of samples 1-12,
                               fasted = sample 1
    - Box-Cox transforms: lambdas were selected with PROC TRANSREG on
      the pooled data (dummy predictor z = 0) and are hard-coded in the
      subsequent data steps. Serum/fecal SCFAs: no offset. Fiber, alpha
      diversity, moisture, microbial load, QMP genera, PSS/PA/NA, AUCg:
      +1 offset. AUCi (can be negative): offset of +211 (MAST) or +337
      (CAR). Lambda = 0 is implemented as log().
    - Simpson: logit transform; inverse Simpson computed as 1/Simpson.
    - Standardization (PROC STDIZE, method=std, i.e. z-scores):
        serum and fecal SCFAs and fiber: WITHIN cohort (by cohort),
          because measurement methods/instructions differed;
        alpha diversity, moisture and QMP genera: ACROSS cohorts.
    - Totals are sums of the standardized components (not
      re-standardized): serum SCFA totals (pre, all, fasted), fecal SCFA
      total, propionate-producer and butyrate-producer QMP totals.
    - Sparse genera are recoded as detected (1) / undetected (0)
      *_qmp_bin variables.
    - Cortisol AUCg/AUCi (Pruessner et al., 2003) for the cortisol
      awakening response (as1-as5) and the MAST (s0-s7); AUC is set to
      missing if any sample is missing.
    - MAST file: 11 participants with vasovagal reactions removed
      (ppNrs 305 316 319 338 343 344 346 349 352 360 374).
=====================================================================*/

/* 0. send automatic plots (Box-Cox, histograms, residual plots) to the temporary WORK folder, not OneDrive */
ods listing gpath="%sysfunc(pathname(work))";

/* ------------------- */
/* 1. DATA PREPARATION */
/* ------------------- */

/*---- 1a. IMPORT NON-IMPUTED MASTERFILE ----*/
/* Import data from local file (masterfile_raw.xlsx, written by imputation.sas) */
proc import datafile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\masterfile_raw.xlsx"
	out= masterfile
	dbms=xlsx
	replace;
	getnames=yes;
run; 

/*---- 1b. ASSIGN COHORT FROM PARTICIPANT NUMBER ----*/
/* Sort participants into cohort */
/* Cohort naming: internal trial names map to manuscript cohorts as follows:
   SCFA    = Cohort A (NCT03688854)
   Vezel     = Cohort B (NCT04522258)
   Butyrate = Cohort C (NCT04722549) */ 
data masterfile;
	set masterfile;
		if ppNrs < 100 then cohort = "vezel";
		if ppNrs > 299 AND ppNrs < 400 then cohort = "SCFA";
		if ppNrs > 400 then cohort = "butyrate";
run;

/*---- 1c. REMOVE DUPLICATE PARTICIPANT ROWS ----*/
/* Keep one row per ppNrs (NODUPKEY) */
proc sort data=masterfile out=masterfile_cl nodupkey;
	by ppNrs;
run;

/*---- 1d. ENTEROTYPE ----*/
/* Enterotype is categorical: an imputed (averaged) value is not a valid category -> set to missing (1 participant, ppNrs 521) */
/* Kept from data_prep.sas; on non-imputed data this guard should change nothing */
data masterfile_cl;
	set masterfile_cl;
	if Enterotype_num ne round(Enterotype_num) then Enterotype_num = .;
run;

/* List variables in the cleaned file */
proc contents data=masterfile_cl;
run;

/*---- 2. DATA EXPLORATION (raw distributions, no data changes) ----*/
/* ---------------------------------------- */
/* ---------------------------------------- */
/* ----------- DATA EXPLORATION ----------- */
/* ---------------------------------------- */
/* ---------------------------------------- */

/* Normality tests, histograms and ranges per variable group */
/* Fecal parameters */
proc univariate data = masterfile_cl normal; 
	var observed calpro bss moisture shannon simpson; 
	histogram observed calpro bss moisture shannon simpson / normal; 
run; 

proc means data=masterfile_cl mean min max; 
	var observed calpro bss moisture shannon simpson;
run; 

/* Serum SCFAs, samples 1-12 (SCFA cohort has samples 1-4 only) */

/* Acetate */
proc univariate data = masterfile_cl normal; 
	var acetate_1 acetate_2 acetate_3 acetate_4 acetate_5 acetate_6 acetate_7 acetate_8 acetate_9 acetate_10 acetate_11 acetate_12; 
	histogram  acetate_1 acetate_2 acetate_3 acetate_4 acetate_5 acetate_6 acetate_7 acetate_8 acetate_9 acetate_10 acetate_11 acetate_12 / normal; 
	qqplot  acetate_1 acetate_2 acetate_3 acetate_4 acetate_5 acetate_6 acetate_7 acetate_8 acetate_9 acetate_10 acetate_11 acetate_12 / normal(mu=est sigma=est); 
run; 

proc means data=masterfile_cl mean min max; 
	var acetate_1 acetate_2 acetate_3 acetate_4 acetate_5 acetate_6 acetate_7 acetate_8 acetate_9 acetate_10 acetate_11 acetate_12;
run; 

/* Butyrate */ 
proc univariate data = masterfile_cl normal; 
	var butyrate_1 butyrate_2 butyrate_3 butyrate_4 butyrate_5 butyrate_6 butyrate_7 butyrate_8 butyrate_9 butyrate_10 butyrate_11 butyrate_12; 
	histogram  butyrate_1 butyrate_2 butyrate_3 butyrate_4 butyrate_5 butyrate_6 butyrate_7 butyrate_8 butyrate_9 butyrate_10 butyrate_11 butyrate_12 / normal; 
	qqplot  butyrate_1 butyrate_2 butyrate_3 butyrate_4 butyrate_5 butyrate_6 butyrate_7 butyrate_8 butyrate_9 butyrate_10 butyrate_11 butyrate_12 / normal(mu=est sigma=est); 
run; 

proc means data=masterfile_cl mean min max; 
	var butyrate_1 butyrate_2 butyrate_3 butyrate_4 butyrate_5 butyrate_6 butyrate_7 butyrate_8 butyrate_9 butyrate_10 butyrate_11 butyrate_12;
run; 

/* Propionate */ 
proc univariate data = masterfile_cl normal; 
	var propionate_1 propionate_2 propionate_3 propionate_4 propionate_5 propionate_6 propionate_7 propionate_8 propionate_9 propionate_10 propionate_11 propionate_12; 
	histogram  propionate_1 propionate_2 propionate_3 propionate_4 propionate_5 propionate_6 propionate_7 propionate_8 propionate_9 propionate_10 propionate_11 propionate_12 / normal; 
	qqplot  propionate_1 propionate_2 propionate_3 propionate_4 propionate_5 propionate_6 propionate_7 propionate_8 propionate_9 propionate_10 propionate_11 propionate_12 / normal(mu=est sigma=est); 
run; 

proc means data=masterfile_cl mean min max; 
	var propionate_1 propionate_2 propionate_3 propionate_4 propionate_5 propionate_6 propionate_7 propionate_8 propionate_9 propionate_10 propionate_11 propionate_12;
run; 

/* Fecal SCFAs */ 
proc univariate data = masterfile_cl normal; 
	var fecalacetate fecalpropionate fecalbutyrate; 
	histogram fecalacetate fecalpropionate fecalbutyrate / normal; 
run; 

proc means data = masterfile_cl; 
	var fecalacetate fecalpropionate fecalbutyrate;
run; 

/* Questionnaires */
proc univariate data = masterfile_cl normal; 
	var pss pa na stress dass_total anxiety depression; 
	histogram pss pa na stress dass_total anxiety depression / normal; 
run; 

proc means data=masterfile_cl mean min max; 
	var pss pa na stress dass_total anxiety depression;
run; 

/* Bacteria: quantitative microbiome profiling (QMP) genus abundances */
proc univariate data = masterfile_cl normal; 
var g_Bacteroides_qmp g_Prevotella_qmp g_Alistipes_qmp g_Akkermansia_qmp g_Eubacterium_qmp g_Roseburia_qmp g_Anaerostipes_qmp g_Coprococcus_qmp 
g_Faecalibacterium_qmp g_Subdoligranulum_qmp g_Butyricicoccus_qmp g_Butyrivibrio_qmp g_Dialister_qmp g_Fusicatenibacter_qmp g_Gemmiger_qmp g_Odoribacter_qmp g_Oscillibacter_qmp
g_Victivallis_qmp g_Anaerotruncus_qmp g_Clostridium_III_qmp g_Clostridium_IV_qmp g_Clostridium_XI_qmp g_Clostridium_XVIII_qmp g_Clostridium_XlVa_qmp g_Clostridium_XlVb_qmp g_Clostridium_sensu_qmp
g_Eggerthella_qmp g_Enterococcus_qmp g_Flavonifractor_qmp g_Holdemanella_qmp g_Hungatella_qmp g_Parabacteroides_qmp g_Streptococcus_qmp g_Bifidobacterium_qmp g_Ruminococcus_qmp g_Lactobacillus_qmp;
histogram g_Bacteroides_qmp g_Prevotella_qmp g_Alistipes_qmp g_Akkermansia_qmp g_Eubacterium_qmp g_Roseburia_qmp g_Anaerostipes_qmp g_Coprococcus_qmp 
g_Faecalibacterium_qmp g_Subdoligranulum_qmp g_Butyricicoccus_qmp g_Butyrivibrio_qmp g_Dialister_qmp g_Fusicatenibacter_qmp g_Gemmiger_qmp g_Odoribacter_qmp g_Oscillibacter_qmp
g_Victivallis_qmp g_Anaerotruncus_qmp g_Clostridium_III_qmp g_Clostridium_IV_qmp g_Clostridium_XI_qmp g_Clostridium_XVIII_qmp g_Clostridium_XlVa_qmp g_Clostridium_XlVb_qmp g_Clostridium_sensu_qmp
g_Eggerthella_qmp g_Enterococcus_qmp g_Flavonifractor_qmp g_Holdemanella_qmp g_Hungatella_qmp g_Parabacteroides_qmp g_Streptococcus_qmp g_Bifidobacterium_qmp g_Ruminococcus_qmp g_Lactobacillus_qmp; 
run; 

/*---- 3. INDEPENDENT VARIABLES: SERUM SCFA SUMMARIES ----*/
/* ---------------------------------------- */
/* ---------------------------------------- */
/* DATA PREPARATION - INDEPENDENT VARIABLES */
/* ---------------------------------------- */
/* ---------------------------------------- */

/*-----------------------------------------------------------
  Pre-stress average and fasted SCFA levels
  - scfa study:            mean of timepoints 1-2
  - vezel/butyrate study:  mean of timepoints 1-8
  _all (mean over all samples):
  - scfa study:            timepoints 1-4
  - vezel/butyrate study:  timepoints 1-12
  _fasted: timepoint 1 (vezel/butyrate only; missing for scfa)
  MEAN() ignores missing samples, so each average uses the
  samples the participant actually has.
  Note: "butyr" only matches cohort "butyrate" if cohort has
  length 5 (set by its first assignment "vezel" in section 1b,
  unless the input file already contains a cohort column).
-----------------------------------------------------------*/
data masterfile_cl;
    set masterfile_cl;
    if cohort = "SCFA" then do;
        acetate_pre    = mean(of acetate_1-acetate_2);
        propionate_pre = mean(of propionate_1-propionate_2);
        butyrate_pre   = mean(of butyrate_1-butyrate_2);
		acetate_all = mean(of acetate_1-acetate_4);
		propionate_all = mean(of propionate_1-propionate_4);
		butyrate_all = mean(of butyrate_1-butyrate_4);
		acetate_fasted    = .;
        propionate_fasted = .;
        butyrate_fasted   = .;
    end;
    else if cohort in ("vezel", "butyr") then do;
        acetate_pre    = mean(of acetate_1-acetate_8);
        propionate_pre = mean(of propionate_1-propionate_8);
        butyrate_pre   = mean(of butyrate_1-butyrate_8);
		acetate_all    = mean(of acetate_1-acetate_12);
        propionate_all = mean(of propionate_1-propionate_12);
        butyrate_all   = mean(of butyrate_1-butyrate_12);
		acetate_fasted    = acetate_1;
        propionate_fasted = propionate_1;
        butyrate_fasted   = butyrate_1;
    end;
run;

/* check: fasted should be all missing for scfa */
proc means data=masterfile_cl n nmiss min mean max;
    class cohort;
    var acetate_pre propionate_pre butyrate_pre
        acetate_fasted propionate_fasted butyrate_fasted;
run;

/*---- 4. BOX-COX TRANSFORMS: SERUM AND FECAL SCFAS, FIBER ----*/
/* ------------------- */
/* ------------------- */
/* DATA TRANSFORMATION */
/* ------------------- */
/* ------------------- */

/* Working copy for the Box-Cox step */
data bc_masterfile;
	set masterfile_cl;
run;

proc sort data=bc_masterfile;
	by cohort;
run;

/* Dummy constant predictor z=0: TRANSREG then estimates only the optimal
   Box-Cox lambda of the outcome (intercept-only model). MAXITER=0 and
   NOZEROCONSTANT keep the fit to lambda selection. TRANSREG has no BY
   statement, so lambdas are estimated on the pooled cohorts. The chosen
   lambda is applied in the DATA step that follows each TRANSREG:
   (x**lambda - 1)/lambda, or log(x) for lambda 0. PARAMETER= is the shift
   added before transforming (0 for strictly positive variables, 1 when
   zeros occur, so those use x + 1). */
data bc_masterfile;
	set bc_masterfile;
	z=0;
run;

/* ----------------------- */
/* BOX-COX TRANSFORM SCFAS */
/* ----------------------- */

/* Serum acetate pre-stress: lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(acetate_pre/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_acetate_pre = ((acetate_pre)**0.25 -1)/0.25;   /* CC: lambda 0.25 */
run;

/* Serum propionate pre-stress: lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(propionate_pre/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_propionate_pre = log(propionate_pre); 
run;

/* Serum butyrate pre-stress: lambda -0.5 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(butyrate_pre/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_butyrate_pre = ((butyrate_pre)**-0.5 -1)/-0.5;   /* CC: lambda -0.5 */
run;

/* Check transformed data */ 
proc univariate data=bc_masterfile normal;
	var bc_acetate_pre bc_propionate_pre bc_butyrate_pre;
	histogram bc_acetate_pre bc_propionate_pre bc_butyrate_pre / normal lognormal (sigma=est theta=est zeta=est);
run;

/* Serum acetate all samples: lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(acetate_all/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_acetate_all = log(acetate_all);   /* CC: lambda 0 */
run;

/* Serum propionate all samples: lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(propionate_all/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_propionate_all = log(propionate_all); 
run;

/* Serum butyrate all samples: lambda -0.5 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(butyrate_all/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_butyrate_all = ((butyrate_all)**-0.5 -1)/-0.5; 
run;

/* Check transformed data */ 
proc univariate data=bc_masterfile normal;
	var bc_acetate_all bc_propionate_all bc_butyrate_all;
	histogram bc_acetate_all bc_propionate_all bc_butyrate_all / normal lognormal (sigma=est theta=est zeta=est);
run;

/* Serum acetate fasted (Vezel and Butyrate only): lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(acetate_fasted/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_acetate_fast = log(acetate_fasted);   /* CC: lambda 0 */
run;

/* Serum propionate fasted: lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(propionate_fasted/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_propionate_fast = ((propionate_fasted)**0.25 -1)/0.25; 
run;

/* Serum butyrate fasted: lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(butyrate_fasted/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_butyrate_fast = log(butyrate_fasted); 
run;

/* Check transformed data */ 
proc univariate data=bc_masterfile normal;
	var bc_acetate_fast bc_propionate_fast bc_butyrate_fast;
	histogram bc_acetate_fast bc_propionate_fast bc_butyrate_fast / normal lognormal (sigma=est theta=est zeta=est);
run;

/* Fecal acetate: lambda 0.5 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(fecalacetate/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_fecalacetate = ((fecalacetate)**0.5 -1)/0.5;
run;

/* Fecal propionate: lambda 0.5 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(fecalpropionate/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_fecalpropionate = ((fecalpropionate)**0.5 -1)/0.5;
run;

/* Fecal butyrate: lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(fecalbutyrate/parameter=0) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_fecalbutyrate = ((fecalbutyrate)**0.25 -1)/0.25;
run;

/* Check transformed data */ 
proc univariate data=bc_masterfile normal;
	var bc_fecalacetate bc_fecalpropionate bc_fecalbutyrate;
	histogram bc_fecalacetate bc_fecalpropionate bc_fecalbutyrate/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* FIBER (dietary fiber intake): shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant; 
	model BoxCox(fiber/parameter=1) = identity(z); 
run; 

data bc_masterfile;
	set bc_masterfile;
	bc_fiber = ((fiber + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile normal;
	var bc_fiber; 
	histogram bc_fiber / normal lognormal (sigma=est theta=est zeta=est);
run; 

/*---- 5. TRANSFORMS: ALPHA DIVERSITY, MOISTURE, MICROBIAL LOAD ----*/
/* ---------------------------------- */
/* BOX-COX TRANSFORM FECAL PARAMETERS */
/* ---------------------------------- */

/* Observed richness: shift +1, lambda 0.75 */

proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(observed/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_observed = ((observed + 1)**0.75 -1)/0.75; 
run;

/* Shannon: shift +1, lambda 3 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(Shannon/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Shannon = ((Shannon + 1)**3 -1)/3;
run;

/* Simpson - logit transformation (bounded 0-1 index, no Box-Cox) */

data bc_masterfile; 
    set bc_masterfile;
    logit_Simpson = log(Simpson / (1 - Simpson));
run;

/* Moisture: shift +1, lambda -0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(Moisture/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_moisture = ((moisture + 1)**-0.25 -1)/-0.25;
run;

/* Microbial load (cells per g feces): shift +1, lambda 0.75 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant; 
	model BoxCox(Cells_g_of_fecal_sample/parameter=1) = identity(z); 
run; 

data bc_masterfile;
	set bc_masterfile;
	bc_microbial_load = ((Cells_g_of_fecal_sample + 1)**0.75 -1)/0.75;
run;

/* Check transformed data */ 
proc univariate data=bc_masterfile normal;
	var bc_shannon bc_moisture logit_simpson bc_observed bc_microbial_load;
	histogram bc_shannon bc_moisture logit_simpson bc_observed bc_microbial_load / normal lognormal (sigma=est theta=est zeta=est);
run;

/* CREATE SIMPSONS INVERSE (1/Simpson; missing if Simpson is 0 or missing) */

data bc_masterfile; 
	set bc_masterfile; 
	if Simpson > 0 then simpson_inv = 1 / simpson;
	else simpson_inv = .;
run; 

proc means data= bc_masterfile min max; 
	var simpson simpson_inv; 
run; 

/*---- 6. BOX-COX TRANSFORMS: QMP GENUS ABUNDANCES ----*/
/*----------------------------*/
/* BOX-COX TRANSFORM BACTERIA */
/*----------------------------*/

/* ---------------------- */
/* TRANSFORM BACTERIA QMP */
/* ---------------------- */

/* Each genus below: TRANSREG lambda estimate on g_X_qmp + 1 (zeros occur),
   DATA step creates bc_X_qmp with the chosen lambda, UNIVARIATE checks it */

/* bc-transform g_Bacteroides_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Bacteroides_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Bacteroides_qmp = ((g_Bacteroides_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Bacteroides_qmp;
	histogram bc_Bacteroides_qmp / normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Alistipes_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Alistipes_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Alistipes_qmp = ((g_Alistipes_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Alistipes_qmp;
	histogram bc_Alistipes_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Roseburia_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Roseburia_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Roseburia_qmp = ((g_Roseburia_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Roseburia_qmp;
	histogram bc_Roseburia_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Anaerostipes_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Anaerostipes_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Anaerostipes_qmp = ((g_Anaerostipes_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Anaerostipes_qmp;
	histogram bc_Anaerostipes_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Coprococcus_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Coprococcus_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Coprococcus_qmp = log(g_Coprococcus_qmp + 1);   /* CC: lambda 0 */
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Coprococcus_qmp;
	histogram bc_Coprococcus_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Faecalibacterium_qmp: shift +1, lambda 0.5 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Faecalibacterium_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Faecalibacterium_qmp = ((g_Faecalibacterium_qmp + 1)**0.5 -1)/0.5;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Faecalibacterium_qmp;
	histogram bc_Faecalibacterium_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Butyricicoccus_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Butyricicoccus_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Butyricicoccus_qmp = ((g_Butyricicoccus_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Butyricicoccus_qmp;
	histogram bc_Butyricicoccus_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Fusicatenibacter_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Fusicatenibacter_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Fusicatenibacter_qmp = ((g_Fusicatenibacter_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Fusicatenibacter_qmp;
	histogram bc_Fusicatenibacter_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Gemmiger_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Gemmiger_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Gemmiger_qmp = ((g_Gemmiger_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Gemmiger_qmp;
	histogram bc_Gemmiger_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Oscillibacter_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Oscillibacter_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Oscillibacter_qmp = log(g_Oscillibacter_qmp + 1);
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Oscillibacter_qmp;
	histogram bc_Oscillibacter_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Clostridium_IV_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Clostridium_IV_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Clostridium_IV_qmp = ((g_Clostridium_IV_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Clostridium_IV_qmp;
	histogram bc_Clostridium_IV_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Clostridium_XVIII_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Clostridium_XVIII_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Clostridium_XVIII_qmp = log(g_Clostridium_XVIII_qmp + 1);
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Clostridium_XVIII_qmp;
	histogram bc_Clostridium_XVIII_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Clostridium_XlVa_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Clostridium_XlVa_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Clostridium_XlVa_qmp = log(g_Clostridium_XlVa_qmp + 1);
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Clostridium_XlVa_qmp;
	histogram bc_Clostridium_XlVa_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Clostridium_XlVb_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Clostridium_XlVb_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Clostridium_XlVb_qmp = log(g_Clostridium_XlVb_qmp + 1);
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Clostridium_XlVb_qmp;
	histogram bc_Clostridium_XlVb_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Parabacteroides_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Parabacteroides_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Parabacteroides_qmp = log(g_Parabacteroides_qmp + 1);
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Parabacteroides_qmp;
	histogram bc_Parabacteroides_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Bifidobacterium_qmp: shift +1, lambda 0 (log) */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Bifidobacterium_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Bifidobacterium_qmp = log(g_Bifidobacterium_qmp + 1);
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Bifidobacterium_qmp;
	histogram bc_Bifidobacterium_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Ruminococcus_qmp: shift +1, lambda 0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Ruminococcus_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Ruminococcus_qmp = ((g_Ruminococcus_qmp + 1)**0.25 -1)/0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Ruminococcus_qmp;
	histogram bc_Ruminococcus_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Akkermansia_qmp: shift +1, lambda -0.75 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Akkermansia_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Akkermansia_qmp = ((g_Akkermansia_qmp + 1)**-0.75 -1)/-0.75;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Akkermansia_qmp;
	histogram bc_Akkermansia_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/* bc-transform g_Prevotella_qmp: shift +1, lambda -0.25 */
proc transreg data=bc_masterfile maxiter=0 nozeroconstant;
   model BoxCox(g_Prevotella_qmp/parameter=1) = identity(z);
run;

data bc_masterfile;
	set bc_masterfile;
	bc_Prevotella_qmp = ((g_Prevotella_qmp + 1)**-0.25 -1)/-0.25;
run;

proc univariate data=bc_masterfile freq normal;
	var bc_Prevotella_qmp;
	histogram bc_Prevotella_qmp/ normal lognormal (sigma=est theta=est zeta=est);
run;

/*---- 7. STANDARDIZE SCFAS AND FIBER WITHIN COHORT ----*/
/*-------------*/
/*-------------*/
/* STANDARDIZE */
/*-------------*/
/*-------------*/

/* STANDARDIZE SCFAS AND FIBER */
/* standardize within cohort (BY cohort): SCFA assay methods and fiber
   instructions differed between cohorts, so each cohort gets mean 0, SD 1.
   PROC STDIZE ignores missing values and leaves them missing. */
proc sort data=bc_masterfile;
	by cohort;
run;

proc stdize data=bc_masterfile out=bc_std_masterfile method=std;
	by cohort;
	var bc_fiber bc_acetate_pre bc_acetate_fast bc_propionate_pre bc_propionate_fast bc_butyrate_pre
		bc_butyrate_fast bc_fecalacetate bc_fecalpropionate bc_fecalbutyrate bc_acetate_all bc_propionate_all bc_butyrate_all;
run;

/* Check means and sd after standardizing */ 
proc means data=bc_std_masterfile mean std ndec=2;
	class cohort;
	var bc_fiber bc_acetate_pre bc_acetate_fast bc_propionate_pre bc_propionate_fast bc_butyrate_pre
		bc_butyrate_fast bc_fecalacetate bc_fecalpropionate bc_fecalbutyrate bc_acetate_all bc_propionate_all bc_butyrate_all;
run;

/* Compute total serum and fecal scfas */
/* Totals = sum of the three within-cohort z-scores (not re-standardized here).
   The + operator gives a missing total if any component is missing. */
data bc_std_masterfile;
	set bc_std_masterfile;
	serumSCFA_total_pre = bc_acetate_pre + bc_propionate_pre + bc_butyrate_pre;
	serumSCFA_total_all = bc_acetate_all + bc_propionate_all + bc_butyrate_all; 
	serumSCFA_total_fast = bc_acetate_fast + bc_propionate_fast + bc_butyrate_fast; 
	fecalSCFA_total = bc_fecalacetate + bc_fecalpropionate + bc_fecalbutyrate;
run;

/* check means and sd of totals */ 
proc means data=bc_std_masterfile mean std ndec=2;
	class cohort;
	var serumSCFA_total_pre serumSCFA_total_all serumSCFA_total_fast fecalSCFA_total;
run;

/*---- 8. STANDARDIZE MICROBIOTA VARIABLES ACROSS COHORTS ----*/
/* STANDARDIZE BACTERIA ACROSS STUDIES */
/* No BY statement: one pooled mean and SD for alpha diversity, moisture and
   QMP genera. Standardization statistics saved in WORK.std_stats.
   bc_microbial_load is not in this list and stays unstandardized. */
proc sort data=bc_std_masterfile;
	by cohort;
run;

proc stdize data=bc_std_masterfile out=bc_std_masterfile method=std outstat=std_stats;
	var bc_observed simpson_inv logit_simpson bc_moisture bc_shannon bc_prevotella_qmp bc_akkermansia_qmp bc_bacteroides_qmp bc_roseburia_qmp 
	bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp bc_clostridium_IV_qmp bc_bifidobacterium_qmp  
    bc_anaerostipes_qmp bc_butyricicoccus_qmp bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp 
	bc_ruminococcus_qmp bc_gemmiger_qmp;
run;

/* check means and sd after standardizing */
proc means data=bc_std_masterfile mean std ndec=2;
	var logit_simpson simpson_inv bc_moisture bc_shannon bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp
    bc_fusicatenibacter_qmp bc_alistipes_qmp bc_clostridium_IV_qmp bc_bifidobacterium_qmp  bc_anaerostipes_qmp bc_butyricicoccus_qmp
	bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp bc_ruminococcus_qmp
	bc_prevotella_qmp bc_akkermansia_qmp bc_gemmiger_qmp;
run;

/* check qmp variables */
proc univariate data=bc_std_masterfile;
	var bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp 
	bc_clostridium_IV_qmp bc_bifidobacterium_qmp  bc_anaerostipes_qmp bc_butyricicoccus_qmp 
	bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp bc_ruminococcus_qmp 
    bc_prevotella_qmp bc_akkermansia_qmp; 
	histogram bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp 
	bc_clostridium_IV_qmp bc_bifidobacterium_qmp  bc_anaerostipes_qmp bc_butyricicoccus_qmp 
	bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp bc_ruminococcus_qmp 
    bc_prevotella_qmp bc_akkermansia_qmp / normal; 
inset mean std skewness kurtosis / position=ne; 
run;

/*---- 9. QMP PRODUCER TOTALS AND DETECTED/UNDETECTED GENERA ----*/
/* Compute total butyrate and propionate producers */
/* Sum of standardized genus z-scores (not re-standardized); missing if any
   component is missing.
   Propionate producers: Bacteroides, Prevotella, Alistipes, Akkermansia.
   Butyrate producers: Roseburia, Anaerostipes, Coprococcus, Faecalibacterium. */
data bc_std_masterfile;
	set bc_std_masterfile;
	propionate_qmp_total = bc_bacteroides_qmp + bc_prevotella_qmp + bc_alistipes_qmp + bc_akkermansia_qmp; 
	butyrate_qmp_total = bc_roseburia_qmp + bc_anaerostipes_qmp + bc_coprococcus_qmp + bc_faecalibacterium_qmp; 
run;

/* Check means and sd of totals */ 
proc means data=bc_std_masterfile mean std ndec=2;
	var  propionate_qmp_total butyrate_qmp_total;
run;

proc univariate data=bc_std_masterfile;
	var propionate_qmp_total  butyrate_qmp_total;
	histogram  propionate_qmp_total butyrate_qmp_total / normal ;
	inset mean std skewness kurtosis / position=ne; 
run;

/* TRANSFORM VARIABLES INTO DETECTED UNDETECTED */
/* Based on the raw QMP values: 1 = detected (above 0), 0 = not detected,
   missing if the raw QMP value is missing */

data bc_std_masterfile; 
	set bc_std_masterfile; 
	if missing(g_Holdemanella_qmp) then Holdemanella_qmp_bin = .;
	else if g_Holdemanella_qmp > 0 then Holdemanella_qmp_bin = 1;
	else Holdemanella_qmp_bin = 0;
	if missing(g_Flavonifractor_qmp) then Flavonifractor_qmp_bin = .;
	else if g_Flavonifractor_qmp > 0 then Flavonifractor_qmp_bin = 1;
	else Flavonifractor_qmp_bin = 0;
	if missing(g_Anaerotruncus_qmp) then Anaerotruncus_qmp_bin = .;
	else if g_Anaerotruncus_qmp > 0 then Anaerotruncus_qmp_bin = 1;
	else Anaerotruncus_qmp_bin = 0;
	if missing(g_Victivallis_qmp) then Victivallis_qmp_bin = .;
	else if g_Victivallis_qmp > 0 then Victivallis_qmp_bin = 1;
	else Victivallis_qmp_bin = 0;
	if missing(g_Akkermansia_qmp) then Akkermansia_qmp_bin = .;
	else if g_Akkermansia_qmp > 0 then Akkermansia_qmp_bin = 1;
	else Akkermansia_qmp_bin = 0;
	if missing(g_Eggerthella_qmp) then Eggerthella_qmp_bin = .;
	else if g_Eggerthella_qmp > 0 then Eggerthella_qmp_bin = 1;
	else Eggerthella_qmp_bin = 0;
	if missing(g_Clostridium_iii_qmp) then Clostridium_iii_qmp_bin = .;
	else if g_Clostridium_iii_qmp > 0 then Clostridium_iii_qmp_bin = 1;
	else Clostridium_iii_qmp_bin = 0;
	if missing(g_Lactobacillus_qmp) then Lactobacillus_qmp_bin = .;
	else if g_Lactobacillus_qmp > 0 then Lactobacillus_qmp_bin = 1;
	else Lactobacillus_qmp_bin = 0;
	if missing(g_Clostridium_sensu_qmp) then Clostridium_sensu_qmp_bin = .;
	else if g_Clostridium_sensu_qmp > 0 then Clostridium_sensu_qmp_bin = 1;
	else Clostridium_sensu_qmp_bin = 0;
	if missing(g_Prevotella_qmp) then Prevotella_qmp_bin = .;
	else if g_Prevotella_qmp > 0 then Prevotella_qmp_bin = 1;
	else Prevotella_qmp_bin = 0;
	if missing(g_Dialister_qmp) then Dialister_qmp_bin = .;
	else if g_Dialister_qmp > 0 then Dialister_qmp_bin = 1;
	else Dialister_qmp_bin = 0;
	if missing(g_Odoribacter_qmp) then Odoribacter_qmp_bin = .;
	else if g_Odoribacter_qmp > 0 then Odoribacter_qmp_bin = 1;
	else Odoribacter_qmp_bin = 0;
	if missing(g_Streptococcus_qmp) then Streptococcus_qmp_bin = .;
	else if g_Streptococcus_qmp > 0 then Streptococcus_qmp_bin = 1;
	else Streptococcus_qmp_bin = 0;
run;
/* Reset ODS destinations: close all, reopen listing (plots to WORK) and HTML */
ods _all_ close;
ods listing gpath="%sysfunc(pathname(work))";   /* plots to temporary WORK folder, not OneDrive */
ods html;

/* Frequencies of detected vs not detected per genus */
proc freq data=bc_std_masterfile;
	tables Holdemanella_qmp_bin Flavonifractor_qmp_bin Anaerotruncus_qmp_bin Victivallis_qmp_bin Akkermansia_qmp_bin Eggerthella_qmp_bin Clostridium_iii_qmp_bin Lactobacillus_qmp_bin 
	Streptococcus_qmp_bin Clostridium_sensu_qmp_bin Prevotella_qmp_bin Dialister_qmp_bin odoribacter_qmp_bin; 
run; 

/*---- 10. DEPENDENT VARIABLES: QUESTIONNAIRES (PSS, PANAS) ----*/
/* ------------------------------------ */
/* ------------------------------------ */
/* DATA PREPARATION DEPENDENT VARIABLES */
/* ------------------------------------ */
/* ------------------------------------ */

/* ---------------------------------- */
/* ---------QUESTIONNAIRES----------- */ 
/* ---------------------------------- */

proc univariate data = bc_std_masterfile; 
	var pss pa na;
	histogram  pss pa na / normal; 
run; 

/* bc-transform Questionnaires (pooled lambdas, not standardized) */
/* Re-create dummy predictor z=0 for TRANSREG */
data bc_std_masterfile;
	set bc_std_masterfile;
	z=0;
run;

/* PSS (Perceived Stress Scale): shift +1, lambda 0.5 */
proc transreg data=bc_std_masterfile maxiter=0 nozeroconstant;
   model BoxCox(pss/parameter=1) = identity(z);
run;

data bc_std_masterfile;
	set bc_std_masterfile;
	bc_pss = ((pss + 1)**0.5 -1)/0.5;
run;

/* PA (PANAS positive affect): shift +1, lambda 1.75 */
proc transreg data=bc_std_masterfile maxiter=0 nozeroconstant;
   model BoxCox(pa/parameter=1) = identity(z);
run;

data bc_std_masterfile;
	set bc_std_masterfile;
	bc_pa = ((pa + 1)**1.75 -1)/1.75;
run;

/* NA (PANAS negative affect): shift +1, lambda -0.75 */
proc transreg data=bc_std_masterfile maxiter=0 nozeroconstant;
   model BoxCox(na/parameter=1) = identity(z);
run;

data bc_std_masterfile;
	set bc_std_masterfile;
	bc_na = ((na + 1)**-0.75 -1)/-0.75;
run;

proc univariate data = bc_std_masterfile normal;
	var bc_pss bc_na bc_pa ; 
	histogram bc_pss bc_na bc_pa / normal; 
run; 

/* Copy for the questionnaire export (full masterfile incl. bc_pss, bc_pa, bc_na) */
data bc_questionnaires;
	set bc_std_masterfile;
run;

/*---- 11. DEPENDENT VARIABLES: CORTISOL AUCS (CAR AND MAST) ----*/
/* ------------------------ */
/* ----------AUC----------- */
/* ------------------------ */

/*-----------------------------------------------------------
  AUCg and AUCi (Pruessner et al., 2003)
  AUCg = sum over intervals of (m_i + m_i+1)/2 * (t_i+1 - t_i)
  AUCi = AUCg - m_1 * (t_last - t_first)
  AUC is missing if any sample is missing
  Macro arguments: vars = cortisol samples in time order,
  times = sampling times in minutes, out = prefix of the
  output variables (out_aucg, out_auci). For use inside a
  DATA step. AUCi uses the first listed sample as baseline.
-----------------------------------------------------------*/
%macro auc(vars=, times=, out=);
    %local n;
    %let n = %sysfunc(countw(&vars, %str( )));
    array _m_&out{&n} &vars;
    array _t_&out{&n} _temporary_ (&times);
    &out._aucg = 0;
    do _i = 1 to &n - 1;
        &out._aucg + (_m_&out{_i} + _m_&out{_i+1}) / 2
                     * (_t_&out{_i+1} - _t_&out{_i});
    end;
    &out._auci = &out._aucg - _m_&out{1} * (_t_&out{&n} - _t_&out{1});
    if nmiss(of &vars) > 0 then do;
        &out._aucg = .;
        &out._auci = .;
    end;
    drop _i;
%mend;

/* CAR: awakening samples as1-as5 at 0-60 min.
   MAST: samples s0-s7 at -20 to 55 min relative to stress onset (time 0). */
data masterfile_auc;
    set bc_std_masterfile;
    %auc(vars=as1 as2 as3 as4 as5,       times=0 15 30 45 60,         out=car);
    %auc(vars=s0 s1 s2 s3 s4 s5 s6 s7,   times=-20 0 5 15 25 35 45 55, out=mast);
run;

/* Check AUC availability and ranges */
proc means data=masterfile_auc n nmiss min mean max;
    var car_aucg car_auci mast_aucg mast_auci;
run;

/*for MAST: delete participants with vasovagal reactions (11 participants, all SCFA cohort)*/
data bc_AUC_mast;
	set masterfile_auc;
	if ppNrs = 305 OR ppNrs = 316 OR ppNrs = 319 OR ppNrs = 338 OR ppNrs = 343 OR ppNrs = 344 OR ppNrs = 346 OR ppNrs = 349 OR ppNrs = 352 OR ppNrs = 360 OR ppNrs = 374 then delete;
run; 

	/* for CAR: all participants kept */
data bc_AUC_car; 
	set masterfile_auc; 
run; 

/* bc-transform AUC (pooled lambdas, not standardized) */
/* Dummy predictor z=0 for TRANSREG */
data bc_AUC_mast;
	set bc_AUC_mast;
	z=0;
run;

data bc_AUC_car;
	set bc_AUC_car;
	z=0;
run;

/* Minimum AUCs: the Box-Cox shift must exceed the absolute value of a negative minimum (AUCi can be negative) */
proc means data=bc_AUC_mast min;
	var mast_aucg mast_auci; 
run; 

proc means data=bc_AUC_car min;
	var car_aucg car_auci; 
run; 
	
/* AUCG MAST: shift +1, lambda 0 (log) */
proc transreg data=bc_AUC_mast maxiter=0 nozeroconstant;
   model BoxCox(mast_aucg/parameter=1) = identity(z);
run;

data bc_AUC_mast;
	set bc_AUC_mast;
	bc_aucg = log(mast_aucg + 1);   /* CC: lambda 0 */
run;

/* AUCI MAST: shift +211, lambda 0.5 */
proc transreg data=bc_AUC_mast maxiter=0 nozeroconstant;
   model BoxCox(mast_auci/parameter=211) = identity(z);
run;

data bc_AUC_mast;
	set bc_AUC_mast;
	bc_auci = ((mast_auci + 211)**0.5 -1)/0.5;
run;

/* AUCG CAR: shift +1, lambda 0.25 */
proc transreg data=bc_AUC_car maxiter=0 nozeroconstant;
   model BoxCox(car_aucg/parameter=1) = identity(z);
run;

data bc_AUC_Car;
	set bc_AUC_Car;
	bc_aucg_car = ((car_aucg + 1)**0.25 -1)/0.25;
run;

/* AUCI CAR: shift +337, lambda 0.75 */
proc transreg data=bc_AUC_Car maxiter=0 nozeroconstant;
   model BoxCox(car_auci/parameter=337) = identity(z);
run;

data bc_AUC_Car;
	set bc_AUC_Car;
	bc_auci_car = ((car_auci + 337)**0.75 -1)/0.75;
run;


/*---- 12. EXPORT COMPLETE-CASE FILES FOR analyses_cc.sas ----*/
/*-----------------------------------------------------------
  Export final masterfile to Excel
  bc_std_masterfile_cc.xlsx : all transformed and standardized
                              variables (incl. questionnaires)
  bc_AUC_car_cc.xlsx        : masterfile + CAR AUC transforms
  bc_AUC_mast_cc.xlsx       : masterfile + MAST AUC transforms,
                              vasovagal responders removed
  bc_questionnaires_cc.xlsx : masterfile incl. bc_pss, bc_pa, bc_na
-----------------------------------------------------------*/
proc export data=bc_std_masterfile
    outfile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\bc_std_masterfile_cc.xlsx"
    dbms=xlsx
    replace;
run;

proc export data=bc_AUC_car
    outfile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\bc_AUC_car_cc.xlsx"
    dbms=xlsx
    replace;
run;

proc export data=bc_AUC_mast
    outfile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\bc_AUC_mast_cc.xlsx"
    dbms=xlsx
    replace;
run;

proc export data=bc_questionnaires
    outfile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\bc_questionnaires_cc.xlsx"
    dbms=xlsx
    replace;
run;

