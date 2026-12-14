/* ======================================================================
   imputation.sas

   PROJECT:
   Inter-Individual Differences in Multi-Modal Stress Responses are associated with Short-Chain Fatty Acids and Gut Microbial Genera in Healthy Men
   (Translational Psychaitry Resubmission)

   Data cleaning and multiple imputation
   Author: Annalena Fuchs, 23.11.2026

   PURPOSE:
   Build one participant-level (wide) masterfile from the three pooled
   cohorts of healthy men, export a non-imputed version, impute missing 
   data and export an imputed version. 
     - cohort A, study = "scfa"     (ap1 files, NCT03688854)
     - cohort B, study = "vezel"    (fiber files, NCT04522258)
     - cohort C, study = "butyrate" (butyrate files, NCT04722549)

   INPUTS (Excel):
     metadata.xlsx              questionnaires, cortisol (s0-s7, as1-as5),
                                VAS ratings, diet, age, BMI, fecal SCFAs ...
     ap1_serum_scfas.xlsx       serum SCFAs cohort A (long format)
     fiber_serum_scfas.xlsx     serum SCFAs cohort B (long format)
     butyrate_serum_scfas.xlsx  serum SCFAs cohort C (long format)
     microbiota.xlsx            QMP genera, load, diversity, enterotype

   OUTPUTS:
     masterfile_raw.xlsx      sheet "raw": cleaned, NON-imputed data
                              (input for data_prep_cc.sas)
     masterfile_imputed.xlsx  sheet "imputed": per-participant mean of
                              the 50 imputed datasets (input for
                              data_prep.sas)

   PIPELINE POSITION:
     imputation.sas -> data_prep.sas / data_prep_cc.sas
                    -> analyses.sas / analyses_cc.sas

   KEY DECISIONS VISIBLE IN THE CODE:
     - Only serum samples of testday 1 and microbiota of timepoint 1.
     - Serum SCFAs reshaped to wide: acetate_k, propionate_k,
       butyrate_k (k = sample number; cohort A has samples 1-4, the
       other cohorts up to 12).
     - Participant numbers are made unique across cohorts by adding
       300 (cohort A) and 500 (cohort C) to ppNrs; cohort B unchanged.
     - Only participants present in serum, microbiota AND metadata
       files are kept (inner merge).
     - Imputation: PROC MI with MCMC under a multivariate normal
       model (EM start values, maxiter=1000; ridge prior 0.75),
       nimpute=50, seed=5623, one joint model over all cohorts
       (study itself is not in the model). The model contains serum
       SCFAs (all 12 samples), alpha diversity, enterotype (numeric
       code), moisture, microbial load, a subset of QMP genera,
       calprotectin (Calpro), PANAS (pa, na), PSS, BSS, cortisol
       (as1-as5, s0-s7), fecal SCFAs, diet (fiber, protein, sugars,
       calories, carbs, fat), BMI, age and VAS ratings (stressvol,
       pijn, onaangenaam; 3 each).
     - Implausible imputed values: each imputed value is clamped to
       the observed min/max of that variable within the same cohort.
     - Serum samples 5-12 do not exist in cohort A; their imputed
       values are reset to missing.
     - Imputations are combined by taking the per-participant MEAN
       over the 50 imputed datasets.
   ====================================================================== */

/* send automatic plots (Box-Cox, histograms, residual plots) to the temporary WORK folder, not OneDrive */
ods listing gpath="%sysfunc(pathname(work))";

/*---- 1. IMPORT RAW DATA ----*/
/* Each Excel file is read into WORK; PROC CONTENTS documents the
   variable names and types as read by PROC IMPORT. */

proc import
    datafile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\metadata.xlsx"
    out= metadata
    dbms=xlsx
    replace;
run;

proc contents data=metadata; 
run; 

proc import
    datafile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\butyrate_serum_scfas.xlsx"
    out= butyrate_serum_scfas
    dbms=xlsx
    replace;
run;

proc contents data=butyrate_serum_scfas;
run;

proc import
    datafile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\ap1_serum_scfas.xlsx"
    out= ap1_serum_scfas
    dbms=xlsx
    replace;
run;

proc contents data=ap1_serum_scfas;
run;

proc import
    datafile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\fiber_serum_scfas.xlsx"
    out= fiber_serum_scfas
    dbms=xlsx
    replace;
run;

proc contents data=fiber_serum_scfas;
run;

proc import
    datafile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\microbiota.xlsx"
    out= microbiota
    dbms=xlsx
    replace;
run;

proc contents data=microbiota;
run;

/*---- 1b. CONVERT CHARACTER COLUMNS TO NUMERIC ----*/
/* ------------------------------------------------------------
   Convert character variables to numeric right after import
   - Excel cells with blanks / "." / "#N/A" make PROC IMPORT read
     numeric columns as character
   - Converts every char variable of &ds except those in &keepchar
     (true text variables); keeps the original variable name
   - Non-numeric text (e.g. "#N/A", ">745,500") becomes missing
   ------------------------------------------------------------ */

%macro tonum(ds=, keepchar=);
    %local vars n i;
    %let vars = ;
    proc sql noprint;
        select name into :vars separated by ' '
        from dictionary.columns
        where libname = 'WORK' and memname = upcase("&ds") and type = 'char'
          and findw(upcase("&keepchar"), upcase(strip(name)), ' ') = 0;
    quit;
    %let n = %sysfunc(countw(&vars, %str( )));
    %if &n = 0 %then %return;
    data &ds;
        set &ds (rename=(%do i = 1 %to &n; %scan(&vars, &i, %str( )) = _c&i %end;));
        %do i = 1 %to &n;
            %scan(&vars, &i, %str( )) = input(_c&i, ?? best32.);
        %end;
        drop _c1-_c&n;
    run;
%mend;

/* Apply to every imported dataset; the keepchar lists hold the
   identifier/label columns that must stay character. */
%tonum(ds=metadata,             keepchar=study);
%tonum(ds=butyrate_serum_scfas, keepchar=);
%tonum(ds=ap1_serum_scfas,      keepchar=);
%tonum(ds=fiber_serum_scfas,    keepchar=);
%tonum(ds=microbiota,           keepchar=Sample_ID Study_ID Seq_ID Enterotype Study);

/*---- 2. SELECT TESTDAY 1 / TIMEPOINT 1 ----*/
/*    Keep only testday 1 (serum SCFAs) and timepoint 1 (microbiota),
      i.e. one visit per participant for the cross-sectional pooled
      dataset. */

data butyrate_serum_scfas;
	set butyrate_serum_scfas;
	where testday = 1;
run;

data ap1_serum_scfas; 
	set ap1_serum_scfas; 
	where testday = 1; 
run; 

data fiber_serum_scfas;
	set fiber_serum_scfas;
	where testday = 1;
run;

data microbiota; 
	set microbiota; 
	where timepoint = 1; 
run; 

/*---- 3. RECODE SAMPLE NUMBERS (COHORT B) ----*/
/*    Change sample numbers where appropriate.
      In the fiber (Vezel) file, num is coded in half steps
      (0, 0.5, ..., 5.5); it is recoded to consecutive integers 1-12
      so the transposed variables are named acetate_1 ... acetate_12,
      in line with the other cohorts. */

data fiber_serum_scfas; 
	set fiber_serum_scfas; 
	if num = 0 then Snum = 1; 
	if num = 0.5 then Snum = 2; 
	if num = 1 then Snum = 3; 
	if num = 1.5 then Snum = 4;
	if num = 2 then Snum = 5; 
	if num = 2.5 then Snum = 6; 
	if num = 3 then Snum = 7; 
	if num = 3.5 then Snum = 8; 
	if num = 4 then Snum = 9; 
	if num = 4.5 then Snum = 10; 
	if num = 5 then Snum = 11; 
	if num = 5.5 then Snum = 12; 
	drop num; 
	rename Snum = num; 
run; 

/*---- 4. MAKE PARTICIPANT NUMBERS UNIQUE ACROSS COHORTS ----*/
/*    Sort by participant number and create numbers.
      Cohort B (fiber/Vezel) keeps its original ppNrs; cohort C
      (butyrate) gets +500 and cohort A (ap1/scfa) gets +300, so that
      ppNrs do not overlap between cohorts and can be matched to the
      microbiota and metadata files. Each file is sorted by ppnrs
      because PROC TRANSPOSE below uses BY ppnrs. */

proc sort data=fiber_serum_scfas; 
	by ppnrs; 
run; 

data butyrate_serum_scfas; 
	set butyrate_serum_scfas; 
	ppnrs = ppnrs + 500;  
run; 

proc sort data=butyrate_serum_scfas; 
	by ppnrs; 
run; 

data ap1_serum_scfas; 
	set ap1_serum_scfas; 
	ppnrs = ppnrs + 300; 
run; 

proc sort data=ap1_serum_scfas; 
	by ppnrs; 
run; 

/*---- 5. TRANSPOSE SERUM SCFAs FROM LONG TO WIDE ----*/
/*    Transpose: one row per participant, one column per SCFA and
      sample number (prefix_num, e.g. acetate_1). format num 8. makes
      sure the ID values become integer suffixes. */

/* vezel */ 

proc transpose data=fiber_serum_scfas out= fiber_acetate (drop=_NAME_) prefix=acetate_; 
by ppnrs; id num; format num 8.; var acetate; 
run; 

proc transpose data=fiber_serum_scfas out= fiber_butyrate(drop=_NAME_) prefix=butyrate_; 
by ppnrs; id num; format num 8.; var butyrate; 
run; 

proc transpose data=fiber_serum_scfas out= fiber_propionate (drop=_NAME_) prefix=propionate_; 
by ppnrs; id num; format num 8.; var propionate; 
run; 

/* ap1 */ 

proc transpose data=ap1_serum_scfas out= ap1_acetate (drop=_NAME_) prefix=acetate_; 
by ppnrs; id num; format num 8.; var acetate; 
run; 

proc transpose data=ap1_serum_scfas out= ap1_butyrate(drop=_NAME_) prefix=butyrate_; 
by ppnrs; id num; format num 8.; var butyrate; 
run; 

proc transpose data=ap1_serum_scfas out= ap1_propionate (drop=_NAME_) prefix=propionate_; 
by ppnrs; id num; format num 8.; var propionate; 
run; 

/* butyrate */

/* num has Excel format 0.00 in this file -> force integer format so names are acetate_1, not acetate_1_00 */
proc transpose data=butyrate_serum_scfas out= buty_acetate (drop=_NAME_) prefix=acetate_;
by ppnrs; id num; format num 8.; var acetate;
run;

proc transpose data=butyrate_serum_scfas out= buty_butyrate(drop=_NAME_) prefix=butyrate_;
by ppnrs; id num; format num 8.; var butyrate;
run;

proc transpose data=butyrate_serum_scfas out= buty_propionate (drop=_NAME_) prefix=propionate_;
by ppnrs; id num; format num 8.; var propionate;
run; 

/*---- 6. MERGE AND STACK COHORTS ----*/
/*    Merge transposed files: per cohort, acetate, propionate and
      butyrate columns are merged side by side by participant. */

data fiber_wide;
    merge fiber_acetate
          fiber_propionate
          fiber_butyrate;
    by ppNrs;
run;

data ap1_wide;
    merge ap1_acetate
          ap1_propionate
          ap1_butyrate;
    by ppNrs;
run;

data butyrate_wide;
    merge buty_acetate
          buty_propionate
          buty_butyrate;
    by ppNrs;
run;

/* ============================================================
   COMBINE ALL THREE COHORTS
   Cohorts are stacked (SET); columns a cohort does not have
   (sample numbers it never collected) are filled with missing.
   ============================================================ */

data all_wide;
    set ap1_wide
        butyrate_wide
        fiber_wide;
run;


/* ============================================================
   MERGE WITH MICROBIOTA AND METADATA
   All three files are sorted by ppNrs and merged one-to-one.
   The subsetting IF keeps only participants present in ALL three
   sources (serum SCFAs, microbiota, metadata).
   ============================================================ */

proc sort data=all_wide;    
	by ppNrs; 
run;

proc sort data=microbiota;  
	by ppNrs; 
run;

proc sort data=metadata;    
	by ppNrs; 
run;

data masterfile;
    merge all_wide   (in=a)
          microbiota (in=b)
          metadata   (in=c);
    by ppNrs;
	if a and b and c;
run;

/*---- 7. CLEAN VARIABLES AND DERIVE ENTEROTYPE CODE ----*/
/* ============================================================
   CLEAN UP VARIABLE NAMES
   Drops the sample/sequencing/study ID columns of the microbiota
   file and renames columns whose Excel headers were not valid SAS
   names (VAR96 is the unnamed column renamed to Calpro; the diet
   columns lose their leading underscore).
   ============================================================ */

data masterfile_cl;
    set masterfile ( drop=sample_id seq_id study_id);
    rename VAR96     = Calpro
           _protein  = protein
           _sugars   = sugars
           _calories = calories
           _carbs    = carbs
           _fat      = fat;
run;

proc contents data=masterfile_cl order=varnum; 
run;

/* Numeric code for the character variable Enterotype so it can enter
   PROC MI (1 = Bacteroides 1, 2 = Bacteroides 2, 3 = Ruminococcus,
   4 = Prevotella; any other label stays missing). */
data masterfile_cl;
set masterfile_cl;
	if Enterotype = 'Bacteroides 1' then Enterotype_num = 1; 
	if Enterotype = 'Bacteroides 2' then Enterotype_num = 2; 
	if Enterotype = 'Ruminococcus'  then Enterotype_num = 3; 
	if Enterotype = 'Prevotella'    then Enterotype_num = 4;
run;

/*---- 8. EXPORT NON-IMPUTED MASTERFILE ----*/
/* Export the cleaned, NON-imputed data for the complete-case analyses (data_prep_cc.sas) */
proc export data=masterfile_cl
    outfile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\masterfile_raw.xlsx"
    dbms=xlsx
    replace;
    sheet="raw";
run;

/*----------------------------------*/

/*      Multiple Imputations        */

/*----------------------------------*/

/*---- 9. MISSINGNESS PATTERNS PER COHORT (DESCRIPTIVE) ----*/
/* Missingness pattern per cohort, only include that cohort's timepoints.
   nimpute=0: PROC MI imputes nothing and only reports the missing-data
   pattern, saved to pattern_ap1 / pattern_butyrate / pattern_vezel.
   Note: the VAR lists here contain serum samples 1-4 only and are not
   identical to the variable list of the imputation model below. */
proc mi data=masterfile_cl nimpute=0;
    where study = "scfa";
    var acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4		Observed	Shannon	
Simpson	Enterotype_num	Moisture	Cells_g_of_fecal_sample	g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Eubacterium_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp	g_Subdoligranulum_qmp	g_Butyricicoccus_qmp	
g_Butyrivibrio_qmp	g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XI_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp	g_Enterococcus_qmp	
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Hungatella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	pa	na	pss	
	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate fiber	bmi	age	stressvol_1	stressvol_2	stressvol_3;
    ods select misspattern;
    ods output misspattern=pattern_ap1;
run;

proc mi data=masterfile_cl nimpute=0;
    where study = "butyrate";
    var acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4		Observed	Shannon	
Simpson	Enterotype_num	Moisture	Cells_g_of_fecal_sample	g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Eubacterium_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp	g_Subdoligranulum_qmp	g_Butyricicoccus_qmp	
g_Butyrivibrio_qmp	g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XI_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp	g_Enterococcus_qmp	
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Hungatella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	pa	na	pss	
	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate fiber	bmi	age	stressvol_1	stressvol_2	stressvol_3;
    ods select misspattern;
    ods output misspattern=pattern_butyrate;
run;

proc mi data=masterfile_cl nimpute=0;
    where study = "vezel";
    var acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4		Observed	Shannon	
Simpson	Enterotype_num	Moisture	Cells_g_of_fecal_sample	g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Eubacterium_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp	g_Subdoligranulum_qmp	g_Butyricicoccus_qmp	
g_Butyrivibrio_qmp	g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XI_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp	g_Enterococcus_qmp	
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Hungatella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	pa	na	pss	
	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate fiber	bmi	age	stressvol_1	stressvol_2	stressvol_3;
    ods select misspattern;
    ods output misspattern=pattern_vezel;
run;

/*---- 10. OBSERVED RANGES PER COHORT (FOR CLAMPING) ----*/
/* Observed min and max of every imputation-model variable, computed
   separately per cohort on the NON-imputed data. Saved to
   minmax_scfa / minmax_vezel / minmax_butyrate and used in step 13
   to clamp imputed values to the plausible, observed range of the
   cohort. The scfa list omits serum samples 5-12, which do not exist
   in that cohort. */

proc means data=masterfile_cl min max;
where study = "scfa"; 
var 
acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4	
Observed	Shannon	Simpson		Enterotype_num	Moisture	Cells_g_of_fecal_sample		g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp g_Butyricicoccus_qmp	
g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	
Calpro	pa	na	pss	BSS	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate	
fiber	bmi	age	protein	sugars	calories	carbs	fat	stressvol_1	stressvol_2	stressvol_3	pijn_1	pijn_2	pijn_3	onaangenaam_1	onaangenaam_2	onaangenaam_3; 
output out = work.minmax_scfa; 
run;

proc means data=masterfile_cl min max;
where study = "vezel"; 
var 
acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4	acetate_5	
acetate_6	acetate_7	acetate_8	acetate_9	acetate_10	acetate_11	acetate_12	propionate_5	propionate_6	propionate_7	propionate_8	propionate_9	propionate_10	
propionate_11	propionate_12	butyrate_5	butyrate_6	butyrate_7	butyrate_8	butyrate_9	butyrate_10	butyrate_11	butyrate_12
Observed	Shannon	Simpson		Enterotype_num	Moisture	Cells_g_of_fecal_sample		g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp g_Butyricicoccus_qmp	
g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	
Calpro	pa	na	pss	BSS	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate	
fiber	bmi	age	protein	sugars	calories	carbs	fat	stressvol_1	stressvol_2	stressvol_3	pijn_1	pijn_2	pijn_3	onaangenaam_1	onaangenaam_2	onaangenaam_3; 
output out = work.minmax_vezel; 
run;

proc means data=masterfile_cl min max;
where study = "butyrate"; 
var 
acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4	acetate_5	
acetate_6	acetate_7	acetate_8	acetate_9	acetate_10	acetate_11	acetate_12	propionate_5	propionate_6	propionate_7	propionate_8	propionate_9	propionate_10	
propionate_11	propionate_12	butyrate_5	butyrate_6	butyrate_7	butyrate_8	butyrate_9	butyrate_10	butyrate_11	butyrate_12	
Observed	Shannon	Simpson		Enterotype_num	Moisture	Cells_g_of_fecal_sample		g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp g_Butyricicoccus_qmp	
g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	
Calpro	pa	na	pss	BSS	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate	
fiber	bmi	age	protein	sugars	calories	carbs	fat	stressvol_1	stressvol_2	stressvol_3	pijn_1	pijn_2	pijn_3	onaangenaam_1	onaangenaam_2	onaangenaam_3; 
output out = work.minmax_butyrate; 
run;

/*---- 11. MULTIPLE IMPUTATION (PROC MI, MCMC) ----*/
/* One joint imputation model across all cohorts (no BY study):
   - nimpute=50 imputed datasets, seed=5623 for reproducibility
   - simple: prints univariate statistics and correlations
   - EM step (maxiter=1000) provides starting values for MCMC
   - MCMC under a multivariate normal model with a ridge prior (0.75)
     to stabilise the covariance matrix, given many variables relative
     to the number of participants
   Output masterfile_fcs holds all 50 datasets stacked, identified by
   _Imputation_. Despite the "fcs" in the name, the FCS statement is
   not used; the method is MCMC. */

proc mi data=masterfile_cl out=masterfile_fcs nimpute=50 seed=5623 simple;
em maxiter=1000;
mcmc prior=ridge=0.75;
var acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4	acetate_5	
acetate_6	acetate_7	acetate_8	acetate_9	acetate_10	acetate_11	acetate_12	propionate_5	propionate_6	propionate_7	propionate_8	propionate_9	propionate_10	
propionate_11	propionate_12	butyrate_5	butyrate_6	butyrate_7	butyrate_8	butyrate_9	butyrate_10	butyrate_11	butyrate_12
Observed	Shannon	Simpson		Enterotype_num	Moisture	Cells_g_of_fecal_sample		g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp g_Butyricicoccus_qmp	
g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	
Calpro	pa	na	pss	BSS	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate	
fiber	bmi	age	protein	sugars	calories	carbs	fat	stressvol_1	stressvol_2	stressvol_3	pijn_1	pijn_2	pijn_3	onaangenaam_1	onaangenaam_2	onaangenaam_3; 
run;

/*---- 12. POST-PROCESSING OF IMPUTED DATA ----*/
/* Ranges of the raw imputed values (all cohorts together, before
   clamping), saved to minmax_fcs for inspection only. */
proc means data=masterfile_fcs min max;
var acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4	acetate_5	
acetate_6	acetate_7	acetate_8	acetate_9	acetate_10	acetate_11	acetate_12	propionate_5	propionate_6	propionate_7	propionate_8	propionate_9	propionate_10	
propionate_11	propionate_12	butyrate_5	butyrate_6	butyrate_7	butyrate_8	butyrate_9	butyrate_10	butyrate_11	butyrate_12
Observed	Shannon	Simpson		Enterotype_num	Moisture	Cells_g_of_fecal_sample		g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp g_Butyricicoccus_qmp	
g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	
Calpro	pa	na	pss	BSS	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate	
fiber	bmi	age	protein	sugars	calories	carbs	fat	stressvol_1	stressvol_2	stressvol_3	pijn_1	pijn_2	pijn_3	onaangenaam_1	onaangenaam_2	onaangenaam_3;
output out = work.minmax_fcs;
run;

/*-----------------------------------------------------------
     Remove structurally missing scfa waves 5-12
     Cohort A (study = "scfa") only has serum samples 1-4, but the
     joint model imputed samples 5-12 for these participants too;
     those values are reset to missing.
-----------------------------------------------------------*/
data masterfile_fcs;
    set masterfile_fcs;
    array w acetate_5-acetate_12 propionate_5-propionate_12 butyrate_5-butyrate_12;
    if study = "scfa" then do over w; w = .; end;
run;

/*---- 13. CLAMP IMPUTED VALUES TO OBSERVED RANGE PER COHORT ----*/
/*-----------------------------------------------------------
     Clamp to per-study observed min/max
     Macro clamp: takes the rows of one study from the imputed data
     (imp) and, for every numeric variable present in both imp and
     the minmax dataset, replaces values below the observed minimum
     by that minimum and values above the observed maximum by that
     maximum. Missing values and variables without an observed
     min/max are left unchanged. This prevents implausible values
     (e.g. negative concentrations) produced by the normal model.
-----------------------------------------------------------*/
%macro clamp(imp=, study=, minmax=, out=);
    proc sql noprint;
        select a.name into :vlist separated by ' '
        from dictionary.columns a inner join dictionary.columns b
             on upcase(a.name) = upcase(b.name)
        where a.libname='WORK' and a.memname=upcase("&minmax")
          and b.libname='WORK' and b.memname=upcase("&imp")
          and a.type='num' and upcase(a.name) not in ('_TYPE_','_FREQ_')
        order by a.varnum;
    quit;
    %let nv = %sysfunc(countw(&vlist));

    data &out;
        array _v{*} &vlist;
        array _mn{&nv} _temporary_;
        array _mx{&nv} _temporary_;
        if _n_ = 1 then do;
            set &minmax(where=(_STAT_='MIN') keep=_STAT_ &vlist);
            do _i = 1 to &nv; _mn{_i} = _v{_i}; end;
            set &minmax(where=(_STAT_='MAX') keep=_STAT_ &vlist);
            do _i = 1 to &nv; _mx{_i} = _v{_i}; end;
        end;
        set &imp(where=(study="&study"));
        do _i = 1 to &nv;
            if not missing(_v{_i}) then do;
                if not missing(_mn{_i}) and _v{_i} < _mn{_i} then _v{_i} = _mn{_i};
                if not missing(_mx{_i}) and _v{_i} > _mx{_i} then _v{_i} = _mx{_i};
            end;
        end;
        drop _i _STAT_;
    run;
%mend;

/* Run the clamp once per cohort, each with its own observed range. */
%clamp(imp=masterfile_fcs, study=scfa,     minmax=minmax_scfa,     out=_c1);
%clamp(imp=masterfile_fcs, study=vezel,    minmax=minmax_vezel,    out=_c2);
%clamp(imp=masterfile_fcs, study=butyrate, minmax=minmax_butyrate, out=_c3);

/* rows whose study is not one of the three (should be 0) */
data _other;
    set masterfile_fcs;
    where study not in ("scfa","vezel","butyrate");
run;

/* Recombine the clamped cohorts (plus any unclassified rows) and sort
   by imputation number. */
data masterfile_fcs_c;
    set _c1 _c2 _c3 _other;
run;

proc sort data=masterfile_fcs_c; 
by _Imputation_; 
run;

/*---- 14. CHECKS ON THE CLAMPED IMPUTED DATA ----*/

/* 1. counts per imputation and per study */
proc freq data=masterfile_fcs_c;
    tables _Imputation_ study / missing;
run;

/* 2. ranges per study: compare with minmax_scfa / _vezel / _butyrate */
proc means data=masterfile_fcs_c min max;
    class study;
    var acetate_1-acetate_12 propionate_1-propionate_12 butyrate_1-butyrate_12;
run;

/*---- 15. COMBINE IMPUTATIONS (MEAN PER PARTICIPANT) ----*/
/* Average across imputations: for each participant (ppNrs x study)
   the mean of each variable over the 50 imputed datasets is taken,
   yielding one single completed dataset. Only the listed (model)
   variables plus ppNrs and study are kept. The output contains
   several statistics; the data step keeps only the MEAN row. */

proc means data=masterfile_fcs_c nway mean;
var acetate_1	acetate_2	acetate_3	acetate_4	propionate_1	propionate_2	propionate_3	propionate_4	butyrate_1	butyrate_2	butyrate_3	butyrate_4	acetate_5	
acetate_6	acetate_7	acetate_8	acetate_9	acetate_10	acetate_11	acetate_12	propionate_5	propionate_6	propionate_7	propionate_8	propionate_9	propionate_10	
propionate_11	propionate_12	butyrate_5	butyrate_6	butyrate_7	butyrate_8	butyrate_9	butyrate_10	butyrate_11	butyrate_12	Observed	Shannon	Simpson		Enterotype_num	Moisture	Cells_g_of_fecal_sample		g_Bacteroides_qmp	g_Prevotella_qmp	
g_Alistipes_qmp	g_Akkermansia_qmp	g_Roseburia_qmp	g_Anaerostipes_qmp	g_Coprococcus_qmp	g_Faecalibacterium_qmp g_Butyricicoccus_qmp	
g_Dialister_qmp	g_Fusicatenibacter_qmp	g_Gemmiger_qmp	g_Odoribacter_qmp	g_Oscillibacter_qmp	g_Victivallis_qmp	g_Anaerotruncus_qmp	g_Clostridium_III_qmp	
g_Clostridium_IV_qmp	g_Clostridium_XVIII_qmp	g_Clostridium_XlVa_qmp	g_Clostridium_XlVb_qmp	g_Clostridium_sensu_qmp	g_Eggerthella_qmp
g_Flavonifractor_qmp	g_Holdemanella_qmp	g_Parabacteroides_qmp	g_Streptococcus_qmp	g_Bifidobacterium_qmp	g_Ruminococcus_qmp	g_Lactobacillus_qmp	
Calpro	pa	na	pss	BSS	as1	as2	as3	as4	as5	s0	s1	s2	s3	s4	s5	s6	s7	fecalacetate	fecalpropionate	fecalbutyrate	
fiber	bmi	age	protein	sugars	calories	carbs	fat	stressvol_1	stressvol_2	stressvol_3	pijn_1	pijn_2	pijn_3	onaangenaam_1	onaangenaam_2	onaangenaam_3;
class ppNrs study;
output out = masterfile_fcs_mean (drop = _TYPE_ _FREQ_);
run;

data masterfile_fcs_mean ;
set masterfile_fcs_mean ;
if _STAT_ NE 'MEAN' then delete;
drop _STAT_;
run; 

/*---- 16. EXPORT IMPUTED MASTERFILE ----*/
/*-----------------------------------------------------------
  Export final masterfile to Excel (input for data_prep.sas)
-----------------------------------------------------------*/
proc export data=masterfile_fcs_mean
    outfile="C:\Users\u0149675\OneDrive - KU Leuven\proj-MoodBugs - Boushra Dalile's files\Experiments\WP3\WP3.1\Manuscript\rebuttal\data\masterfile_imputed.xlsx"
    dbms=xlsx
    replace;
    sheet="imputed";
run;
