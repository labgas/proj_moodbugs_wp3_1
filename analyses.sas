/*======================================================================*/
/* MOODBUGS WP3.1 - MAIN ANALYSES                                       */
/* PROJECT:                                                             */
/* Inter-Individual Differences in Multi-Modal Stress Responses are     */
/* associated with Short-Chain Fatty Acids and Gut Microbial Genera in  */
/* Healthy Men                                                          */
/*                                                                      */
/*   Author: Annalena Fuchs. Revised for the Translational Psychiatry   */
/*   resubmission (manuscript 2026TP002569), November 2026.             */
/*                                                                      */
/* PIPELINE (run in this order)                                         */
/*   1. imputation.sas     -> masterfile_imputed.xlsx, masterfile_raw.xlsx */
/*   2. data_prep.sas      -> bc_*.xlsx       (imputed data)            */
/*      data_prep_cc.sas   -> bc_*_cc.xlsx    (non-imputed data)        */
/*   3. analyses.sas       -> imputed results          (this file)      */
/*      analyses_cc.sas    -> complete-case results (sets MODE = cc     */
/*                            and runs this file)                       */
/*                                                                      */
/* OUTPUT (suffix _cc in complete-case mode)                            */
/*   results_all.xlsx / results_cc.xlsx   every effect of every model,  */
/*                                        with pFDR and pHolm           */
/*   corr_partial&sfx..xlsx, corr_unadjusted&sfx..xlsx                  */
/*                                        SCFA producers x SCFAs        */
/*   enterotype_lsmeans&sfx..xlsx         adjusted means per enterotype */
/*   figures in rebuttal\figures (imputed) or rebuttal\figures\cc       */
/*                                                                      */
/* MODEL SPECIFICATION (all models)                                     */
/*   - PROC MIXED, Kenward-Roger df (ddfm=kr2)                          */
/*   - repeated outcomes (MAST cortisol, CAR, VAS): unstructured        */
/*     within-participant covariance (repeated Snum / type=un)          */
/*   - cohort as fixed effect; covariates age and BMI, plus             */
/*       fiber intake          for serum SCFA models                    */
/*       fiber + fecal moisture for fecal SCFA, genus, alpha diversity, */
/*                              enterotype and microbial load models    */
/*   - multiple testing: Holm within SCFA families, Benjamini-Hochberg  */
/*     FDR within genus / diversity / load families (%fdr macro)        */
/*======================================================================*/

/*---------------------------------------------------------------------*/
/* 0. SETTINGS                                                         */
/*   MODE = imputed (default) or cc. analyses_cc.sas sets MODE = cc    */
/*   before including this file.                                       */
/*---------------------------------------------------------------------*/
/* PATHS - edit for your machine (see README, section 6)               */
/*   root = folder that holds data\ (inputs and outputs) and figures\  */
/*   Write an apostrophe in a path as %' inside %str(), for example:   */
/*   %let root = %str(C:\Users\me\Jane Doe%'s files\rebuttal);         */
/*---------------------------------------------------------------------*/
%let root       = %str(C:\path\to\rebuttal);
/* labgascore = local clone of https://github.com/labgas/LaBGAScore   */
%let labgascore = %str(C:\path\to\LaBGAScore);

%macro _set_mode;
    %global mode sfx ddir gpath resfile;
    %if not %length(&mode) %then %let mode = imputed;
    %let ddir = &root\data;
    /* figures: rebuttal\figures (imputed) and rebuttal\figures\cc (complete case) */
    %if &mode = cc %then %do;
        %let sfx     = _cc;
        %let gpath   = &root\figures\cc;
        %let resfile = results_cc;
    %end;
    %else %do;
        %let sfx     = ;
        %let gpath   = &root\figures;
        %let resfile = results_all;
    %end;
    %put NOTE: analyses.sas running in MODE=&mode (input suffix "&sfx", results -> &resfile..xlsx);
%mend;
%global mode;
%_set_mode;

/* helper macro: partial eta-squared (%mixed_effectsize), from LaBGAScore */
%include "&labgascore\stats_tools\sas_macros\mixed_effectsize.sas";

/* send automatic plots (Box-Cox, histograms, residual plots) to the temporary WORK folder, not OneDrive */
ods listing gpath="%sysfunc(pathname(work))";


/* ------------------- */
/* 1. IMPORT           */
/* ------------------- */

/* Analysis files written by data_prep.sas (imputed) or data_prep_cc.sas (&sfx = _cc):
   bc_std_masterfile  one row per participant: Box-Cox transformed and standardized predictors,
                      covariates and raw outcome samples (wide)
   bc_AUC_mast/_car   one row per participant with cortisol AUCg / AUCi (transformed)
   bc_questionnaires  one row per participant with PSS / PANAS (transformed)               */
proc import datafile="&ddir\bc_std_masterfile&sfx..xlsx"
	out= bc_std_masterfile
	dbms=xlsx
	replace;
	getnames=yes;
run; 

proc import datafile="&ddir\bc_AUC_mast&sfx..xlsx"
	out= bc_AUC_mast
	dbms=xlsx
	replace;
	getnames=yes;
run; 

proc import datafile="&ddir\bc_AUC_car&sfx..xlsx"
	out= bc_AUC_car
	dbms=xlsx
	replace;
	getnames=yes;
run; 

proc import datafile="&ddir\bc_questionnaires&sfx..xlsx"
	out= bc_questionnaires
	dbms=xlsx
	replace;
	getnames=yes;
run; 


/*=====================================================================*/
/* 2. EXPLORATORY CORRELATIONS                                         */
/*   Pearson and Spearman correlations printed to the listing only:    */
/*   not exported and not corrected for multiple testing.              */
/*   - fecal vs serum SCFAs (pre-stress and fasted serum)              */
/*   - serum / fecal SCFAs and SCFA-producing genera vs fiber intake   */
/*   - SCFA-producing and other genera vs serum propionate / butyrate  */
/*     (pre-stress and fasted)                                         */
/*   The formal SCFA producers x SCFAs analysis (Figure 2) follows in  */
/*   the next sub-section.                                             */
/*=====================================================================*/

/* CORRELATIONS FECAL SCFAS WITH SERUM SCFAS */ 

proc corr data = bc_std_masterfile pearson spearman; 
	var bc_acetate_pre bc_butyrate_pre bc_propionate_pre serumSCFA_total_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate fecalSCFA_total; 
run; 

proc corr data = bc_std_masterfile pearson spearman; 
	var bc_acetate_fast bc_butyrate_fast bc_propionate_fast serumSCFA_total_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate fecalSCFA_total; 
run; 

/* CORRELATIONS OF SCFAS WITH FIBER */ 

proc corr data = bc_std_masterfile pearson spearman; 
	var bc_fiber;
	with bc_acetate_pre bc_butyrate_pre bc_propionate_pre serumSCFA_total_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate fecalSCFA_total; 
run; 

proc corr data = bc_std_masterfile pearson spearman; 
	var bc_fiber;
	with bc_acetate_fast bc_butyrate_fast bc_propionate_fast; 
run; 

/* CORRELATIONS OF SCFA PRODUCERS WITH FIBER */ 

proc corr data = bc_std_masterfile pearson spearman; 
	var bc_fiber;
	with bc_Anaerostipes_qmp bc_Coprococcus_qmp bc_Faecalibacterium_qmp bc_Roseburia_qmp butyrate_qmp_total propionate_qmp_total bc_Akkermansia_qmp bc_Alistipes_qmp 
	bc_Bacteroides_qmp bc_Prevotella_qmp; 
run; 

/* CORRELATIONS OF SCFA PRODUCERS WITH SCFAS */ 

proc corr data = bc_std_masterfile pearson spearman; 
var bc_propionate_pre; 
with  bc_prevotella_qmp bc_akkermansia_qmp bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp bc_clostridium_IV_qmp bc_bifidobacterium_qmp 
	 bc_anaerostipes_qmp bc_butyricicoccus_qmp bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp 
	bc_ruminococcus_qmp; 
run; 

proc corr data = bc_std_masterfile pearson spearman; 
var bc_butyrate_pre; 
with bc_prevotella_qmp bc_akkermansia_qmp bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp bc_clostridium_IV_qmp bc_bifidobacterium_qmp 
	 bc_anaerostipes_qmp bc_butyricicoccus_qmp bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp bc_ruminococcus_qmp; 
run; 

/* CORRELATIONS OF SCFA PRODUCERS WITH SCFAS */ 

proc corr data = bc_std_masterfile pearson spearman; 
var bc_propionate_fast; 
with  bc_prevotella_qmp bc_akkermansia_qmp bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp bc_clostridium_IV_qmp bc_bifidobacterium_qmp 
	 bc_anaerostipes_qmp bc_butyricicoccus_qmp bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp 
	bc_ruminococcus_qmp; 
run; 

proc corr data = bc_std_masterfile pearson spearman; 
var bc_butyrate_fast; 
with bc_prevotella_qmp bc_akkermansia_qmp bc_bacteroides_qmp bc_roseburia_qmp bc_coprococcus_qmp bc_faecalibacterium_qmp bc_fusicatenibacter_qmp bc_alistipes_qmp bc_clostridium_IV_qmp bc_bifidobacterium_qmp 
	 bc_anaerostipes_qmp bc_butyricicoccus_qmp bc_oscillibacter_qmp bc_clostridium_xviii_qmp bc_clostridium_xlva_qmp bc_clostridium_xlvb_qmp bc_parabacteroides_qmp bc_ruminococcus_qmp; 
run; 

/*---------------------------------------------------------------------*/
/* SCFA PRODUCERS x SERUM / FECAL SCFAs (Figure 2, Supplementary)      */
/*   Pearson correlations between butyrate- and propionate-producing   */
/*   genera (+ composite scores) and their serum (pre-stress) and      */
/*   fecal SCFA.                                                       */
/*   partial=0: unadjusted Pearson r (Figure 2 in the manuscript)      */
/*   partial=1: partial r adjusted for cohort (2 dummies), age, BMI,   */
/*              fiber intake and fecal moisture (Supplementary table)  */
/*   Listwise complete cases within each panel.                        */
/*   Output: corr_partial&sfx..xlsx / corr_unadjusted&sfx..xlsx and    */
/*   heatmaps <scfa>_<partial|unadjusted>_correlations&sfx (svg + png) */
/*   in &gpath. Stars on the heatmaps = uncorrected p                  */
/*   (* <.05, ** <.01, *** <.001); Holm correction within each SCFA    */
/*   (4 genera, composites excluded) is applied in the tables.         */
/*---------------------------------------------------------------------*/

/* working copy of the masterfile with cohort dummies (cohort A = reference) */
data _cp;
    set bc_std_masterfile;
    cohB = (upcase(substr(cohort,1,4)) = 'VEZE');   /* cohort B dummy */
    cohC = (upcase(substr(cohort,1,4)) = 'BUTY');   /* cohort C dummy */
run;

/* display labels for SCFAs and genera (tables and heatmap axes) */
proc format;
    value $scfafmt
        'bc_butyrate_pre'    = 'Serum butyrate'
        'bc_fecalbutyrate'   = 'Fecal butyrate'
        'bc_propionate_pre'  = 'Serum propionate'
        'bc_fecalpropionate' = 'Fecal propionate';
    value $genfmt
        'bc_Anaerostipes_qmp'     = 'Anaerostipes'
        'bc_Coprococcus_qmp'      = 'Coprococcus'
        'bc_Faecalibacterium_qmp' = 'Faecalibacterium'
        'bc_Roseburia_qmp'        = 'Roseburia'
        'butyrate_qmp_total'      = 'Butyrate-producer composite score'
        'bc_Akkermansia_qmp'      = 'Akkermansia'
        'bc_Alistipes_qmp'        = 'Alistipes'
        'bc_Bacteroides_qmp'      = 'Bacteroides'
        'bc_Prevotella_qmp'       = 'Prevotella'
        'propionate_qmp_total'    = 'Propionate-producer composite score';
run;

/* one panel: correlations of &rows (genera) with &cols (SCFAs), appended to CP_ALL */
/*---------------------------------------------------------------------*/
/* MACRO %pcorr                                                        */
/*   rows=    genus variables (+ composite score)                      */
/*   cols=    SCFA variables (serum pre-stress and fecal)              */
/*   panel=   panel name (butyrate | propionate), stored in PANEL      */
/*   partial= 1: partial r adjusted for cohB cohC age bmi bc_fiber     */
/*            bc_moisture; 0: unadjusted Pearson r                     */
/*   Steps: listwise complete cases on rows + cols (+ adjusters if     */
/*   partial=1) -> PROC CORR -> long format.                           */
/*   Output: rows appended to WORK.CP_ALL (panel scfa genus r p n),    */
/*   n = listwise N of the panel.                                      */
/*---------------------------------------------------------------------*/
%macro pcorr(rows=, cols=, panel=, partial=);
    %local i v pl adj;
    %let adj = cohB cohC age bmi bc_fiber bc_moisture;
    data _cpcc;
        set _cp;
        if nmiss(of &rows &cols %if &partial %then &adj;) = 0;
    run;
    proc sql noprint; select count(*) into :nobs trimmed from _cpcc; quit;

    ods exclude all;
    proc corr data=_cpcc pearson;
        var &rows;
        with &cols;
        %if &partial %then %do;
            partial &adj;
            ods output PartialPearsonCorr=_pc;
        %end;
        %else %do;
            ods output PearsonCorr=_pc;
        %end;
    run;
    ods exclude none;

    /* long format: one row per SCFA x genus with r, p, n */
    %let pl = ;
    %do i = 1 %to %sysfunc(countw(&rows, %str( )));
        %let v = %scan(&rows, &i, %str( ));
        %let pl = &pl P&v;
    %end;
    data _l;
        length panel $12 scfa $32 genus $32;
        set _pc;
        panel = "&panel"; scfa = Variable;
        array rr{*} &rows;
        array pp{*} &pl;
        do k = 1 to dim(rr);
            genus = vname(rr{k}); r = rr{k}; p = pp{k}; n = &nobs;
            output;
        end;
        keep panel scfa genus r p n;
    run;
    proc append base=cp_all data=_l force; run;
%mend;

/* heatmap for one panel; star colour white on dark cells */
/*---------------------------------------------------------------------*/
/* MACRO %hm                                                           */
/*   panel= panel in CP_ALL to plot (butyrate | propionate)            */
/*   name=  image base name (&sfx is appended)                         */
/*   leg=   title of the colour gradient legend                        */
/*   Output: heatmap of r (SCFA x genus) with significance stars, as   */
/*   svg and png in &gpath. Grey scale runs over the r range of the    */
/*   panel; stars are white on the darker half, black otherwise.       */
/*---------------------------------------------------------------------*/
%macro hm(panel=, name=, leg=);
    proc sql noprint;
        select min(r), max(r) into :lo trimmed, :hi trimmed from cp_all where panel = "&panel";
    quit;
    data _h;
        length st_w st_b $3;
        set cp_all (where=(panel = "&panel"));
        if r < (&lo + &hi) / 2 then do; st_w = stars; st_b = ''; end;
        else do; st_b = stars; st_w = ''; end;
    run;
    ods listing gpath="&gpath" image_dpi=500;
    %local fmt f;
    %do f = 1 %to 2;
        %let fmt = %scan(svg png, &f);
        ods graphics / reset imagename="&name&sfx" imagefmt=&fmt noborder height=6.5cm width=10cm;
        proc sgplot data=_h noautolegend;
            heatmapparm x=scfa_lab y=genus_lab colorresponse=r / colormodel=(black lightgray white) outline name='hm';
            text x=scfa_lab y=genus_lab text=st_w / textattrs=(color=white family="Arial" size=9 weight=bold);
            text x=scfa_lab y=genus_lab text=st_b / textattrs=(color=black family="Arial" size=9 weight=bold);
            xaxis display=(nolabel) discreteorder=data valueattrs=(family="Arial" size=7) fitpolicy=none offsetmin=0.25 offsetmax=0.25;
            yaxis display=(nolabel) discreteorder=data reverse valueattrs=(family="Arial" size=7 style=italic) offsetmin=0.1 offsetmax=0.1;
            gradlegend 'hm' / title="&leg" titleattrs=(family="Arial" size=7 weight=bold);
        run;
    %end;
    ods _all_ close;
    ods graphics off;
    ods listing gpath="%sysfunc(pathname(work))";   /* back to WORK */
%mend;

/* full set for one version (partial = 0 / 1) */
/*---------------------------------------------------------------------*/
/* MACRO %corr_set                                                     */
/*   partial= 0 (unadjusted, Figure 2) | 1 (partial, Supplementary)    */
/*   Steps: empty CP_ALL; %pcorr for the butyrate panel (4 butyrate    */
/*   producers + composite x serum/fecal butyrate) and the propionate  */
/*   panel (4 propionate producers + composite x serum/fecal           */
/*   propionate); labels and uncorrected stars; Holm within each SCFA  */
/*   over the 4 genera (composites excluded, so the family size is 4); */
/*   export corr_<partial|unadjusted>&sfx..xlsx to &ddir; heatmaps.    */
/*---------------------------------------------------------------------*/
%macro corr_set(partial=);
    %local tag leg;
    %if &partial %then %do; %let tag = partial;    %let leg = Partial r; %end;
    %else              %do; %let tag = unadjusted; %let leg = Pearson%str(%')s r; %end;

    proc datasets lib=work nolist; delete cp_all; quit;
    %pcorr(rows=bc_Anaerostipes_qmp bc_Coprococcus_qmp bc_Faecalibacterium_qmp bc_Roseburia_qmp butyrate_qmp_total,
           cols=bc_butyrate_pre bc_fecalbutyrate, panel=butyrate, partial=&partial);
    %pcorr(rows=bc_Akkermansia_qmp bc_Alistipes_qmp bc_Bacteroides_qmp bc_Prevotella_qmp propionate_qmp_total,
           cols=bc_propionate_pre bc_fecalpropionate, panel=propionate, partial=&partial);

    /* labels, uncorrected stars */
    data cp_all;
        set cp_all;
        length stars $3 scfa_lab genus_lab $40;
        if p < 0.001 then stars = '***'; else if p < 0.01 then stars = '**'; else if p < 0.05 then stars = '*'; else stars = '';
        scfa_lab  = put(scfa, $scfafmt.);
        genus_lab = put(genus, $genfmt.);
        composite = (index(genus, 'qmp_total') > 0);
    run;

    /* Holm within each SCFA over the 4 genera (composite scores excluded) */
    proc sort data=cp_all out=_hp (where=(composite = 0)); by scfa p; run;
    data _hp;
        set _hp; by scfa;
        retain k run_max;
        if first.scfa then do; k = 0; run_max = 0; end;
        k + 1;
        p_holm = min(1, (4 - k + 1) * p);
        run_max = max(run_max, p_holm);
        p_holm = run_max;
        keep scfa genus p_holm;
    run;
    proc sql;
        create table cp_out as
        select a.panel, a.scfa_lab, a.genus_lab, a.r, a.p, b.p_holm, a.n, a.stars
        from cp_all as a left join _hp as b
             on a.scfa = b.scfa and a.genus = b.genus
        order by a.panel, a.scfa_lab, a.composite, a.genus_lab;
    quit;
    proc export data=cp_out outfile="&ddir\corr_&tag&sfx..xlsx" dbms=xlsx replace;
        sheet="correlations";
    run;

    /* heatmaps for both panels */
    %hm(panel=butyrate,   name=butyrate_&tag._correlations,   leg=&leg);
    %hm(panel=propionate, name=propionate_&tag._correlations, leg=&leg);
%mend;

%corr_set(partial=0);   /* unadjusted: Figure 2 */
%corr_set(partial=1);   /* partial:    Supplementary table */

/*---------------------------------------------------------------------*/
/* EXPLORATORY CORRELATIONS (continued)                                */
/*   alpha diversity (observed, Shannon, inverse Simpson) and fecal    */
/*   moisture vs serum / fecal SCFAs, then partial correlations of     */
/*   SCFA producers with serum / fecal SCFAs. Listing output only.     */
/*---------------------------------------------------------------------*/

/* Correlations fecal parameters and scfas */
proc corr data = bc_std_masterfile spearman pearson; 
	var bc_shannon;
	with bc_acetate_pre bc_butyrate_pre bc_propionate_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate; 
run; 

proc corr data = bc_std_masterfile spearman pearson; 
	var bc_observed;
	with bc_acetate_pre bc_butyrate_pre bc_propionate_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate; 
run; 

proc corr data = bc_std_masterfile spearman pearson; 
	var simpson_inv;
	with bc_acetate_pre bc_butyrate_pre bc_propionate_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate; 
run; 

proc corr data = bc_std_masterfile spearman pearson; 
	var bc_moisture;
	with bc_acetate_pre bc_butyrate_pre bc_propionate_pre bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate; 
run; 


/* PARTIAL CORRELATION ANALYSES */ 

/* run partial correlation analyses */
/* (older exploratory version: adjustment sets differ between the four   */
/*  calls; the reported partial correlations come from %corr_set above)  */

proc corr data=bc_std_masterfile pearson; 
	var bc_butyrate_pre bc_Roseburia_qmp bc_Anaerostipes_qmp bc_Coprococcus_qmp bc_Faecalibacterium_qmp butyrate_qmp_total;
	partial bc_fiber; 
run; 

proc corr data = bc_std_masterfile pearson; 
	var bc_fecalbutyrate bc_Roseburia_qmp bc_Anaerostipes_qmp bc_Coprococcus_qmp bc_Faecalibacterium_qmp butyrate_qmp_total; 
	partial bc_fiber bc_moisture; 
run; 

proc corr data=bc_std_masterfile pearson; 
	var bc_propionate_pre bc_Akkermansia_qmp bc_Alistipes_qmp bc_Bacteroides_qmp bc_Prevotella_qmp propionate_qmp_total;
	partial bc_fiber age bmi; 
run; 

proc corr data = bc_std_masterfile pearson; 
	var bc_fecalpropionate bc_Akkermansia_qmp bc_Alistipes_qmp bc_Bacteroides_qmp bc_Prevotella_qmp propionate_qmp_total; 
	partial bc_fiber bc_moisture age bmi; 
run; 

/*=====================================================================*/
/* 3. COHORT EFFECTS                                                   */
/*   One-way ANOVA with Tukey post hoc tests of cohort differences in  */
/*   age, BMI, fiber intake, PSS, PA, NA, AUCg / AUCi MAST and AUCi    */
/*   CAR (transformed scale). Listing output only, not exported.       */
/*=====================================================================*/

proc anova data = bc_std_masterfile; 
	class cohort; 
	model age = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_std_masterfile; 
	class cohort; 
	model bmi = cohort; 
	means cohort / tukey; 
run; 

proc glm data = bc_std_masterfile; 
	class cohort; 
	model bc_fiber = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_questionnaires; 
	class cohort; 
	model bc_pss = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_questionnaires; 
	class cohort; 
	model bc_pa = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_questionnaires; 
	class cohort; 
	model bc_na = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_AUC_mast; 
	class cohort; 
	model bc_aucg = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_AUC_mast; 
	class cohort; 
	model bc_auci = cohort; 
	means cohort / tukey; 
run; 

proc anova data = bc_AUC_car; 
	class cohort; 
	model bc_auci_car = cohort; 
	means cohort / tukey; 
run;

/*=====================================================================*/
/*=====================================================================*/
/* SCFA MODELS - RE-SPECIFIED FOR REBUTTAL                             */
/* - cohort, age, bmi as fixed covariates (+ bc_fiber for SCFA models; */
/*   + bc_fiber bc_moisture for fecal SCFA models)                     */
/* - Kenward-Roger (2009) df: ddfm=kr2                                 */
/* - repeated-measures models: repeated Snum / subject=ppNrs type=un   */
/* - no random cohort                                                  */
/* - fasted models: SCFA cohort has no fasted sample -> 2 cohorts      */
/*=====================================================================*/
/*=====================================================================*/

/*---------------------------------------------------------------------*/
/* 4. MODEL SETTINGS AND MACROS                                        */
/*---------------------------------------------------------------------*/

/* start with empty result collections (filled by %collect and %fdr) */
proc datasets lib=work nolist nowarn;
    delete results_all fdr_all;
quit;

/* covariate sets */
%let cov_fib   = cohort age bmi;                        /* fiber models        */
%let cov_scfa  = cohort age bmi bc_fiber;               /* serum SCFA models   */
%let cov_fecal = cohort age bmi bc_fiber bc_moisture;   /* fecal SCFA models   */

/* predictors needed in the long datasets */
%let scfa_keep = cohort age bmi bc_fiber bc_moisture
                 bc_acetate_pre bc_butyrate_pre bc_propionate_pre serumSCFA_total_pre
                 bc_acetate_fast bc_butyrate_fast bc_propionate_fast serumSCFA_total_fast
                 bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate fecalSCFA_total;

/* graph settings (EMF registry, once) */
/* figure folder &gpath is set in section 0 (depends on MODE) */

/* write a registry entry to WORK and import it, so that EMF output is   */
/* written as dual EMF / EMF+ metafiles                                  */
%let workdir=%trim(%sysfunc(pathname(work)));
data _null_;
   file "&workdir./emf94.sasxreg";
   put '[CORE\PRINTING\PRINTERS\EMF\ADVANCED]';
   put '"Description"="Enhanced Metafile Format"';
   put '"Metafile Type"="DUAL"';
run;
proc registry import="&workdir./emf94.sasxreg";
run;

proc format;
  /* legend labels for the -2 / 0 / +2 SD lines in %graph_long figures */
  value sdfmt
    -2 = "Mean - 2 SD"
     0 = "Mean"
     2 = "Mean + 2 SD";
run;

/*---------------------------------------------------------------------*/
/* MACRO 1: repeated-measures model (MAST, CAR, VAS)                   */
/*   out= short name; creates lsmeans=&out, t3_&out, pm_&out, es_&out  */
/*---------------------------------------------------------------------*/
/* Parameters                                                          */
/*   data=   long dataset, one row per participant x timepoint (Snum)  */
/*   dv=     transformed outcome (bc_con or bc_vas)                    */
/*   pred=   continuous, z-standardized predictor                      */
/*   cov=    covariate list (&cov_fib, &cov_scfa, &cov_fecal, ...)     */
/*   out=    short model name: used in all dataset names below and     */
/*           written (upper case) as MODEL in RESULTS_ALL              */
/*   label=  descriptive label written to RESULTS_ALL                  */
/*   levels= predictor values (SD units) for the LS means              */
/* Model: dv = cov + Snum + pred + Snum*pred, repeated Snum within     */
/*   ppNrs (type=un), ddfm=kr2. ESTIMATE 'avg' = predictor slope       */
/*   averaged over the k timepoints.                                   */
/* Creates: &out (LS means per Snum at each level), t3_&out (type 3    */
/*   tests), sf_&out (fixed-effect solution), est_&out (avg slope),    */
/*   pm_&out (predicted values, studentized residuals), es_&out        */
/*   (partial eta-squared, %mixed_effectsize); residual histogram,     */
/*   QQ plot and residual-vs-predicted plot to WORK.                   */
/* Appends: one row per type 3 effect to RESULTS_ALL (via %collect).   */
/*---------------------------------------------------------------------*/
%macro long_mod(data=, dv=, pred=, cov=, out=, label=, levels=-2 -1 0 1 2);
    %local i k;
    proc sql noprint; select count(distinct Snum) into :k trimmed from &data; quit;
    proc mixed data=&data;
        class ppNrs Snum cohort;
        model &dv = &cov Snum &pred Snum*&pred / outpm=pm_&out solution ddfm=kr2 residual;
        repeated Snum / subject=ppNrs type=un r rcorr;
        %do i = 1 %to %sysfunc(countw(&levels, %str( )));
            lsmeans Snum / at &pred = %scan(&levels, &i, %str( ));
        %end;
        /* main-effect estimate = slope averaged over timepoints (what the main-effect F tests) */
        estimate 'avg' &pred &k Snum*&pred %do i = 1 %to &k; 1 %end; / divisor=&k;
        ods output lsmeans=&out tests3=t3_&out solutionf=sf_&out estimates=est_&out;
    run;

    /* check normality of residuals */
    proc univariate data=pm_&out;
        var StudentResid;
        histogram StudentResid / normal;
        qqplot StudentResid / normal;
    run;

    /* check heteroscedasticity */
    proc sgplot data=pm_&out;
        scatter x=Pred y=StudentResid;
        refline 0 / axis = y;
    run;

    /* effect size */
    %mixed_effectsize(tests3 = t3_&out,
                      model  = MARGINAL,
                      resids = pm_&out,
                      dv     = &dv,
                      out    = es_&out,
                      label  = %str(&label));

    %collect(out=&out, label=%str(&label), cov=&cov);
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 2: cross-sectional model (AUC, PSS, PA, NA)                   */
/*---------------------------------------------------------------------*/
/* Parameters as in %long_mod; data= has one row per participant and  */
/*   levels= is ignored.                                               */
/* Model: dv = cov + pred, ddfm=kr2. ESTIMATE 'avg' = predictor slope. */
/* Creates: t3_&out, sf_&out, cp_&out (covariance parameters, used by  */
/*   %graph_cs), est_&out, pm_&out, es_&out; residual diagnostics to   */
/*   WORK. No LS means.                                                */
/* Appends: one row per type 3 effect to RESULTS_ALL (via %collect).   */
/*---------------------------------------------------------------------*/
%macro cs_mod(data=, dv=, pred=, cov=, out=, label=, levels=);  /* levels= not used; kept so calls match %long_mod */
    proc mixed data=&data;
        class cohort;
        model &dv = &cov &pred / outpm=pm_&out solution ddfm=kr2 residual;
        estimate 'avg' &pred 1;
        ods output tests3=t3_&out solutionf=sf_&out covparms=cp_&out estimates=est_&out;
    run;

    /* check normality of residuals */
    proc univariate data=pm_&out;
        var StudentResid;
        histogram StudentResid / normal;
        qqplot StudentResid / normal;
    run;

    /* check heteroscedasticity */
    proc sgplot data=pm_&out;
        scatter x=Pred y=StudentResid;
        refline 0 / axis = y;
    run;

    /* effect size */
    %mixed_effectsize(tests3 = t3_&out,
                      model  = MARGINAL,
                      resids = pm_&out,
                      dv     = &dv,
                      out    = es_&out,
                      label  = %str(&label));

    %collect(out=&out, label=%str(&label), cov=&cov);
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 3: lsmeans graph (-2 SD, mean, +2 SD)                         */
/*   type = MAST | CAR | VAS ; yvals = y-axis values                   */
/*---------------------------------------------------------------------*/
/* Parameters                                                          */
/*   lsm=   LS-means dataset from %long_mod (= its out=)               */
/*   pred=  predictor; lines are drawn at -2, 0 and +2 SD              */
/*   name=  image name (EMF, written to &gpath; no &sfx suffix, the    */
/*          mode is reflected in the folder)                           */
/*   type=  sets the x axis: MAST (minutes relative to stress onset),  */
/*          CAR (5 awakening samples) or VAS (3 ratings)               */
/*   yvals= y-axis tick values                                         */
/* Plots LS mean +/- 1 SE per timepoint.                               */
/*---------------------------------------------------------------------*/
%macro graph_long(lsm=, pred=, name=, type=, yvals=);
    data _g;
        set &lsm;
        where &pred in (-2 0 2);
        std1 = Estimate - StdErr;
        std2 = Estimate + StdErr;
        %if &type = MAST %then %do;
            xval = choosen(Snum, -20, 0, 5, 15, 25, 35, 45, 55);
        %end;
        %else %do;
            xval = Snum;
        %end;
        format &pred sdfmt.;
    run;

    title;
    ods listing gpath="&gpath" image_DPI=500;
    ods graphics on / imagename="&name" imagefmt=emf noborder height=6.5cm width=5cm;
    goptions device=emfdual;

    proc sgplot data=_g noborder nowall noopaque noautolegend;
        styleattrs datacontrastcolors=(liggr daggr bl)
                   datacolors=(black)
                   datalinepatterns=(solid)
                   datasymbols=(TriangleDownFilled DiamondFilled TriangleFilled);
        scatter x=xval y=Estimate / yerrorupper=std2 yerrorlower=std1 group=&pred markerattrs=(size=0);
        series  x=xval y=Estimate / group=&pred markers markerattrs=(size=6) lineattrs=(thickness=2) name="lines";
        %if &type = MAST %then %do;
            xaxis values=(-20 -10 0 5 15 25 35 45 55) type=linear label="Time (min)" valuesrotate=vertical
                  valueattrs=(Family="Arial" Size=5 Color=Black) labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
            yaxis label="Cortisol (ng/ml)" values=(&yvals)
                  valueattrs=(Family="Arial" Size=5 Color=Black) labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
        %end;
        %else %if &type = CAR %then %do;
            xaxis values=(1 to 5 by 1) valuesdisplay=("t+00" "t+15" "t+30" "t+45" "t+60") label="Time (min)" valuesrotate=vertical
                  valueattrs=(Family="Arial" Size=5 Color=Black) labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
            yaxis label="Cortisol (ng/ml)" values=(&yvals)
                  valueattrs=(Family="Arial" Size=5 Color=Black) labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
        %end;
        %else %do;
            xaxis values=(1 to 3 by 1) valuesdisplay=("pre-stress" "mid-stress" "post-stress") label=" " valuesrotate=vertical
                  valueattrs=(Family="Arial" Size=5 Color=Black) labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
            yaxis label="Self-reported stress" values=(&yvals)
                  valueattrs=(Family="Arial" Size=5 Color=Black) labelattrs=(Family="Arial" Size=10 Weight=Bold Color=Black);
        %end;
        keylegend "lines" / title="" noborder location=outside position=bottom valueattrs=(Family="Arial" Size=5 Color=Black);
    run;

    ods _all_ close;
    ods graphics off;
    ods listing gpath="%sysfunc(pathname(work))";   /* plots to temporary WORK folder, not OneDrive */
    goptions reset=all;
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 4: FDR over a family of models                                */
/*   keeps only the predictor main effect and Snum*predictor           */
/*---------------------------------------------------------------------*/
/* Parameters                                                          */
/*   name= family name (written to FAMILY in FDR_ALL)                  */
/*   sets= list of t3_<model> datasets that form the family            */
/* Steps: stack the type 3 tests of all models; drop time, cohort and  */
/*   covariate rows, so the family holds the predictor main effect     */
/*   (cross-sectional models) or the main effect + Snum*predictor      */
/*   (repeated models); PROC MULTTEST gives Benjamini-Hochberg FDR and */
/*   Holm (step-down Bonferroni) adjusted p over all retained tests.   */
/* Creates: p_&name (raw p), mt_&name (adjusted p).                    */
/* Appends: FDR_ALL (family model Effect raw_p fdr_p stpbon_p), later  */
/*   joined to RESULTS_ALL on model + Effect for the export.           */
/*---------------------------------------------------------------------*/
%macro fdr(name=, sets=);
    %local i;
    data p_&name;
        length Effect $64 _src $41 model $40;
        set %do i = 1 %to %sysfunc(countw(&sets, %str( )));
                %scan(&sets, &i, %str( )) (keep=Effect ProbF)
            %end; indsname=_src;
        model = upcase(substr(scan(_src, 2, '.'), 4));   /* T3_xxx -> XXX = model name */
        if upcase(Effect) in ("SNUM" "COHORT" "AGE" "BMI" "BC_FIBER" "BC_MOISTURE") then delete;
        raw_p = ProbF;
        drop _src;
    run;

    proc sort data=p_&name;
        by raw_p;
    run;

    /* FDR (Benjamini-Hochberg) and Holm (step-down Bonferroni) */
    proc multtest inpvalues=p_&name fdr holm out=mt_&name;
    run;

    data _fam;
        length family $40;
        set mt_&name;
        family = "&name";
        keep family model Effect raw_p fdr_p stpbon_p;
    run;
    proc append base=fdr_all data=_fam force; run;
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 4b: collect results of one model into RESULTS_ALL             */
/*   F, df, p, partial eta-squared for every effect; estimate +/- SE   */
/*   for the predictor (averaged over timepoints) and the covariates   */
/*---------------------------------------------------------------------*/
/* Called at the end of %long_mod, %cs_mod, %long_bin and %cs_bin.     */
/* Parameters                                                          */
/*   out=   model name (reads t3_&out, sf_&out and, if present,        */
/*          est_&out)                                                  */
/*   label= model label                                                */
/*   cov=   covariate list of the model (to flag covariate rows)       */
/* Each type 3 effect gets a ROLE (time, cohort, covariate,            */
/*   interaction, predictor); Est/SE are filled for covariates (from   */
/*   sf_&out) and for the predictor (avg estimate from est_&out;       */
/*   missing when no estimate was requested, e.g. enterotype).         */
/*   partial_eta2 = NumDF*F / (NumDF*F + DenDF). MSEQ = run order of   */
/*   the model (global counter _mseq), ORDER = row within the model.   */
/* Appends: rows to RESULTS_ALL.                                       */
/*---------------------------------------------------------------------*/
%global _mseq;
%let _mseq = 0;
%macro collect(out=, label=, cov=);
    %local pe pse;
    %let pe = .; %let pse = .;
    %let _mseq = %eval(&_mseq + 1);   /* run order of the models */
    %if %sysfunc(exist(est_&out)) %then %do;
        data _null_;
            set est_&out (obs=1);
            call symputx('pe', Estimate);
            call symputx('pse', StdErr);
        run;
    %end;

    data _sfc;
        length ue $64;
        set sf_&out;
        ue = upcase(Effect);
        Est = Estimate; SE = StdErr;
        if ue in ("AGE" "BMI" "BC_FIBER" "BC_MOISTURE");
        keep ue Est SE;
    run;

    data _r;
        length model $40 label $120 Effect $64 role $12 ue $64;
        if _n_ = 1 then do;
            declare hash h(dataset: '_sfc');
            h.defineKey('ue'); h.defineData('Est', 'SE'); h.defineDone();
        end;
        set t3_&out;
        model = upcase("&out");
        label = "&label";
        ue    = upcase(Effect);
        Est = .; SE = .;
        if ue = "SNUM" then role = "time";
        else if ue = "COHORT" then role = "cohort";
        else if findw(upcase("&cov"), strip(ue), ' ') > 0 then do;
            role = "covariate";
            if h.find() ne 0 then do; Est = .; SE = .; end;
        end;
        else if index(Effect, '*') > 0 then role = "interaction";
        else do;
            role = "predictor";
            Est = &pe; SE = &pse;
        end;
        partial_eta2 = (NumDF * FValue) / (NumDF * FValue + DenDF);
        mseq  = &_mseq;
        order = _n_;
        drop ue;
    run;

    proc append base=results_all data=_r force; run;
%mend;


/*---------------------------------------------------------------------*/
/* MAST CORTISOL                                                       */
/*---------------------------------------------------------------------*/
/* Outcome: salivary cortisol at 8 MAST timepoints (s0-s7), Box-Cox    */
/*   transformed (lambda = -0.5, shift +1); 11 participants with       */
/*   vasovagal reactions excluded.                                     */
/* Models (%long_mod, one predictor per model):                        */
/*   fiber               cov = &cov_fib                                */
/*   pre-stress serum    cov = &cov_scfa  (acetate, butyrate,          */
/*                                         propionate, total)          */
/*   fasted serum        cov = &cov_scfa  (cohorts B and C only)       */
/*   fecal               cov = &cov_fecal (acetate, butyrate,          */
/*                                         propionate, total)          */
/* Correction families: see the %fdr calls below.                      */
/*---------------------------------------------------------------------*/

data masterfile_mast_bc;
	set bc_std_masterfile;
run;

*1st step: transpose to long format;
proc sort data=masterfile_mast_bc;
	by ppNrs;
run;

data masterfile_mast_bc;
	set masterfile_mast_bc;
	keep ppNrs s0 s1 s2 s3 s4 s5 s6 s7 cohort age bmi bc_fiber bc_moisture bc_acetate_pre bc_acetate_fast bc_butyrate_pre bc_acetate_all bc_butyrate_all bc_propionate_all
	bc_butyrate_fast bc_propionate_pre bc_propionate_fast serumSCFA_total_pre serumSCFA_total_fast bc_fecalacetate bc_fecalbutyrate bc_fecalpropionate fecalSCFA_total;
run; 

data MAST_long_bc;
set masterfile_mast_bc;
   array m{8} s0 s1 s2 s3 s4 s5 s6 s7;
ppNrs + 0;
   do snum=1 to 8;
   	con=m{snum};
output;
   end;
   drop s0-s7;
run;

/*delete participants with vasovagal reactions*/
data MAST_long_bc;
	set MAST_long_bc;
	if ppNrs = 305 OR ppNrs = 316 OR ppNrs = 319 OR ppNrs = 338 OR ppNrs = 343 OR ppNrs = 344 OR ppNrs = 346 OR ppNrs = 349 OR ppNrs = 352 OR ppNrs = 360 OR ppNrs = 374 then delete;
run;

*2nd step: Box-Cox transform the DV;

proc univariate data=MAST_long_bc freq;
	var con;
	histogram con / normal lognormal (sigma=est theta=est zeta=est);
run;

data MAST_long_bc;
	set MAST_long_bc;
	z=0;
run;

/* estimate the Box-Cox lambda (z = constant dummy regressor); the     */
/* selected lambda (-0.5) is hard-coded in the next data step          */
proc transreg data=MAST_long_bc maxiter=0 nozeroconstant;
   model BoxCox(con/parameter=1) = identity(z);
run;

data MAST_long_bc;
	set MAST_long_bc;
	bc_con = ((con + 1)**-0.5 -1)/-0.5;
run;

/* check variable distributions */ 
proc univariate data=MAST_long_bc normal;
	var bc_con;
	histogram bc_con / normal;
	qqplot bc_con / normal;
run;

/* FIBER */
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_fiber, cov=&cov_fib, out=mast_fib, label=Cortisol MAST - fiber, levels=-2 0 2);
%graph_long(lsm=mast_fib, pred=bc_fiber, name=mast_fiber, type=MAST, yvals=0.4 to 1.4 by 0.2);

/* PRE-STRESS */
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_acetate_pre,      cov=&cov_scfa, out=mast_ace_pre, label=Cortisol MAST - acetate pre);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_butyrate_pre,     cov=&cov_scfa, out=mast_but_pre, label=Cortisol MAST - butyrate pre);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_propionate_pre,   cov=&cov_scfa, out=mast_pro_pre, label=Cortisol MAST - propionate pre);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=serumSCFA_total_pre, cov=&cov_scfa, out=mast_tot_pre, label=Cortisol MAST - total SCFA pre);

%graph_long(lsm=mast_ace_pre, pred=bc_acetate_pre,    name=mast_acetate_pre,    type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=mast_but_pre, pred=bc_butyrate_pre,   name=mast_butyrate_pre,   type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=mast_pro_pre, pred=bc_propionate_pre, name=mast_propionate_pre, type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=mast_tot_pre, pred=serumSCFA_total_pre, name=mast_serumscfatotal_pre, type=MAST, yvals=0.4 to 1.4 by 0.2);

/* FASTED */
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_acetate_fast,      cov=&cov_scfa, out=mast_ace_fast, label=Cortisol MAST - acetate fasted);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_butyrate_fast,     cov=&cov_scfa, out=mast_but_fast, label=Cortisol MAST - butyrate fasted);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_propionate_fast,   cov=&cov_scfa, out=mast_pro_fast, label=Cortisol MAST - propionate fasted);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=serumSCFA_total_fast, cov=&cov_scfa, out=mast_tot_fast, label=Cortisol MAST - total SCFA fasted);

/* FECAL */
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_fecalacetate,    cov=&cov_fecal, out=mast_face, label=Cortisol MAST - fecal acetate);
%graph_long(lsm=mast_face, pred=bc_fecalacetate, name=mast_fecalacetate, type=MAST, yvals=0.4 to 1.4 by 0.2);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_fecalbutyrate,   cov=&cov_fecal, out=mast_fbut, label=Cortisol MAST - fecal butyrate);
%graph_long(lsm=mast_fbut, pred=bc_fecalbutyrate, name=mast_fecalbutyrate, type=MAST, yvals=0.4 to 1.4 by 0.2);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=bc_fecalpropionate, cov=&cov_fecal, out=mast_fpro, label=Cortisol MAST - fecal propionate);
%graph_long(lsm=mast_fpro, pred=bc_fecalpropionate, name=mast_fecalpropionate, type=MAST, yvals=0.4 to 1.4 by 0.2);
%long_mod(data=MAST_long_bc, dv=bc_con, pred=fecalSCFA_total,    cov=&cov_fecal, out=mast_ftot, label=Cortisol MAST - fecal total SCFA);
%graph_long(lsm=mast_ftot, pred=fecalSCFA_total, name=mast_fecalSCFAtotal, type=MAST, yvals=0.4 to 1.4 by 0.2);

/* FDR */
/* Three families for this outcome: Holm (and BH FDR) within the three */
/* individual SCFAs (acetate, butyrate, propionate) of each sample     */
/* type: pre-stress serum, fasted serum, fecal. Total SCFA and fiber   */
/* models are not in a family.                                         */
%fdr(name=mast_pre,   sets=t3_mast_ace_pre t3_mast_but_pre t3_mast_pro_pre);
%fdr(name=mast_fast,  sets=t3_mast_ace_fast t3_mast_but_fast t3_mast_pro_fast);
%fdr(name=mast_fecal, sets=t3_mast_face t3_mast_fbut t3_mast_fpro);

/*---------------------------------------------------------------------*/
/* INTERNAL COMPARISON ONLY: ORIGINAL (PUBLISHED) SPECIFICATION        */
/*   Two MAST propionate models as in the original submission: random */
/*   cohort, no covariates, default df (no kr2). Run only to compare   */
/*   with the re-specified models above. NOT passed to %collect or     */
/*   %fdr and NOT exported; the t3_*_old, LS-means and influence       */
/*   datasets stay in WORK.                                            */
/*---------------------------------------------------------------------*/

/* PROPIONATE - old way, pre-stress */
proc mixed data=MAST_long_bc;
class ppNrs Snum cohort;
model bc_con = Snum bc_propionate_pre Snum*bc_propionate_pre / outpm=outpm1 solution influence residual;
repeated Snum / subject=ppNrs type=un r rcorr;
random cohort; 
lsmeans Snum / at bc_propionate_pre= -2;
*lsmeans Snum / at bc_propionate_pre= -1;
lsmeans Snum / at bc_propionate_pre= 0;
*lsmeans Snum / at bc_propionate_pre= 1;
lsmeans Snum / at bc_propionate_pre= 2;
ods output lsmeans=mast_bc_propionate_pre;
ods output tests3=t3_mast_pro_pre_old;
ods output influence=residuals_bc_propionate_pre;
RUN; QUIT;

/* PROPIONATE - old way, all */
proc mixed data=MAST_long_bc;
class ppNrs Snum cohort;
model bc_con = Snum bc_propionate_all Snum*bc_propionate_all / outpm=outpm1 solution influence residual;
repeated Snum / subject=ppNrs type=un r rcorr;
random cohort; 
lsmeans Snum / at bc_propionate_all= -2;
*lsmeans Snum / at bc_propionate_all= -1;
lsmeans Snum / at bc_propionate_all= 0;
*lsmeans Snum / at bc_propionate_all= 1;
lsmeans Snum / at bc_propionate_all= 2;
ods output lsmeans=mast_bc_propionate_all;
ods output tests3=t3_mast_pro_all_old;
ods output influence=residuals_bc_propionate_all;
RUN; QUIT;


/*---------------------------------------------------------------------*/
/* CAR CORTISOL                                                        */
/*---------------------------------------------------------------------*/
/* Outcome: cortisol awakening response, 5 samples (as1-as5),          */
/*   transformed as log(con + 1).                                      */
/* Models and covariate sets as for MAST cortisol (%long_mod).         */
/* Families car_pre, car_fast, car_fecal: Holm / BH within the three   */
/*   individual SCFAs per sample type; totals and fiber not included.  */
/*---------------------------------------------------------------------*/

/* transpose to long format + Box-Cox DV (lambda = 0 -> log, as before) */
proc sort data=bc_std_masterfile out=masterfile_car;
    by ppNrs;
run;

data car_long_bc;
    set masterfile_car (keep=ppNrs as1-as5 &scfa_keep);
    array m{5} as1-as5;
    do snum = 1 to 5;
        con    = m{snum};
        bc_con = log(con + 1);
        output;
    end;
    drop as1-as5;
run;

proc univariate data=car_long_bc normal;
    var con bc_con;
    histogram con bc_con / normal;
run;

/* FIBER */
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_fiber, cov=&cov_fib, out=car_fib, label=Cortisol CAR - fiber, levels=-2 0 2);
%graph_long(lsm=car_fib, pred=bc_fiber, name=car_fiber, type=CAR, yvals=1.10 to 2.50 by 0.2);

/* PRE-STRESS */
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_acetate_pre,    cov=&cov_scfa, out=car_ace_pre, label=Cortisol CAR - acetate pre);
%graph_long(lsm=car_ace_pre, pred=bc_acetate_pre, name=car_acetate_pre, type=CAR, yvals=1.10 to 2.50 by 0.2);
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_butyrate_pre,   cov=&cov_scfa, out=car_but_pre, label=Cortisol CAR - butyrate pre);
%graph_long(lsm=car_but_pre, pred=bc_butyrate_pre, name=car_butyrate_pre, type=CAR, yvals=1.10 to 2.50 by 0.2);
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_propionate_pre, cov=&cov_scfa, out=car_pro_pre, label=Cortisol CAR - propionate pre);
%graph_long(lsm=car_pro_pre, pred=bc_propionate_pre, name=car_propionate_pre, type=CAR, yvals=1.10 to 2.50 by 0.2);
%long_mod(data=car_long_bc, dv=bc_con, pred=serumSCFA_total_pre,   cov=&cov_scfa, out=car_tot_pre, label=Cortisol CAR - total SCFA pre);
%graph_long(lsm=car_tot_pre, pred=serumSCFA_total_pre, name=car_serumscfa_total_pre, type=CAR, yvals=1.10 to 2.50 by 0.2);

/* FASTED */
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_acetate_fast,      cov=&cov_scfa, out=car_ace_fast, label=Cortisol CAR - acetate fasted);
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_butyrate_fast,     cov=&cov_scfa, out=car_but_fast, label=Cortisol CAR - butyrate fasted);
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_propionate_fast,   cov=&cov_scfa, out=car_pro_fast, label=Cortisol CAR - propionate fasted);
%long_mod(data=car_long_bc, dv=bc_con, pred=serumSCFA_total_fast, cov=&cov_scfa, out=car_tot_fast, label=Cortisol CAR - total SCFA fasted);

/* FECAL */
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_fecalacetate,    cov=&cov_fecal, out=car_face, label=Cortisol CAR - fecal acetate);
%graph_long(lsm=car_face, pred=bc_fecalacetate, name=car_fecalacetate, type=CAR, yvals=1.10 to 2.50 by 0.2);
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_fecalbutyrate,   cov=&cov_fecal, out=car_fbut, label=Cortisol CAR - fecal butyrate);
%graph_long(lsm=car_fbut, pred=bc_fecalbutyrate, name=car_fecalbutyrate, type=CAR, yvals=1.10 to 2.50 by 0.2);
%long_mod(data=car_long_bc, dv=bc_con, pred=bc_fecalpropionate, cov=&cov_fecal, out=car_fpro, label=Cortisol CAR - fecal propionate);
%graph_long(lsm=car_fpro, pred=bc_fecalpropionate, name=car_fecalpropionate, type=CAR, yvals=1.10 to 2.50 by 0.2);
%long_mod(data=car_long_bc, dv=bc_con, pred=fecalSCFA_total,    cov=&cov_fecal, out=car_ftot, label=Cortisol CAR - fecal total SCFA);
%graph_long(lsm=car_ftot, pred=fecalSCFA_total, name=car_totalfecalSCFA, type=CAR, yvals=1.10 to 2.50 by 0.2);

/* FDR */
%fdr(name=car_pre,   sets=t3_car_ace_pre t3_car_but_pre t3_car_pro_pre);
%fdr(name=car_fast,  sets=t3_car_ace_fast t3_car_but_fast t3_car_pro_fast);
%fdr(name=car_fecal, sets=t3_car_face t3_car_fbut t3_car_fpro);


/*---------------------------------------------------------------------*/
/* VAS STRESS                                                          */
/*---------------------------------------------------------------------*/
/* Outcome: self-reported stress (VAS) pre-, mid- and post-stress      */
/*   (stressvol_1-3), Box-Cox transformed (lambda = 0.5, shift +1).    */
/* Models and covariate sets as for MAST cortisol (%long_mod).         */
/* Families vas_pre, vas_fast, vas_fecal: Holm / BH within the three   */
/*   individual SCFAs per sample type; totals and fiber not included.  */
/*---------------------------------------------------------------------*/

/* transpose to long format + Box-Cox DV (lambda = 0.5, constant 1, as before) */
proc sort data=bc_std_masterfile out=masterfile_vas_stress;
    by ppNrs;
run;

data vas_stress;
    set masterfile_vas_stress (keep=ppNrs stressvol_1-stressvol_3 &scfa_keep);
    array m{3} stressvol_1-stressvol_3;
    do snum = 1 to 3;
        vas    = m{snum};
        bc_vas = ((vas + 1)**0.5 - 1)/0.5;
        output;
    end;
    drop stressvol_1-stressvol_3;
run;

proc univariate data=vas_stress normal;
    var vas bc_vas;
    histogram vas bc_vas / normal;
run;

/* FIBER */
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_fiber, cov=&cov_fib, out=vas_fib, label=VAS stress - fiber, levels=-2 0 2);
%graph_long(lsm=vas_fib, pred=bc_fiber, name=vas_fiber, type=VAS, yvals=1 to 3 by 0.5);

/* PRE */
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_acetate_pre,    cov=&cov_scfa, out=vas_ace_pre, label=VAS stress - acetate pre);
%graph_long(lsm=vas_ace_pre, pred=bc_acetate_pre, name=vas_acetate_pre, type=VAS, yvals=1 to 3 by 0.5);
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_butyrate_pre,   cov=&cov_scfa, out=vas_but_pre, label=VAS stress - butyrate pre);
%graph_long(lsm=vas_but_pre, pred=bc_butyrate_pre, name=vas_butyrate_pre, type=VAS, yvals=1 to 3 by 0.5);
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_propionate_pre, cov=&cov_scfa, out=vas_pro_pre, label=VAS stress - propionate pre);
%graph_long(lsm=vas_pro_pre, pred=bc_propionate_pre, name=vas_propionate_pre, type=VAS, yvals=1 to 3 by 0.5);
%long_mod(data=vas_stress, dv=bc_vas, pred=serumSCFA_total_pre,   cov=&cov_scfa, out=vas_tot_pre, label=VAS stress - total SCFA pre);
%graph_long(lsm=vas_tot_pre, pred=serumSCFA_total_pre, name=vas_serumscfatotal_pre, type=VAS, yvals=1 to 3 by 0.5);

/* FASTED */
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_acetate_fast,      cov=&cov_scfa, out=vas_ace_fast, label=VAS stress - acetate fasted);
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_butyrate_fast,     cov=&cov_scfa, out=vas_but_fast, label=VAS stress - butyrate fasted);
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_propionate_fast,   cov=&cov_scfa, out=vas_pro_fast, label=VAS stress - propionate fasted);
%long_mod(data=vas_stress, dv=bc_vas, pred=serumSCFA_total_fast, cov=&cov_scfa, out=vas_tot_fast, label=VAS stress - total SCFA fasted);

/* FECAL */
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_fecalacetate,    cov=&cov_fecal, out=vas_face, label=VAS stress - fecal acetate);
%graph_long(lsm=vas_face, pred=bc_fecalacetate, name=vas_fecalacetate, type=VAS, yvals=1 to 3 by 0.5);
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_fecalbutyrate,   cov=&cov_fecal, out=vas_fbut, label=VAS stress - fecal butyrate);
%graph_long(lsm=vas_fbut, pred=bc_fecalbutyrate, name=vas_fecalbutyrate, type=VAS, yvals=1 to 3 by 0.5);
%long_mod(data=vas_stress, dv=bc_vas, pred=bc_fecalpropionate, cov=&cov_fecal, out=vas_fpro, label=VAS stress - fecal propionate);
%graph_long(lsm=vas_fpro, pred=bc_fecalpropionate, name=vas_fecalpropionate, type=VAS, yvals=1 to 3 by 0.5);
%long_mod(data=vas_stress, dv=bc_vas, pred=fecalSCFA_total,    cov=&cov_fecal, out=vas_ftot, label=VAS stress - fecal total SCFA);
%graph_long(lsm=vas_ftot, pred=fecalSCFA_total, name=vas_fecalSCFAtotal, type=VAS, yvals=1 to 3 by 0.5);

/* FDR */
%fdr(name=vas_pre,   sets=t3_vas_ace_pre t3_vas_but_pre t3_vas_pro_pre);
%fdr(name=vas_fast,  sets=t3_vas_ace_fast t3_vas_but_fast t3_vas_pro_fast);
%fdr(name=vas_fecal, sets=t3_vas_face t3_vas_fbut t3_vas_fpro);


/*---------------------------------------------------------------------*/
/* CROSS-SECTIONAL OUTCOMES: AUCg/AUCi MAST, AUCg/AUCi CAR, PSS, PA, NA */
/*   one block per outcome via %cs_outcome                              */
/*---------------------------------------------------------------------*/
/* MACRO %cs_outcome                                                   */
/*   data= one-row-per-participant dataset (bc_AUC_mast, bc_AUC_car,   */
/*         bc_questionnaires)                                          */
/*   dv=   transformed outcome                                         */
/*   tag=  prefix of the model names (out = &tag._fib, &tag._ace_pre,  */
/*         ...)                                                        */
/*   lab=  outcome label used in the model labels                      */
/* Runs 13 %cs_mod models: fiber (&cov_fib); acetate, butyrate,        */
/*   propionate and total for pre-stress and fasted serum (&cov_scfa;  */
/*   fasted = cohorts B and C only) and for feces (&cov_fecal).        */
/* Families &tag._pre, &tag._fast, &tag._fecal: Holm / BH within the   */
/*   three individual SCFAs per sample type; totals and fiber not in a */
/*   family.                                                           */
%macro cs_outcome(data=, dv=, tag=, lab=);
    /* FIBER */
    %cs_mod(data=&data, dv=&dv, pred=bc_fiber, cov=&cov_fib, out=&tag._fib, label=&lab - fiber);

    /* PRE */
    %cs_mod(data=&data, dv=&dv, pred=bc_acetate_pre,    cov=&cov_scfa, out=&tag._ace_pre, label=&lab - acetate pre);
    %cs_mod(data=&data, dv=&dv, pred=bc_butyrate_pre,   cov=&cov_scfa, out=&tag._but_pre, label=&lab - butyrate pre);
    %cs_mod(data=&data, dv=&dv, pred=bc_propionate_pre, cov=&cov_scfa, out=&tag._pro_pre, label=&lab - propionate pre);
    %cs_mod(data=&data, dv=&dv, pred=serumSCFA_total_pre,   cov=&cov_scfa, out=&tag._tot_pre, label=&lab - total SCFA pre);

    /* FASTED */
    %cs_mod(data=&data, dv=&dv, pred=bc_acetate_fast,      cov=&cov_scfa, out=&tag._ace_fast, label=&lab - acetate fasted);
    %cs_mod(data=&data, dv=&dv, pred=bc_butyrate_fast,     cov=&cov_scfa, out=&tag._but_fast, label=&lab - butyrate fasted);
    %cs_mod(data=&data, dv=&dv, pred=bc_propionate_fast,   cov=&cov_scfa, out=&tag._pro_fast, label=&lab - propionate fasted);
    %cs_mod(data=&data, dv=&dv, pred=serumSCFA_total_fast, cov=&cov_scfa, out=&tag._tot_fast, label=&lab - total SCFA fasted);

    /* FECAL */
    %cs_mod(data=&data, dv=&dv, pred=bc_fecalacetate,    cov=&cov_fecal, out=&tag._face, label=&lab - fecal acetate);
    %cs_mod(data=&data, dv=&dv, pred=bc_fecalbutyrate,   cov=&cov_fecal, out=&tag._fbut, label=&lab - fecal butyrate);
    %cs_mod(data=&data, dv=&dv, pred=bc_fecalpropionate, cov=&cov_fecal, out=&tag._fpro, label=&lab - fecal propionate);
    %cs_mod(data=&data, dv=&dv, pred=fecalSCFA_total,    cov=&cov_fecal, out=&tag._ftot, label=&lab - fecal total SCFA);

    /* FDR */
    %fdr(name=&tag._pre,   sets=t3_&tag._ace_pre t3_&tag._but_pre t3_&tag._pro_pre);
    %fdr(name=&tag._fast,  sets=t3_&tag._ace_fast t3_&tag._but_fast t3_&tag._pro_fast);
    %fdr(name=&tag._fecal, sets=t3_&tag._face t3_&tag._fbut t3_&tag._fpro);
%mend;

/* one %cs_outcome call per cross-sectional outcome (7 outcomes) */
/* AUCg MAST */
%cs_outcome(data=bc_AUC_mast,       dv=bc_aucg,     tag=aucg,  lab=AUCg MAST);
/* AUCi MAST */
%cs_outcome(data=bc_AUC_mast,       dv=bc_auci,     tag=auci,  lab=AUCi MAST);
/* AUCg CAR */
%cs_outcome(data=bc_AUC_car,        dv=bc_aucg_car, tag=aucgc, lab=AUCg CAR);
/* AUCi CAR */
%cs_outcome(data=bc_AUC_car,        dv=bc_auci_car, tag=aucic, lab=AUCi CAR);
/* PSS */
%cs_outcome(data=bc_questionnaires, dv=bc_pss,      tag=pss,   lab=PSS);
/* PA */
%cs_outcome(data=bc_questionnaires, dv=bc_pa,       tag=pa,    lab=PA);
/* NA */
%cs_outcome(data=bc_questionnaires, dv=bc_na,       tag=na,    lab=NA);


/*=====================================================================*/
/* BINARY (DETECTED / UNDETECTED) PREDICTORS - MACROS                  */
/* - predictor in CLASS statement, lsmeans Snum*predictor              */
/* - covariates: cohort age bmi bc_fiber bc_moisture                   */
/*=====================================================================*/

%let cov_bact = cohort age bmi bc_fiber bc_moisture;

proc format;
  value detfmt
     0 = "Undetected"
     1 = "Detected";
run;

/*---------------------------------------------------------------------*/
/* MACRO 5: repeated-measures model, binary predictor (MAST, CAR, VAS) */
/*---------------------------------------------------------------------*/
/* Parameters as in %long_mod, plus                                    */
/*   pred= class predictor (0 = undetected, 1 = detected; also used    */
/*         for the 4-level Enterotype_num)                             */
/*   ref=  optional reference level. Empty: SAS default (last level)   */
/*         and ESTIMATE 'avg' = detected minus undetected, averaged    */
/*         over timepoints (est_&out). Given (enterotype, ref=1): no   */
/*         estimate, so Est/SE of the predictor stay missing.          */
/* Model: dv = cov + Snum + pred + Snum*pred, repeated Snum (type=un), */
/*   ddfm=kr2.                                                         */
/* Creates: &out (LS means Snum*pred), t3_&out, sf_&out, [est_&out],   */
/*   pm_&out, es_&out; residual diagnostics to WORK.                   */
/* Appends: rows to RESULTS_ALL (via %collect).                        */
/*---------------------------------------------------------------------*/
%macro long_bin(data=, dv=, pred=, cov=, out=, label=, ref=);   /* ref= optional reference level, e.g. ref=1 */
    %local i k;
    proc sql noprint; select count(distinct Snum) into :k trimmed from &data; quit;
    proc mixed data=&data;
        class ppNrs Snum cohort &pred %if %length(&ref) %then %do; (ref="&ref") %end;;
        model &dv = &cov Snum &pred Snum*&pred / outpm=pm_&out solution ddfm=kr2 residual;
        repeated Snum / subject=ppNrs type=un r rcorr;
        lsmeans Snum*&pred;
        %if %length(&ref) = 0 %then %do;
            /* detected (1) minus undetected (0), averaged over timepoints */
            estimate 'avg' &pred -&k &k Snum*&pred %do i = 1 %to &k; -1 1 %end; / divisor=&k;
        %end;
        ods output lsmeans=&out tests3=t3_&out solutionf=sf_&out %if %length(&ref) = 0 %then estimates=est_&out;;
    run;

    /* check normality of residuals */
    proc univariate data=pm_&out;
        var StudentResid;
        histogram StudentResid / normal;
        qqplot StudentResid / normal;
    run;

    /* check heteroscedasticity */
    proc sgplot data=pm_&out;
        scatter x=Pred y=StudentResid;
        refline 0 / axis = y;
    run;

    /* effect size */
    %mixed_effectsize(tests3 = t3_&out,
                      model  = MARGINAL,
                      resids = pm_&out,
                      dv     = &dv,
                      out    = es_&out,
                      label  = %str(&label));

    %collect(out=&out, label=%str(&label), cov=&cov);
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 6: cross-sectional model, binary predictor (AUC, PSS, PA, NA) */
/*---------------------------------------------------------------------*/
/* Parameters as in %long_bin; data= has one row per participant.      */
/* Model: dv = cov + pred, ddfm=kr2; ESTIMATE 'avg' = detected minus   */
/*   undetected (only when ref= is empty).                             */
/* Creates: &out (LS means per level), d_&out (pairwise differences    */
/*   with CI), t3_&out, sf_&out, [est_&out], pm_&out, es_&out.         */
/* Appends: rows to RESULTS_ALL (via %collect).                        */
/*---------------------------------------------------------------------*/
%macro cs_bin(data=, dv=, pred=, cov=, out=, label=, ref=);   /* ref= optional reference level */
    proc mixed data=&data;
        class cohort &pred %if %length(&ref) %then %do; (ref="&ref") %end;;
        model &dv = &cov &pred / outpm=pm_&out solution ddfm=kr2 residual;
        lsmeans &pred / diff cl;
        %if %length(&ref) = 0 %then %do;
            estimate 'avg' &pred -1 1;   /* detected (1) minus undetected (0) */
        %end;
        ods output tests3=t3_&out lsmeans=&out diffs=d_&out solutionf=sf_&out %if %length(&ref) = 0 %then estimates=est_&out;;
    run;

    /* check normality of residuals */
    proc univariate data=pm_&out;
        var StudentResid;
        histogram StudentResid / normal;
        qqplot StudentResid / normal;
    run;

    /* check heteroscedasticity */
    proc sgplot data=pm_&out;
        scatter x=Pred y=StudentResid;
        refline 0 / axis = y;
    run;

    /* effect size */
    %mixed_effectsize(tests3 = t3_&out,
                      model  = MARGINAL,
                      resids = pm_&out,
                      dv     = &dv,
                      out    = es_&out,
                      label  = %str(&label));

    %collect(out=&out, label=%str(&label), cov=&cov);
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 7: graph for binary predictor (detected vs undetected)        */
/*   follows the old Prevotella/Akkermansia (MAST) and Dialister (VAS) */
/*   graph code; CAR follows the old CAR graph layout                  */
/*   type = MAST | CAR | VAS ; yvals = y-axis values                   */
/*---------------------------------------------------------------------*/
/* Parameters                                                          */
/*   lsm=   LS-means dataset from %long_bin (= its out=)               */
/*   pred=  binary predictor (one line per detection group)            */
/*   name=  image name (EMF, written to &gpath)                        */
/*   type=, yvals= as in %graph_long                                   */
/* Plots LS mean +/- 1 SE per timepoint and detection group.           */
%macro graph_bin(lsm=, pred=, name=, type=, yvals=);
    data _gb;
        set &lsm;
        %if &type = MAST %then %do;
            if Snum = 1 then Snum11 = -20;
            if Snum = 2 then Snum11 = 0;
            if Snum = 3 then Snum11 = 5;
            if Snum = 4 then Snum11 = 15;
            if Snum = 5 then Snum11 = 25;
            if Snum = 6 then Snum11 = 35;
            if Snum = 7 then Snum11 = 45;
            if Snum = 8 then Snum11 = 55;
        %end;
        std1 = Estimate - stderr;
        std2 = Estimate + stderr;
        format &pred detfmt.;
    run;

    proc sort data=_gb;
        by &pred Snum;
    run;

    title;
    ods listing gpath="&gpath" image_DPI=500;

    %if &type = MAST %then %do;
        ods graphics / imagename="&name" imagefmt=emf noborder height=6.5cm width=5cm;
        goptions device=emfdual;

        proc sgplot data=_gb noborder nowall noopaque noautolegend pad=(bottom=15);
        styleattrs 	datacontrastcolors = (liggr bl)
         			datacolors=(black)
         			datalinepatterns=(solid)
        			datasymbols=(TriangleDownFilled TriangleFilled);

        scatter x=snum11 y=Estimate / yerrorupper=std2 yerrorlower=std1 group=&pred markerattrs=(size=6);
        series x=snum11 y=Estimate /group=&pred markers lineattrs=(thickness=2)name="lines";

        xaxis 	valueattrs=(Color=Black Family="Arial" Size=5)
        		valuesrotate=vertical
         		max=55 min=-20 type=linear values=(-20 -10 0 5 15 25 35 45 55)
         		label= "Time (min)" labelpos=datacenter
         		labelattrs=(Color=Black Family= "Arial" Size=7 Weight=Bold);
        yaxis 	valueattrs=(Color=Black Family= "Arial" Size=5)
        label="Cortisol (ng/ml)"  labelpos=datacenter labelattrs=(Color=Black Family="Arial" Size=7 Weight=Bold) values=(&yvals) type=linear;
        keylegend "lines" / title ="" location=outside across=1 position=bottom noborder valueattrs=(Color=Black Family= "Arial" Size=5);
        run;
    %end;

    %else %if &type = CAR %then %do;
        ods graphics on / imagename="&name" imagefmt=emf noborder height=6.5cm width=5cm;
        goptions device=emfdual;

        proc sgplot data=_gb noborder nowall noopaque noautolegend;
            styleattrs
                datacontrastcolors=(liggr bl)
                datacolors=(black)
                datalinepatterns=(solid)
                datasymbols=(TriangleDownFilled TriangleFilled);

            /* Error bars only */
            scatter x=snum y=Estimate
                / yerrorupper=std2
                  yerrorlower=std1
                  group=&pred
                  markerattrs=(size=0)
                  name="errors";

            /* Lines + markers define legend */
            series x=snum y=Estimate
                / group=&pred
                  markers
                  markerattrs=(size=6)
                  lineattrs=(thickness=2)
                  name="lines";

            xaxis values=(1 to 5 by 1)
                  label="Time (min)"
                  valuesdisplay=("t+00" "t+15" "t+30" "t+45" "t+60")
                  valuesrotate=vertical
                  valueattrs=(Family="Arial" Size=5 Color=Black)
                  labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);

            yaxis label="Cortisol (ng/ml)"
                  values=(&yvals)
                  valueattrs=(Family="Arial" Size=5 Color=Black)
                  labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);

            keylegend "lines" /
                title=""
                noborder
                location=outside
                position=bottom
                valueattrs=(Family="Arial" Size=5 Color=Black);
        run;
    %end;

    %else %do;
        ods graphics on / imagename="&name" outputfmt=emf noborder height= 6.5 cm  width= 5 cm;
        goptions device=emfdual;

        proc sgplot data=_gb noborder nowall noopaque noautolegend;
        styleattrs 	datacontrastcolors = (liggr bl)
         			datacolors=(black)
         			datalinepatterns=(solid)
        			datasymbols=(TriangleDownFilled TriangleFilled);

        /* Error bars only */
           scatter x=snum y=Estimate /  yerrorupper=std2 yerrorlower=std1 group=&pred markerattrs=(size=6);

        /* Lines and markers */
           series x=snum y=Estimate /group=&pred markers lineattrs = (thickness=2) name= "lines";
        xaxis 	values=(1 to 3 by 1) valuesdisplay = ("pre-stress" "mid-stress" "post-stress")
         		valueattrs=(Color=Black Family="Arial" Size=5)
        		valuesrotate=vertical
         		label= "  " labelpos=datacenter
         		labelattrs=(Color=Black Family="Arial" Size=7 Weight=Bold);
        yaxis 	valueattrs=(Color=Black Family="Arial" Size=5)
        label="Self-reported stress" labelpos=datacenter labelattrs=(Color=Black
         	Family="Arial" Size=7 Weight=Bold) values=(&yvals) type=linear;
        keylegend "lines" / title=""  noborder location=outside position=bottom titleattrs=(family="Arial" style=italic size=7)
                     valueattrs=(family="Arial" size=7);
        run;
    %end;

    ods _all_ close;
    ods graphics off;
    ods listing gpath="%sysfunc(pathname(work))";   /* plots to temporary WORK folder, not OneDrive */
    goptions reset=all;
%mend;

/* EXAMPLE CALLS (bacteria datasets must contain the _bin variables, bc_moisture etc.) */
/*
%long_bin(data=MAST_long_bc, dv=bc_con, pred=Prevotella_qmp_bin, cov=&cov_bact, out=mast_prev_bin, label=Cortisol MAST - Prevotella detected);
%graph_bin(lsm=mast_prev_bin, pred=Prevotella_qmp_bin, name=mast_prevotella, type=MAST, yvals=0.4 to 1.4 by 0.2);

%long_bin(data=vas_stress, dv=bc_vas, pred=Dialister_qmp_bin, cov=&cov_bact, out=vas_dial_bin, label=VAS stress - Dialister detected);
%graph_bin(lsm=vas_dial_bin, pred=Dialister_qmp_bin, name=vas_dialister, type=VAS, yvals=1 to 3.5 by 0.5);

%cs_bin(data=bc_AUC_mast, dv=bc_aucg, pred=Prevotella_qmp_bin, cov=&cov_bact, out=aucg_prev_bin, label=AUCg MAST - Prevotella detected);
*/

/*=====================================================================*/
/*=====================================================================*/
/* BACTERIA MODELS - RE-SPECIFIED FOR REBUTTAL                         */
/* covariates: cohort age bmi bc_fiber bc_moisture (&cov_bact)         */
/* FDR families as in the old code:                                    */
/*   1. SCFA producers: Bacteroides, Prevotella (bin), Alistipes,      */
/*      Akkermansia (bin), Roseburia, Anaerostipes, Coprococcus,       */
/*      Faecalibacterium                                               */
/*   2. other genera (continuous + detected/undetected)                */
/* total propionate/butyrate producers: reported, not in FDR (as before) */
/*=====================================================================*/
/*=====================================================================*/

/* bacteria variables needed in the long datasets */
%let bact_keep = propionate_qmp_total butyrate_qmp_total
                 bc_Bacteroides_qmp bc_Alistipes_qmp bc_Roseburia_qmp bc_Anaerostipes_qmp
                 bc_Coprococcus_qmp bc_Faecalibacterium_qmp
                 bc_Butyricicoccus_qmp bc_Fusicatenibacter_qmp bc_Gemmiger_qmp bc_Oscillibacter_qmp
                 bc_Clostridium_IV_qmp bc_Clostridium_XVIII_qmp bc_Clostridium_XlVa_qmp bc_Clostridium_XlVb_qmp
                 bc_Parabacteroides_qmp bc_Bifidobacterium_qmp bc_Ruminococcus_qmp
                 Prevotella_qmp_bin Akkermansia_qmp_bin Dialister_qmp_bin Odoribacter_qmp_bin
                 Victivallis_qmp_bin Anaerotruncus_qmp_bin Clostridium_iii_qmp_bin Clostridium_sensu_qmp_bin
                 Eggerthella_qmp_bin Flavonifractor_qmp_bin Holdemanella_qmp_bin Streptococcus_qmp_bin
                 Lactobacillus_qmp_bin;

/* add bacteria variables to the long datasets (one-to-many merge on ppNrs) */
proc sort data=bc_std_masterfile (keep=ppNrs &bact_keep) out=_bact;
    by ppNrs;
run;

/* MACRO %add_bact                                                     */
/*   long= long outcome dataset; out= name of the new dataset.         */
/*   Sorts by ppNrs snum and merges the participant-level bacteria     */
/*   variables (_bact) onto every timepoint; keeps only rows of long=. */
%macro add_bact(long=, out=);
    proc sort data=&long out=&out;
        by ppNrs snum;
    run;
    data &out;
        merge &out (in=inlong) _bact;
        by ppNrs;
        if inlong;
    run;
%mend;

%add_bact(long=MAST_long_bc, out=MAST_long_bact);
%add_bact(long=car_long_bc,  out=car_long_bact);
%add_bact(long=vas_stress,   out=vas_bact);

/* check group sizes of the detected/undetected variables */
proc freq data=bc_std_masterfile;
    tables Prevotella_qmp_bin Akkermansia_qmp_bin Dialister_qmp_bin Odoribacter_qmp_bin
           Victivallis_qmp_bin Anaerotruncus_qmp_bin Clostridium_iii_qmp_bin Clostridium_sensu_qmp_bin
           Eggerthella_qmp_bin Flavonifractor_qmp_bin Holdemanella_qmp_bin Streptococcus_qmp_bin
           Lactobacillus_qmp_bin;
run;

/*---------------------------------------------------------------------*/
/* MACRO 8: all bacteria models for one outcome                        */
/*   kind = long (MAST, CAR, VAS) | cs (AUC, PSS, PA, NA)              */
/*---------------------------------------------------------------------*/
/* Parameters                                                          */
/*   data=, dv=  outcome dataset and transformed outcome               */
/*   tag=        prefix of the model names (out = &tag._<genus>)       */
/*   lab=        outcome label                                         */
/*   kind=       long: %long_mod / %long_bin; cs: %cs_mod / %cs_bin    */
/* All models use &cov_bact (cohort age bmi bc_fiber bc_moisture).     */
/* Runs:                                                               */
/*   - propionate and butyrate producer composites (not in a family)   */
/*   - 8 SCFA producers (6 continuous, Prevotella and Akkermansia      */
/*     detected/undetected) -> family &tag._prod                       */
/*   - 11 continuous + 11 detected/undetected other genera             */
/*     -> family &tag._oth                                             */
/* BH FDR is the correction reported for genus families (Holm is also  */
/*   computed and exported).                                           */
/*---------------------------------------------------------------------*/
%macro bact_outcome(data=, dv=, tag=, lab=, kind=long);
    %local cm bm;
    %if &kind = long %then %do; %let cm = long_mod; %let bm = long_bin; %end;
    %else %do;                  %let cm = cs_mod;   %let bm = cs_bin;   %end;

    /* TOTAL PRODUCERS (not in FDR) */
    %&cm(data=&data, dv=&dv, pred=propionate_qmp_total, cov=&cov_bact, out=&tag._ptot, label=&lab - propionate producers, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=butyrate_qmp_total,   cov=&cov_bact, out=&tag._btot, label=&lab - butyrate producers, levels=-2 0 2);

    /* SCFA PRODUCERS */
    %&cm(data=&data, dv=&dv, pred=bc_Bacteroides_qmp,      cov=&cov_bact, out=&tag._bac, label=&lab - Bacteroides, levels=-2 0 2);
    %&bm(data=&data, dv=&dv, pred=Prevotella_qmp_bin,      cov=&cov_bact, out=&tag._prev, label=&lab - Prevotella detected);
    %&cm(data=&data, dv=&dv, pred=bc_Alistipes_qmp,        cov=&cov_bact, out=&tag._ali, label=&lab - Alistipes, levels=-2 0 2);
    %&bm(data=&data, dv=&dv, pred=Akkermansia_qmp_bin,     cov=&cov_bact, out=&tag._akk, label=&lab - Akkermansia detected);
    %&cm(data=&data, dv=&dv, pred=bc_Roseburia_qmp,        cov=&cov_bact, out=&tag._ros, label=&lab - Roseburia, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Anaerostipes_qmp,     cov=&cov_bact, out=&tag._ana, label=&lab - Anaerostipes, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Coprococcus_qmp,      cov=&cov_bact, out=&tag._cop, label=&lab - Coprococcus, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Faecalibacterium_qmp, cov=&cov_bact, out=&tag._fae, label=&lab - Faecalibacterium, levels=-2 0 2);

    %fdr(name=&tag._prod, sets=t3_&tag._bac t3_&tag._prev t3_&tag._ali t3_&tag._akk
                               t3_&tag._ros t3_&tag._ana t3_&tag._cop t3_&tag._fae);

    /* OTHER GENERA - continuous */
    %&cm(data=&data, dv=&dv, pred=bc_Butyricicoccus_qmp,    cov=&cov_bact, out=&tag._buc,  label=&lab - Butyricicoccus, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Fusicatenibacter_qmp,  cov=&cov_bact, out=&tag._fus,  label=&lab - Fusicatenibacter, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Gemmiger_qmp,          cov=&cov_bact, out=&tag._gem,  label=&lab - Gemmiger, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Oscillibacter_qmp,     cov=&cov_bact, out=&tag._osc,  label=&lab - Oscillibacter, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Clostridium_IV_qmp,    cov=&cov_bact, out=&tag._c4,   label=&lab - Clostridium IV, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Clostridium_XVIII_qmp, cov=&cov_bact, out=&tag._c18,  label=&lab - Clostridium XVIII, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Clostridium_XlVa_qmp,  cov=&cov_bact, out=&tag._c14a, label=&lab - Clostridium XlVa, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Clostridium_XlVb_qmp,  cov=&cov_bact, out=&tag._c14b, label=&lab - Clostridium XlVb, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Parabacteroides_qmp,   cov=&cov_bact, out=&tag._par,  label=&lab - Parabacteroides, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Bifidobacterium_qmp,   cov=&cov_bact, out=&tag._bif,  label=&lab - Bifidobacterium, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_Ruminococcus_qmp,      cov=&cov_bact, out=&tag._rum,  label=&lab - Ruminococcus, levels=-2 0 2);

    /* OTHER GENERA - detected/undetected */
    %&bm(data=&data, dv=&dv, pred=Dialister_qmp_bin,         cov=&cov_bact, out=&tag._dia,  label=&lab - Dialister detected);
    %&bm(data=&data, dv=&dv, pred=Odoribacter_qmp_bin,       cov=&cov_bact, out=&tag._odo,  label=&lab - Odoribacter detected);
    %&bm(data=&data, dv=&dv, pred=Victivallis_qmp_bin,       cov=&cov_bact, out=&tag._vic,  label=&lab - Victivallis detected);
    %&bm(data=&data, dv=&dv, pred=Anaerotruncus_qmp_bin,     cov=&cov_bact, out=&tag._atr,  label=&lab - Anaerotruncus detected);
    %&bm(data=&data, dv=&dv, pred=Clostridium_iii_qmp_bin,   cov=&cov_bact, out=&tag._c3,   label=&lab - Clostridium III detected);
    %&bm(data=&data, dv=&dv, pred=Clostridium_sensu_qmp_bin, cov=&cov_bact, out=&tag._csen, label=&lab - Clostridium sensu stricto detected);
    %&bm(data=&data, dv=&dv, pred=Eggerthella_qmp_bin,       cov=&cov_bact, out=&tag._egg,  label=&lab - Eggerthella detected);
    %&bm(data=&data, dv=&dv, pred=Flavonifractor_qmp_bin,    cov=&cov_bact, out=&tag._fla,  label=&lab - Flavonifractor detected);
    %&bm(data=&data, dv=&dv, pred=Holdemanella_qmp_bin,      cov=&cov_bact, out=&tag._hol,  label=&lab - Holdemanella detected);
    %&bm(data=&data, dv=&dv, pred=Streptococcus_qmp_bin,     cov=&cov_bact, out=&tag._str,  label=&lab - Streptococcus detected);
    %&bm(data=&data, dv=&dv, pred=Lactobacillus_qmp_bin,     cov=&cov_bact, out=&tag._lac,  label=&lab - Lactobacillus detected);

    %fdr(name=&tag._oth, sets=t3_&tag._buc t3_&tag._fus t3_&tag._gem t3_&tag._osc t3_&tag._c4 t3_&tag._c18
                              t3_&tag._c14a t3_&tag._c14b t3_&tag._par t3_&tag._bif t3_&tag._rum
                              t3_&tag._dia t3_&tag._odo t3_&tag._vic t3_&tag._atr t3_&tag._c3 t3_&tag._csen
                              t3_&tag._egg t3_&tag._fla t3_&tag._hol t3_&tag._str t3_&tag._lac);
%mend;


/*---------------------------------------------------------------------*/
/* MAST CORTISOL - bacteria                                            */
/*---------------------------------------------------------------------*/
%bact_outcome(data=MAST_long_bact, dv=bc_con, tag=mastb, lab=Cortisol MAST, kind=long);

/* graphs (as in the old code) */
%graph_long(lsm=mastb_ptot, pred=propionate_qmp_total, name=mast_propionateprod, type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=mastb_bac,  pred=bc_Bacteroides_qmp,   name=mast_bacteroides,    type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=mastb_ali,  pred=bc_Alistipes_qmp,     name=mast_alistipes,      type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_bin(lsm=mastb_prev,  pred=Prevotella_qmp_bin,   name=mast_prevotella,     type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_bin(lsm=mastb_akk,   pred=Akkermansia_qmp_bin,  name=mast_akkermansia,    type=MAST, yvals=0.4 to 1.4 by 0.2);

/*---------------------------------------------------------------------*/
/* CAR CORTISOL - bacteria                                             */
/*---------------------------------------------------------------------*/
%bact_outcome(data=car_long_bact, dv=bc_con, tag=carb, lab=Cortisol CAR, kind=long);

/*---------------------------------------------------------------------*/
/* VAS STRESS - bacteria                                               */
/*---------------------------------------------------------------------*/
%bact_outcome(data=vas_bact, dv=bc_vas, tag=vasb, lab=VAS stress, kind=long);

/* graph (as in the old code) */
%graph_bin(lsm=vasb_dia, pred=Dialister_qmp_bin, name=vas_dialister, type=VAS, yvals=1 to 3.5 by 0.5);

/*---------------------------------------------------------------------*/
/* CROSS-SECTIONAL OUTCOMES - bacteria                                 */
/*---------------------------------------------------------------------*/
/* one call per cross-sectional outcome (7 outcomes) */
%bact_outcome(data=bc_AUC_mast,       dv=bc_aucg,     tag=aucgb,  lab=AUCg MAST, kind=cs);
%bact_outcome(data=bc_AUC_mast,       dv=bc_auci,     tag=aucib,  lab=AUCi MAST, kind=cs);
%bact_outcome(data=bc_AUC_car,        dv=bc_aucg_car, tag=aucgcb, lab=AUCg CAR,  kind=cs);
%bact_outcome(data=bc_AUC_car,        dv=bc_auci_car, tag=aucicb, lab=AUCi CAR,  kind=cs);
%bact_outcome(data=bc_questionnaires, dv=bc_pss,      tag=pssb,   lab=PSS,       kind=cs);
%bact_outcome(data=bc_questionnaires, dv=bc_pa,       tag=pab,    lab=PA,        kind=cs);
%bact_outcome(data=bc_questionnaires, dv=bc_na,       tag=nab,    lab=NA,        kind=cs);


/*=====================================================================*/
/*=====================================================================*/
/* FECAL PARAMETERS (ALPHA DIVERSITY, ENTEROTYPE) - RE-SPECIFIED       */
/* covariates: cohort age bmi bc_fiber bc_moisture (&cov_alpha)     */
/* enterotype modelled categorically, reference = 1 (as before)        */
/* FDR: observed, Shannon, inverse Simpson (as before)                 */
/*=====================================================================*/
/*=====================================================================*/

%let cov_alpha = cohort age bmi bc_fiber bc_moisture;
%let alpha_keep = bc_observed bc_shannon simpson_inv Enterotype_num;

/* add alpha-diversity variables to the long datasets */
proc sort data=bc_std_masterfile (keep=ppNrs &alpha_keep) out=_alpha;
    by ppNrs;
run;

/* MACRO %add_alpha: as %add_bact, for the alpha-diversity and         */
/*   enterotype variables (_alpha)                                     */
%macro add_alpha(long=, out=);
    proc sort data=&long out=&out;
        by ppNrs snum;
    run;
    data &out;
        merge &out (in=inlong) _alpha;
        by ppNrs;
        if inlong;
    run;
%mend;

%add_alpha(long=MAST_long_bc, out=MAST_long_alpha);
%add_alpha(long=car_long_bc,  out=car_long_alpha);
%add_alpha(long=vas_stress,   out=vas_alpha);

proc format;
  value enterotype_fmt
     1 = "Bacteroides 1"
     2 = "Bacteroides 2"
     3 = "Ruminococcus"
     4 = "Prevotella";
run;

/*---------------------------------------------------------------------*/
/* MACRO 9: all fecal-parameter models for one outcome                 */
/*---------------------------------------------------------------------*/
/* Parameters as in %bact_outcome. All models use &cov_alpha.          */
/* Runs: observed richness, Shannon, inverse Simpson (continuous,      */
/*   %long_mod / %cs_mod) and enterotype (4-level class variable via   */
/*   %long_bin / %cs_bin with ref=1, so no single estimate).           */
/* Family &tag._alpha: the 3 diversity metrics (BH FDR reported).      */
/*   Enterotype is tested by its omnibus F and is not in a family.     */
/*---------------------------------------------------------------------*/
%macro alpha_outcome(data=, dv=, tag=, lab=, kind=long);
    %local cm bm;
    %if &kind = long %then %do; %let cm = long_mod; %let bm = long_bin; %end;
    %else %do;                  %let cm = cs_mod;   %let bm = cs_bin;   %end;

    %&cm(data=&data, dv=&dv, pred=bc_observed, cov=&cov_alpha, out=&tag._obs, label=&lab - observed, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=bc_shannon,  cov=&cov_alpha, out=&tag._sha, label=&lab - Shannon, levels=-2 0 2);
    %&cm(data=&data, dv=&dv, pred=simpson_inv, cov=&cov_alpha, out=&tag._sim, label=&lab - inverse Simpson, levels=-2 0 2);
    %&bm(data=&data, dv=&dv, pred=Enterotype_num, cov=&cov_alpha, out=&tag._ent, label=&lab - enterotype, ref=1);

    %fdr(name=&tag._alpha, sets=t3_&tag._obs t3_&tag._sha t3_&tag._sim);
%mend;

/*---------------------------------------------------------------------*/
/* MACRO 10: enterotype graph (4 groups), from the old enterotype code */
/*   type = MAST | CAR | VAS                                           */
/*---------------------------------------------------------------------*/
/* Parameters                                                          */
/*   lsm=   LS-means dataset of an enterotype model (&tag._ent)        */
/*   name=  image name (EMF, written to &gpath)                        */
/*   type=, yvals= as in %graph_long                                   */
/* Plots LS mean +/- 1 SE per timepoint, one line per enterotype.      */
%macro graph_ent(lsm=, name=, type=, yvals=);
    data _ge;
        set &lsm;
        %if &type = MAST %then %do;
            if Snum = 1 then Snum11 = -20;
            if Snum = 2 then Snum11 = 0;
            if Snum = 3 then Snum11 = 5;
            if Snum = 4 then Snum11 = 15;
            if Snum = 5 then Snum11 = 25;
            if Snum = 6 then Snum11 = 35;
            if Snum = 7 then Snum11 = 45;
            if Snum = 8 then Snum11 = 55;
        %end;
        std1 = Estimate - stderr;
        std2 = Estimate + stderr;
        format Enterotype_num enterotype_fmt.;
    run;

    proc sort data=_ge;
        by Enterotype_num Snum;
    run;

    title;
    ods listing gpath="&gpath" image_DPI=500;
    ods graphics on / imagename="&name" outputfmt=emf noborder height=6.5cm width=5cm;
    goptions device=emfdual;

    proc sgplot data=_ge noborder nowall noopaque noautolegend;
    styleattrs 	datacontrastcolors = (liggr ggr daggr bl)
     			datacolors=(black)
     			datalinepatterns=(solid)
    			datasymbols=(TriangleDownFilled TriangleFilled DiamondFilled SquareFilled);

    %if &type = MAST %then %do;
        scatter x=snum11 y=Estimate / yerrorupper=std2 yerrorlower=std1 group=enterotype_num grouporder=data markerattrs=(size=6);
        series x=snum11 y=Estimate /group=enterotype_num markers lineattrs=(thickness=2)name="lines";

        xaxis 	valueattrs=(Color=Black Family="Arial" Size=5)
        		valuesrotate=vertical
         		max=55 min=-20 type=linear values=(-20 -10 0 5 15 25 35 45 55)
         		label= "Time (min)" labelpos=datacenter
         		labelattrs=(Color=Black Family= "Arial" Size=7 Weight=Bold);
        yaxis 	valueattrs=(Color=Black Family= "Arial" Size=5)
        label="Cortisol (ng/ml)"  labelpos=datacenter labelattrs=(Color=Black Family="Arial" Size=7 Weight=Bold) values=(&yvals) type=linear;
        keylegend "lines" /  title ="" location=outside position=bottom noborder valueattrs=(Color=Black Family= "Arial" Size=8);
    %end;
    %else %if &type = CAR %then %do;
        scatter x=snum y=Estimate / yerrorupper=std2 yerrorlower=std1 group=enterotype_num grouporder=data markerattrs=(size=6);
        series x=snum y=Estimate /group=enterotype_num markers lineattrs=(thickness=2)name="lines";

        xaxis values=(1 to 5 by 1)
              label="Time (mins)"
              valuesdisplay=("t+00" "t+15" "t+30" "t+45" "t+60")
              valuesrotate=vertical
              valueattrs=(Family="Arial" Size=5 Color=Black)
              labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
        yaxis label="Cortisol (ng/ml)"
              values=(&yvals)
              valueattrs=(Family="Arial" Size=5 Color=Black)
              labelattrs=(Family="Arial" Size=7 Weight=Bold Color=Black);
        keylegend "lines" /  title ="" location=outside position=bottom noborder valueattrs=(Color=Black Family= "Arial" Size=7);
    %end;
    %else %do;
        scatter x=snum y=Estimate / yerrorupper=std2 yerrorlower=std1 group=enterotype_num grouporder=data markerattrs=(size=6);
        series x=snum y=Estimate /group=enterotype_num markers lineattrs=(thickness=2)name="lines";

        xaxis 	values=(1 to 3 by 1) valuesdisplay = ("pre-stress" "mid-stress" "post-stress")
         		valueattrs=(Color=Black Family="Arial" Size=5)
        		valuesrotate=vertical
         		label= "  " labelpos=datacenter
         		labelattrs=(Color=Black Family="Arial" Size=7 Weight=Bold);
        yaxis 	valueattrs=(Color=Black Family="Arial" Size=5)
        label="Self-reported stress" labelpos=datacenter labelattrs=(Color=Black
         	Family="Arial" Size=7 Weight=Bold) values=(&yvals) type=linear;
        keylegend "lines" /  title ="" location=outside position=bottom noborder valueattrs=(Color=Black Family= "Arial" Size=7);
    %end;
    run;

    ods _all_ close;
    ods graphics off;
    ods listing gpath="%sysfunc(pathname(work))";   /* plots to temporary WORK folder, not OneDrive */
    goptions reset=all;
%mend;


/*---------------------------------------------------------------------*/
/* MAST CORTISOL - fecal parameters                                    */
/*---------------------------------------------------------------------*/
%alpha_outcome(data=MAST_long_alpha, dv=bc_con, tag=masta, lab=Cortisol MAST, kind=long);

%graph_long(lsm=masta_obs, pred=bc_observed, name=mast_observed,   type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=masta_sim, pred=simpson_inv, name=mast_simpsoninv, type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_long(lsm=masta_sha, pred=bc_shannon,  name=mast_shannon,    type=MAST, yvals=0.4 to 1.4 by 0.2);
%graph_ent(lsm=masta_ent, name=mast_enterotype, type=MAST, yvals=0.4 to 1.4 by 0.2);

/*---------------------------------------------------------------------*/
/* CAR CORTISOL - fecal parameters                                     */
/*---------------------------------------------------------------------*/
%alpha_outcome(data=car_long_alpha, dv=bc_con, tag=cara, lab=Cortisol CAR, kind=long);

%graph_long(lsm=cara_sha, pred=bc_shannon, name=car_shannon, type=CAR, yvals=1.10 to 2.50 by 0.2);
%graph_ent(lsm=cara_ent, name=car_enterotype, type=CAR, yvals=1.10 to 2.50 by 0.2);

/*---------------------------------------------------------------------*/
/* VAS STRESS - fecal parameters                                       */
/*---------------------------------------------------------------------*/
%alpha_outcome(data=vas_alpha, dv=bc_vas, tag=vasa, lab=VAS stress, kind=long);

%graph_long(lsm=vasa_sim, pred=simpson_inv, name=vas_simpsoninv, type=VAS, yvals=1 to 3 by 0.5);
%graph_long(lsm=vasa_sha, pred=bc_shannon,  name=vas_shannon,    type=VAS, yvals=1 to 3 by 0.5);
%graph_long(lsm=vasa_obs, pred=bc_observed, name=vas_observed,   type=VAS, yvals=1 to 3 by 0.5);
%graph_ent(lsm=vasa_ent, name=vas_enterotype, type=VAS, yvals=1 to 3 by 0.5);

/*---------------------------------------------------------------------*/
/* CROSS-SECTIONAL OUTCOMES - fecal parameters                         */
/*---------------------------------------------------------------------*/
/* one call per cross-sectional outcome (7 outcomes) */
%alpha_outcome(data=bc_AUC_mast,       dv=bc_aucg,     tag=aucga,  lab=AUCg MAST, kind=cs);
%alpha_outcome(data=bc_AUC_mast,       dv=bc_auci,     tag=aucia,  lab=AUCi MAST, kind=cs);
%alpha_outcome(data=bc_AUC_car,        dv=bc_aucg_car, tag=aucgca, lab=AUCg CAR,  kind=cs);
%alpha_outcome(data=bc_AUC_car,        dv=bc_auci_car, tag=aucica, lab=AUCi CAR,  kind=cs);
%alpha_outcome(data=bc_questionnaires, dv=bc_pss,      tag=pssa,   lab=PSS,       kind=cs);
%alpha_outcome(data=bc_questionnaires, dv=bc_pa,       tag=paa,    lab=PA,        kind=cs);
%alpha_outcome(data=bc_questionnaires, dv=bc_na,       tag=naa,    lab=NA,        kind=cs);


/*=====================================================================*/
/* EXPLORATORY (NOT PREREGISTERED): MICROBIAL LOAD AND STRESS OUTCOMES */
/*   Added in response to Reviewer 2.                                  */
/*   Predictor: bc_microbial_load (Box-Cox transformed cells/g, from   */
/*   data_prep), z-standardized across cohorts like the alpha-diversity*/
/*   metrics. Covariates as for the other microbiota predictors.       */
/*   Repeated outcomes: load main effect + load x time.                */
/*   FDR / Holm across all load effects of the 10 outcomes             */
/*   (family "load").                                                  */
/*=====================================================================*/
%let cov_load = cohort age bmi bc_fiber bc_moisture;

/* standardized microbial load, one row per participant */
proc sort data=bc_std_masterfile (keep=ppNrs bc_microbial_load) out=_load nodupkey;
    by ppNrs;
run;
proc stdize data=_load out=_load method=std;
    var bc_microbial_load;
run;

/* merge the standardized load onto an outcome dataset (bysnum=1 for long data) */
%macro add_load(in=, out=, bysnum=1);
    proc sort data=&in (drop=bc_microbial_load) out=&out;
        by ppNrs %if &bysnum %then snum;;
    run;
    data &out;
        merge &out (in=inlong) _load;
        by ppNrs;
        if inlong;
    run;
%mend;

/* the long outcome datasets do not contain bc_microbial_load (the wide
   AUC/questionnaire files do): allow drop= of a non-existing variable here */
options dkricond=nowarn;
%add_load(in=MAST_long_bc,      out=MAST_long_load);
%add_load(in=car_long_bc,       out=car_long_load);
%add_load(in=vas_stress,        out=vas_load);
%add_load(in=bc_AUC_mast,       out=AUC_mast_load, bysnum=0);
%add_load(in=bc_AUC_car,        out=AUC_car_load,  bysnum=0);
%add_load(in=bc_questionnaires, out=quest_load,    bysnum=0);
options dkricond=error;

/* 3 repeated (%long_mod) + 7 cross-sectional (%cs_mod) models, all    */
/* with &cov_load; then one family "load" over all 10 models           */
%long_mod(data=MAST_long_load, dv=bc_con, pred=bc_microbial_load, cov=&cov_load, out=mastl, label=Cortisol MAST - microbial load, levels=-2 0 2);
%long_mod(data=car_long_load,  dv=bc_con, pred=bc_microbial_load, cov=&cov_load, out=carl,  label=Cortisol CAR - microbial load,  levels=-2 0 2);
%long_mod(data=vas_load,       dv=bc_vas, pred=bc_microbial_load, cov=&cov_load, out=vasl,  label=VAS stress - microbial load,    levels=-2 0 2);
%cs_mod(data=AUC_mast_load, dv=bc_aucg,     pred=bc_microbial_load, cov=&cov_load, out=aucgl,  label=AUCg MAST - microbial load);
%cs_mod(data=AUC_mast_load, dv=bc_auci,     pred=bc_microbial_load, cov=&cov_load, out=aucil,  label=AUCi MAST - microbial load);
%cs_mod(data=AUC_car_load,  dv=bc_aucg_car, pred=bc_microbial_load, cov=&cov_load, out=aucgcl, label=AUCg CAR - microbial load);
%cs_mod(data=AUC_car_load,  dv=bc_auci_car, pred=bc_microbial_load, cov=&cov_load, out=aucicl, label=AUCi CAR - microbial load);
%cs_mod(data=quest_load,    dv=bc_pss,      pred=bc_microbial_load, cov=&cov_load, out=pssl,   label=PSS - microbial load);
%cs_mod(data=quest_load,    dv=bc_pa,       pred=bc_microbial_load, cov=&cov_load, out=pal,    label=PA - microbial load);
%cs_mod(data=quest_load,    dv=bc_na,       pred=bc_microbial_load, cov=&cov_load, out=nal,    label=NA - microbial load);

%fdr(name=load, sets=t3_mastl t3_carl t3_vasl t3_aucgl t3_aucil t3_aucgcl t3_aucicl t3_pssl t3_pal t3_nal);


/*=====================================================================*/
/* ENTEROTYPE: ADJUSTED MEAN (LS MEAN) +/- SE PER ENTEROTYPE           */
/*   Same models as the enterotype models above (covariates, kr2,      */
/*   type=un), with lsmeans Enterotype_num added. Repeated outcomes:   */
/*   LS mean averaged over timepoints. Covariates at their means,      */
/*   cohorts weighted equally (SAS default). Means are on the          */
/*   (Box-Cox) transformed outcome scale.                              */
/*   Output: enterotype_lsmeans&sfx..xlsx (descriptive, no tests)      */
/*=====================================================================*/
proc datasets lib=work nolist; delete ent_lsm_all; quit;

/* MACRO %ent_lsm                                                      */
/*   data=, dv= outcome dataset (must contain Enterotype_num) and      */
/*              transformed outcome                                    */
/*   tag=       model name written to MODEL                            */
/*   lab=       outcome label written to OUTCOME                       */
/*   kind=      long (repeated, type=un) | cs (cross-sectional)        */
/* Appends one row per enterotype to ENT_LSM_ALL: Estimate, StdErr,    */
/*   est_se text, and N = participants with complete outcome and       */
/*   covariate data in that enterotype.                                */
%macro ent_lsm(data=, dv=, tag=, lab=, kind=long);
    %if &kind = long %then %do;
        proc mixed data=&data;
            class ppNrs Snum cohort Enterotype_num (ref="1");
            model &dv = cohort age bmi bc_fiber bc_moisture Snum Enterotype_num Snum*Enterotype_num / ddfm=kr2;
            repeated Snum / subject=ppNrs type=un;
            lsmeans Enterotype_num;
            ods output lsmeans=_lsm;
        run;
    %end;
    %else %do;
        proc mixed data=&data;
            class cohort Enterotype_num (ref="1");
            model &dv = cohort age bmi bc_fiber bc_moisture Enterotype_num / ddfm=kr2;
            lsmeans Enterotype_num;
            ods output lsmeans=_lsm;
        run;
    %end;

    /* N participants with a non-missing outcome, per enterotype */
    proc sql;
        create table _n as
        select Enterotype_num, count(distinct ppNrs) as N
        from &data
        where &dv is not missing and Enterotype_num is not missing
              and cohort is not missing and age is not missing and bmi is not missing
              and bc_fiber is not missing and bc_moisture is not missing
        group by Enterotype_num;
    quit;

    proc sql;
        create table _r as
        select "&tag" as model length=20, "&lab" as outcome length=40,
               l.Enterotype_num, put(l.Enterotype_num, enterotype_fmt.) as enterotype length=20,
               n.N, l.Estimate, l.StdErr,
               catx(" ", put(l.Estimate, 8.2), unicode('\u00B1'), put(l.StdErr, 8.2)) as est_se length=30
        from _lsm as l left join _n as n
             on l.Enterotype_num = n.Enterotype_num
        order by l.Enterotype_num;
    quit;

    proc append base=ent_lsm_all data=_r force; run;
%mend;

/* one call per outcome (same datasets as the enterotype models) */
%ent_lsm(data=MAST_long_alpha,   dv=bc_con,      tag=MASTA_ENT,  lab=Cortisol MAST, kind=long);
%ent_lsm(data=car_long_alpha,    dv=bc_con,      tag=CARA_ENT,   lab=Cortisol CAR,  kind=long);
%ent_lsm(data=vas_alpha,         dv=bc_vas,      tag=VASA_ENT,   lab=VAS stress,    kind=long);
%ent_lsm(data=bc_AUC_mast,       dv=bc_aucg,     tag=AUCGA_ENT,  lab=AUCg MAST,     kind=cs);
%ent_lsm(data=bc_AUC_mast,       dv=bc_auci,     tag=AUCIA_ENT,  lab=AUCi MAST,     kind=cs);
%ent_lsm(data=bc_AUC_car,        dv=bc_aucg_car, tag=AUCGCA_ENT, lab=AUCg CAR,      kind=cs);
%ent_lsm(data=bc_AUC_car,        dv=bc_auci_car, tag=AUCICA_ENT, lab=AUCi CAR,      kind=cs);
%ent_lsm(data=bc_questionnaires, dv=bc_pss,      tag=PSSA_ENT,   lab=PSS,           kind=cs);
%ent_lsm(data=bc_questionnaires, dv=bc_pa,       tag=PAA_ENT,    lab=PA,            kind=cs);
%ent_lsm(data=bc_questionnaires, dv=bc_na,       tag=NAA_ENT,    lab=NA,            kind=cs);

proc export data=ent_lsm_all
    outfile="&ddir\enterotype_lsmeans&sfx..xlsx"
    dbms=xlsx replace;
    sheet="lsmeans";
run;


/*=====================================================================*/
/* EXPORT ALL MODEL RESULTS (for the supplementary tables)             */
/*   one row per effect per model (results_all / results_cc.xlsx);     */
/*   pFDR / pHolm from the correction families (%fdr)                  */
/*=====================================================================*/
/* join adjusted p-values onto every model effect (model + Effect);    */
/* effects outside any family (time, cohort, covariates, totals, fiber, */
/* producer composites, enterotype) keep family, p_fdr, p_holm missing */
proc sql;
    create table results_final as
    select r.*, f.family, f.fdr_p as p_fdr, f.stpbon_p as p_holm
    from results_all as r
         left join fdr_all as f
         on upcase(r.model) = upcase(f.model) and r.Effect = f.Effect
    order by r.mseq, r.order;
quit;

proc export data=results_final
    outfile="&ddir\&resfile..xlsx"
    dbms=xlsx replace;
    sheet="results";
run;
