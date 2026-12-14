/*==================================================================*/
/* SUPPLEMENTARY TABLES FROM results_all.xlsx                       */
/* Run AFTER analyses.sas (which writes results_all.xlsx).          */
/* Output: Supplementary_tables_new.docx (Manuscript\rebuttal)      */
/*                                                                  */
/* One table per predictor domain x outcome group, layout as in the */
/* submitted supplement:                                            */
/*   predictor row, "x timepoint" row (repeated measures only),     */
/*   then indented rows for cohort (F only), age, BMI, fiber,       */
/*   fecal moisture.                                                */
/* Columns: F (df), Estimate +/- SE, p, pHolm / pFDR, partial eta2  */
/*   - Estimate for the predictor = slope averaged over timepoints  */
/*     (binary: detected minus undetected); "-" for interactions,   */
/*     cohort and enterotype (multi-df tests)                       */
/*   - pHolm for SCFA families, pFDR for genera / alpha diversity   */
/*   - partial eta2 shown for predictor effects with p < .05        */
/*==================================================================*/

ods listing gpath="%sysfunc(pathname(work))";

/*---------------------------------------------------------------------*/
/* PATHS - edit for your machine (see README, section 6)               */
/*   root = folder that holds data\ (inputs and outputs) and figures\  */
/*   Write an apostrophe in a path as %' inside %str(), for example:   */
/*   %let root = %str(C:\Users\me\Jane Doe%'s files\rebuttal);         */
/*---------------------------------------------------------------------*/
%let root = %str(C:\path\to\rebuttal);
%let resfile = results_cc.xlsx;                  /* COMPLETE-CASE results (analyses_cc.sas) */
%let docfile = Supplementary_tables_cc_SASdraft.docx;    /* output Word file (SAS draft; never the edited Supplementary_tables_cc.docx) */

proc import datafile="&root\data\&resfile" out=res dbms=xlsx replace;
    sheet="results";
    getnames=yes;
run;

/* stop here if the results could not be read (e.g. results_all.xlsx open in Excel),
   so the existing Word file is not overwritten by an empty one */
%if not %sysfunc(exist(work.res)) %then %do;
    %put ERROR: &resfile could not be read (is it open in Excel?). Word file NOT written.;
    %abort cancel;
%end;

/*------------------------------------------------------------------*/
/* 1. classify every model: domain, outcome, display names          */
/*------------------------------------------------------------------*/
data res2;
    length tag suffix $20 domain $12 outgrp $8 outcome $20 pdesc $80 pname $60
           ptype $12 rowtxt $90 Fdf $30 dftxt $20 EstSE $40 ptxt padjtxt etatxt $12;
    set res;
    if _n_ = 1 then rowseq = 0;
    tag    = upcase(scan(model, 1, '_'));
    suffix = upcase(substr(model, index(model, '_') + 1));
    pdesc  = strip(substr(label, index(label, ' - ') + 3));
    outcome = strip(substr(label, 1, index(label, ' - ') - 1));

    /* predictor domain */
    if tag in ('MAST' 'CAR' 'VAS' 'AUCG' 'AUCI' 'AUCGC' 'AUCIC' 'PSS' 'PA' 'NA') then do;
        if suffix = 'FIB' then domain = 'FIBER';
        else if suffix in ('ACE_PRE' 'BUT_PRE' 'PRO_PRE' 'TOT_PRE' 'FACE' 'FBUT' 'FPRO' 'FTOT') then domain = 'SCFA';
        else if suffix in ('ACE_FAST' 'BUT_FAST' 'PRO_FAST' 'TOT_FAST') then domain = 'FASTED';
    end;
    else if tag in ('MASTB' 'CARB' 'VASB' 'AUCGB' 'AUCIB' 'AUCGCB' 'AUCICB' 'PSSB' 'PAB' 'NAB') then do;
        if suffix in ('PTOT' 'BTOT' 'BAC' 'PREV' 'ALI' 'AKK' 'ROS' 'ANA' 'COP' 'FAE') then domain = 'PRODUCERS';
        else domain = 'MOOD';
    end;
    else if tag in ('MASTA' 'CARA' 'VASA' 'AUCGA' 'AUCIA' 'AUCGCA' 'AUCICA' 'PSSA' 'PAA' 'NAA') then do;
        if suffix = 'ENT' then domain = 'ENTEROTYPE';
        else domain = 'ALPHA';
    end;
    if domain = '' then delete;     /* extra / exploratory models are not tabulated */

    /* outcome group and display name */
    select (outcome);
        when ('Cortisol MAST') do; outgrp = 'MAST';    outcome = 'Cortisol (MAST)'; end;
        when ('AUCg MAST')     do; outgrp = 'MASTAUC'; outcome = 'MAST AUCG';       end;
        when ('AUCi MAST')     do; outgrp = 'MASTAUC'; outcome = 'MAST AUCI';       end;
        when ('Cortisol CAR')  do; outgrp = 'CAR';     outcome = 'Cortisol (CAR)';  end;
        when ('AUCg CAR')      do; outgrp = 'CARAUC';  outcome = 'CAR AUCG';        end;
        when ('AUCi CAR')      do; outgrp = 'CARAUC';  outcome = 'CAR AUCI';        end;
        when ('VAS stress')    do; outgrp = 'VAS';     outcome = 'Stressfulness (VAS)'; end;
        when ('PSS')           do; outgrp = 'Q';       outcome = 'PSS';             end;
        when ('PA')            do; outgrp = 'Q';       outcome = 'Positive affect'; end;
        when ('NA')            do; outgrp = 'Q';       outcome = 'Negative affect'; end;
        otherwise delete;
    end;

    /* predictor display name and type */
    pname = pdesc;
    if pdesc = 'fiber' then pname = 'Fiber intake';
    else if pdesc =: 'total SCFA pre'   then pname = 'Total serum SCFAs';
    else if pdesc =: 'total SCFA fasted' then pname = 'Total serum SCFAs (fasted)';
    else if pdesc =: 'fecal total SCFA' then pname = 'Total fecal SCFAs';
    else if index(pdesc, ' pre') then pname = 'Serum ' || strip(tranwrd(pdesc, ' pre', ''));
    else if index(pdesc, ' fasted') then pname = 'Serum ' || strip(tranwrd(pdesc, ' fasted', '')) || ' (fasted)';
    else if pdesc =: 'fecal ' then pname = 'Fecal ' || strip(substr(pdesc, 7));
    else if pdesc = 'propionate producers' then pname = 'Propionate-producer composite score';
    else if pdesc = 'butyrate producers'   then pname = 'Butyrate-producer composite score';
    else if index(pdesc, ' detected') then pname = strip(tranwrd(pdesc, ' detected', ''));
    else if pdesc = 'observed' then pname = 'Observed richness';
    else if pdesc = 'Shannon'  then pname = 'Shannon index';
    else if pdesc = 'enterotype' then pname = 'Enterotype';
    ptype = '';
    if domain in ('PRODUCERS' 'MOOD') then do;
        if index(pdesc, ' detected') then ptype = 'Binary';
        else if index(pdesc, 'producers') = 0 then ptype = 'Continuous';
    end;

    /* row text and row order within a model */
    select (role);
        when ('predictor')   do; rowtxt = pname;                       rk = 1; end;
        when ('interaction') do; rowtxt = strip(pname) || ' ^{unicode 00D7} timepoint'; rk = 2; end;
        when ('cohort')      do; rowtxt = '    Cohort';                rk = 3; end;
        when ('covariate')   do;
            select (upcase(Effect));
                when ('AGE')         do; rowtxt = '    Age';            rk = 4; end;
                when ('BMI')         do; rowtxt = '    BMI';            rk = 5; end;
                when ('BC_FIBER')    do; rowtxt = '    Fiber intake';   rk = 6; end;
                when ('BC_MOISTURE') do; rowtxt = '    Fecal moisture'; rk = 7; end;
                otherwise            do; rowtxt = '    ' || Effect;     rk = 8; end;
            end;
        end;
        otherwise delete;          /* timepoint main effect not tabulated */
    end;
    if role ne 'predictor' then ptype = '';   /* type only on the predictor row */

    /* formatted cells */
    Fdf   = cats(put(FValue, 8.2));
    dftxt = cats(NumDF) || ', ' || cats(put(DenDF, 8.1));   /* numerator, denominator df (Kenward-Roger) */

    if missing(Est) or role = 'interaction' then EstSE = '^{unicode 2013}';
    else do;
        if abs(Est) >= 0.1 or abs(SE) >= 0.1 then EstSE = cats(put(Est, 8.2)) || ' ^{unicode 00B1} ' || cats(put(SE, 8.2));
        else if abs(Est) >= 0.01 or abs(SE) >= 0.01 then EstSE = cats(put(Est, 8.3)) || ' ^{unicode 00B1} ' || cats(put(SE, 8.3));
        else EstSE = cats(put(Est, 8.4)) || ' ^{unicode 00B1} ' || cats(put(SE, 8.4));
    end;

    if ProbF < 0.001 then ptxt = '<0.001';
    else if ProbF < 0.05 then ptxt = cats(put(ProbF, 6.3));
    else ptxt = cats(put(ProbF, 6.2));

    /* adjusted p: Holm for SCFA families, FDR otherwise; blank outside a family */
    if domain in ('SCFA' 'FASTED') then padj = p_holm; else padj = p_fdr;
    if role in ('predictor' 'interaction') then do;
        if missing(padj) then padjtxt = 'NA';
        else if padj < 0.001 then padjtxt = '<0.001';
        else if padj < 0.05 then padjtxt = cats(put(padj, 6.3));
        else padjtxt = cats(put(padj, 6.2));
    end;
    if domain = 'FIBER' then padjtxt = '';

    if role in ('predictor' 'interaction') and ProbF < 0.05 then etatxt = cats(put(partial_eta2, 6.3));

    /* bold rows that remain significant after correction */
    sig = (role in ('predictor' 'interaction') and not missing(padj) and padj < 0.05);
run;

/* outcome order within a group */
data res2;
    set res2;
    oo = whichc(outcome, 'Cortisol (MAST)', 'MAST AUCG', 'MAST AUCI', 'Cortisol (CAR)',
                'CAR AUCG', 'CAR AUCI', 'Stressfulness (VAS)', 'PSS', 'Positive affect', 'Negative affect');
run;

proc sort data=res2;
    by domain outgrp oo mseq rk;
run;

/*------------------------------------------------------------------*/
/* 2. one Word table                                                */
/*------------------------------------------------------------------*/
%let tabno = 0;
%macro tab(domain=, outgrp=, caption=);
    %local nobs;
    proc sql noprint;
        select count(*) into :nobs trimmed from res2
        where domain = "&domain" and outgrp = "&outgrp";
    quit;
    %if &nobs = 0 %then %return;

    %let tabno = %eval(&tabno + 1);

    ods text = "^{style [font_weight=bold]Table S&tabno..} &mdl: &caption";

    proc report data=res2 (where=(domain = "&domain" and outgrp = "&outgrp")) nowd split='|'
        style(report)={rules=groups frame=hsides cellpadding=2pt font_size=8pt}
        style(header)={font_weight=bold font_size=8pt background=white just=c}
        style(column)={font_size=8pt asis=on};
        column oo outcome mseq rk sig rowtxt
               %if &domain = PRODUCERS or &domain = MOOD %then ptype;
               dftxt Fdf EstSE ptxt padjtxt etatxt;
        define oo      / order noprint;
        define outcome / order noprint;
        define mseq    / order noprint;
        define rk      / order noprint;
        define sig     / display noprint;
        define rowtxt  / display ' ' style(column)={just=l cellwidth=2.4in};
        %if &domain = PRODUCERS or &domain = MOOD %then %do;
        define ptype   / display 'Type' style(column)={just=l};
        %end;
        define dftxt   / display 'df' style(column)={just=c};
        define Fdf     / display 'F' style(column)={just=c};
        define EstSE   / display 'Estimate ^{unicode 00B1} SE' style(column)={just=c};
        define ptxt    / display 'p' style(column)={just=c};
        define padjtxt / display %if &domain = SCFA or &domain = FASTED %then 'pHolm'; %else 'pFDR'; style(column)={just=c};
        define etatxt  / display '^{unicode 03B7}p^{unicode 00B2}' style(column)={just=c};

        compute before outcome / style={just=l font_weight=bold font_size=8pt};
            line outcome $40.;
        endcomp;
        compute sig;
            if sig = 1 then call define(_row_, 'style', 'style={font_weight=bold}');
        endcomp;
    run;
%mend;

/*------------------------------------------------------------------*/
/* 3. write the document                                            */
/*------------------------------------------------------------------*/
options nodate nonumber orientation=landscape;
ods escapechar = '^';
title; footnote;
ods word file="&root\&docfile";

%let mdl = Fixed-effect estimates from linear mixed-effects models (complete-case data, Kenward-Roger df) adjusted for cohort, age and BMI;

%tab(domain=FIBER, outgrp=MAST,    caption=dietary fiber and cortisol responses to the MAST.);
%tab(domain=FIBER, outgrp=MASTAUC, caption=dietary fiber and MAST AUCG and AUCI.);
%tab(domain=FIBER, outgrp=CAR,     caption=dietary fiber and the cortisol awakening response.);
%tab(domain=FIBER, outgrp=CARAUC,  caption=dietary fiber and CAR AUCG and AUCI.);
%tab(domain=FIBER, outgrp=VAS,     caption=dietary fiber and self-reported stress responses to the MAST.);
%tab(domain=FIBER, outgrp=Q,       caption=dietary fiber and PSS and PANAS scores.);

%let mdl = Fixed-effect estimates from linear mixed-effects models (complete-case data, Kenward-Roger df) adjusted for cohort, age, BMI and fiber intake (fecal SCFAs: also fecal moisture);

%tab(domain=SCFA, outgrp=MAST,    caption=pre-stress serum and fecal SCFAs and cortisol responses to the MAST.);
%tab(domain=SCFA, outgrp=MASTAUC, caption=pre-stress serum and fecal SCFAs and MAST AUCG and AUCI.);
%tab(domain=SCFA, outgrp=CAR,     caption=pre-stress serum and fecal SCFAs and the cortisol awakening response.);
%tab(domain=SCFA, outgrp=CARAUC,  caption=pre-stress serum and fecal SCFAs and CAR AUCG and AUCI.);
%tab(domain=SCFA, outgrp=VAS,     caption=pre-stress serum and fecal SCFAs and self-reported stress responses to the MAST.);
%tab(domain=SCFA, outgrp=Q,       caption=pre-stress serum and fecal SCFAs and PSS and PANAS scores.);

%let mdl = Fixed-effect estimates from linear mixed-effects models (complete-case data, Kenward-Roger df) adjusted for cohort, age, BMI and fiber intake (cohorts B and C only);

%tab(domain=FASTED, outgrp=MAST,    caption=fasted serum SCFAs and cortisol responses to the MAST.);
%tab(domain=FASTED, outgrp=MASTAUC, caption=fasted serum SCFAs and MAST AUCG and AUCI.);
%tab(domain=FASTED, outgrp=CAR,     caption=fasted serum SCFAs and the cortisol awakening response.);
%tab(domain=FASTED, outgrp=CARAUC,  caption=fasted serum SCFAs and CAR AUCG and AUCI.);
%tab(domain=FASTED, outgrp=VAS,     caption=fasted serum SCFAs and self-reported stress responses to the MAST.);
%tab(domain=FASTED, outgrp=Q,       caption=fasted serum SCFAs and PSS and PANAS scores.);

%let mdl = Fixed-effect estimates from linear mixed-effects models (complete-case data, Kenward-Roger df) adjusted for cohort, age, BMI, fiber intake and fecal moisture;

%tab(domain=PRODUCERS, outgrp=MAST,    caption=SCFA-producing genera and cortisol responses to the MAST.);
%tab(domain=PRODUCERS, outgrp=MASTAUC, caption=SCFA-producing genera and MAST AUCG and AUCI.);
%tab(domain=PRODUCERS, outgrp=CAR,     caption=SCFA-producing genera and the cortisol awakening response.);
%tab(domain=PRODUCERS, outgrp=CARAUC,  caption=SCFA-producing genera and CAR AUCG and AUCI.);
%tab(domain=PRODUCERS, outgrp=VAS,     caption=SCFA-producing genera and self-reported stress responses to the MAST.);
%tab(domain=PRODUCERS, outgrp=Q,       caption=SCFA-producing genera and PSS and PANAS scores.);

%tab(domain=MOOD, outgrp=MAST,    caption=mood-related genera and cortisol responses to the MAST.);
%tab(domain=MOOD, outgrp=MASTAUC, caption=mood-related genera and MAST AUCG and AUCI.);
%tab(domain=MOOD, outgrp=CAR,     caption=mood-related genera and the cortisol awakening response.);
%tab(domain=MOOD, outgrp=CARAUC,  caption=mood-related genera and CAR AUCG and AUCI.);
%tab(domain=MOOD, outgrp=VAS,     caption=mood-related genera and self-reported stress responses to the MAST.);
%tab(domain=MOOD, outgrp=Q,       caption=mood-related genera and PSS and PANAS scores.);

%let mdl = Fixed-effect estimates from linear mixed-effects models (complete-case data, Kenward-Roger df) adjusted for cohort, age and BMI;

%tab(domain=ALPHA, outgrp=MAST,    caption=alpha diversity metrics and cortisol responses to the MAST.);
%tab(domain=ALPHA, outgrp=MASTAUC, caption=alpha diversity metrics and MAST AUCG and AUCI.);
%tab(domain=ALPHA, outgrp=CAR,     caption=alpha diversity metrics and the cortisol awakening response.);
%tab(domain=ALPHA, outgrp=CARAUC,  caption=alpha diversity metrics and CAR AUCG and AUCI.);
%tab(domain=ALPHA, outgrp=VAS,     caption=alpha diversity metrics and self-reported stress responses to the MAST.);
%tab(domain=ALPHA, outgrp=Q,       caption=alpha diversity metrics and PSS and PANAS scores.);

%tab(domain=ENTEROTYPE, outgrp=MAST,    caption=enterotype (reference: Bacteroides 1) and cortisol responses to the MAST.);
%tab(domain=ENTEROTYPE, outgrp=MASTAUC, caption=enterotype and MAST AUCG and AUCI.);
%tab(domain=ENTEROTYPE, outgrp=CAR,     caption=enterotype and the cortisol awakening response.);
%tab(domain=ENTEROTYPE, outgrp=CARAUC,  caption=enterotype and CAR AUCG and AUCI.);
%tab(domain=ENTEROTYPE, outgrp=VAS,     caption=enterotype and self-reported stress responses to the MAST.);
%tab(domain=ENTEROTYPE, outgrp=Q,       caption=enterotype and PSS and PANAS scores.);

ods text = "Note. Estimates for predictors are averaged over timepoints in repeated-measures models; for binary genera they are the difference detected minus undetected. Cohort and enterotype are multi-df tests (F only). pHolm: Holm correction within SCFA families (acetate, butyrate, propionate); pFDR: Benjamini-Hochberg correction within genus/diversity families; NA: not part of a correction family (composite scores and totals). Partial eta-squared is shown for predictor effects with p < .05. Rows in bold remain significant after correction.";

ods word close;
