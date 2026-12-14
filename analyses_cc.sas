/*=====================================================================*/
/* MOODBUGS WP3.1 - COMPLETE-CASE (SENSITIVITY) ANALYSES               */
/* PROJECT:                                                            */
/* Inter-Individual Differences in Multi-Modal Stress Responses are    */
/* associated with Short-Chain Fatty Acids and Gut Microbial Genera in */
/* Healthy Men                                                         */
/*                                                                     */
/*   Author: Annalena Fuchs. Revised for the Translational Psychiatry  */
/*   resubmission (manuscript 2026TP002569), November 2026.            */
/*                                                                     */
/*   Runs analyses.sas in MODE = cc:                                   */
/*   - input:  *_cc.xlsx from data_prep_cc.sas (non-imputed data)      */
/*   - output: results_cc.xlsx, corr_*_cc.xlsx,                        */
/*             enterotype_lsmeans_cc.xlsx, figures in                  */
/*             rebuttal\figures\cc                                     */
/*   Each model uses all participants with observed predictor and      */
/*   covariates; missing cortisol/VAS timepoints are allowed (the      */
/*   mixed models use all available repeated observations). AUCs are   */
/*   only available for participants with complete cortisol sampling.  */
/*   Run in a fresh SAS session (MODE stays set within a session).     */
/*=====================================================================*/

%let mode = cc;
/* codedir = folder that holds analyses.sas (this repository); edit  */
/* for your machine. root is set in analyses.sas itself.            */
%let codedir = %str(C:\path\to\proj_moodbugs_wp3_1);
%include "&codedir\analyses.sas";
