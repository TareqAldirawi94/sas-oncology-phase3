/*--------------------------------------------------------------------
  00_setup.sas
  Simulated Phase III oncology trial: event-driven design with one
  interim analysis (O'Brien-Fleming), OS primary and PFS secondary.
  Run this first in every SAS OnDemand session.
--------------------------------------------------------------------*/

/* Project folder in your SAS OnDemand home directory */
%let proj = ~/sas-oncology-phase3;

options nodate nonumber validvarname=v7 dlcreatedir;
libname onc "&proj/data";

/* Design constants */
%let n_total   = 480;      /* patients, randomized 1:1                 */
%let accrual   = 24;       /* months of uniform accrual                */
%let med_os0   = 12;       /* control median overall survival, months  */
%let hr_os     = 0.70;     /* OS hazard ratio, experimental vs control */
%let med_prog0 = 6;        /* control median time to progression       */
%let hr_prog   = 0.65;     /* progression hazard ratio                 */
%let drop_yr   = 0.05;     /* annual dropout probability               */
%let d_interim = 224;      /* deaths at the interim (2/3 information)  */
%let d_final   = 336;      /* deaths at the final analysis             */
%let seed      = 20270101;
