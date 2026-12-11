/*--------------------------------------------------------------------
  03_interim.sas
  Interim analysis at 224 deaths (2/3 of the information):
  (1) Kaplan-Meier and log-rank test for OS
  (2) Cox model: hazard ratio, experimental vs control
  (3) Group sequential decision for OS with PROC SEQTEST
  (4) PFS (secondary): Kaplan-Meier, log-rank, Cox
  Run 00_setup.sas first in the same session.
--------------------------------------------------------------------*/
ods graphics on;

proc format;
  value armf 0 = "Control" 1 = "Experimental";
run;

/* (1) Kaplan-Meier and log-rank test for OS */
title "Interim analysis: overall survival (Kaplan-Meier, log-rank)";
proc lifetest data=onc.interim plots=survival(atrisk=0 to 30 by 6)
              timelist=6 12 18 24;
  time os_time*os_event(0);
  strata arm / test=logrank;
  format arm armf.;
run;

/* (2) Cox model: HR for experimental vs control with 95% CI */
title "Interim analysis: Cox model for OS (HR experimental vs control)";
proc phreg data=onc.interim;
  model os_time*os_event(0) = arm / ties=efron risklimits;
run;

/* (3) Group sequential test.
   The design parameter is the log HR of control vs experimental,
   so the model uses CTRL and benefit gives a positive estimate. */
proc phreg data=onc.interim;
  model os_time*os_event(0) = ctrl / ties=efron;
  ods output ParameterEstimates=est_interim;
run;

data est_interim;
  set est_interim;
  where upcase(Parameter) = 'CTRL';
  _Scale_ = 'MLE';
  _Stage_ = 1;
  keep _Scale_ _Stage_ Parameter Estimate StdErr;
run;

title "Interim analysis: group sequential test for OS (O'Brien-Fleming)";
proc seqtest boundary=onc.bnd_obf
             parms(testvar=ctrl)=est_interim
             infoadj=prop
             order=stagewise;
  ods output Test=onc.test_interim;
run;

/* (4) PFS, secondary endpoint */
title "Interim analysis: progression-free survival (Kaplan-Meier, log-rank)";
proc lifetest data=onc.interim plots=survival(atrisk=0 to 30 by 6)
              timelist=6 12;
  time pfs_time*pfs_event(0);
  strata arm / test=logrank;
  format arm armf.;
run;

title "Interim analysis: Cox model for PFS (HR experimental vs control)";
proc phreg data=onc.interim;
  model pfs_time*pfs_event(0) = arm / ties=efron risklimits;
run;
title;
