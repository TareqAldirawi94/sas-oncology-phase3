/*--------------------------------------------------------------------
  04_checks.sas
  Checks on the interim analysis that stopped the trial:
  (1) Proportional hazards for OS and PFS
      - log(-log) survival plot
      - Cox model with a treatment x log(time) interaction
      - cumulative martingale residual test (ASSESS PH)
  (2) Restricted mean survival time (RMST) for OS up to 18 months
      - by hand from the Kaplan-Meier curves
      - with PROC RMSTREG (difference and 95% CI)
  Run 00_setup.sas first in the same session.
--------------------------------------------------------------------*/
ods graphics on;
%let tau = 18;   /* RMST horizon in months */

/* (1a) log(-log) plot: roughly parallel curves support PH */
title "OS: log(-log) survival by arm";
proc lifetest data=onc.interim plots=(lls) notable;
  time os_time*os_event(0);
  strata arm;
run;

/* (1b) Treatment x log(time) interaction: a small p-value suggests
        the hazard ratio changes over time (non-proportional hazards) */
title "OS: test of proportional hazards (treatment x log time)";
proc phreg data=onc.interim;
  model os_time*os_event(0) = arm arm_logt / ties=efron;
  arm_logt = arm * log(os_time);
  PH_test: test arm_logt;
run;

title "PFS: test of proportional hazards (treatment x log time)";
proc phreg data=onc.interim;
  model pfs_time*pfs_event(0) = arm arm_logt / ties=efron;
  arm_logt = arm * log(pfs_time);
  PH_test: test arm_logt;
run;

/* (1c) Cumulative martingale residual test (Lin, Wei and Ying) */
title "OS: proportional hazards check with cumulative martingale residuals";
proc phreg data=onc.interim;
  model os_time*os_event(0) = arm / ties=efron;
  assess ph / resample=1000 seed=2027;
run;

/* (2a) RMST by hand: area under each Kaplan-Meier curve up to tau */
proc lifetest data=onc.interim outsurv=km_os noprint;
  time os_time*os_event(0);
  strata arm;
run;

proc sort data=km_os; by arm os_time; run;

data rmst_os;
  set km_os;
  by arm;
  retain s_prev t_prev area;
  if first.arm then do;
    s_prev = 1; t_prev = 0; area = 0;
  end;
  if survival ne . then do;
    if os_time > t_prev then do;
      t_now = min(os_time, &tau);
      if t_now > t_prev then area = area + s_prev * (t_now - t_prev);
      t_prev = t_now;
    end;
    if os_time <= &tau then s_prev = survival;
  end;
  if last.arm then do;
    if t_prev < &tau then area = area + s_prev * (&tau - t_prev);
    output;
  end;
  keep arm area;
  label area = "RMST to &tau months";
run;

title "OS: restricted mean survival time to &tau months, by arm (from Kaplan-Meier)";
proc print data=rmst_os noobs label; format area 6.2; run;

/* (2b) RMST difference with 95% CI (experimental minus control) */
title "OS: RMST difference to &tau months (PROC RMSTREG, IPCW)";
proc rmstreg data=onc.interim tau=&tau;
  class arm(ref='0');
  model os_time*os_event(0) = arm / link=linear method=ipcw;
run;
title;
