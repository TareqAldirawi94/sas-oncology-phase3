/*--------------------------------------------------------------------
  06_export_results.sas
  Saves the figures (PNG) and summary tables (CSV) used in the README
  to sas-oncology-phase3/results.
  Run 00_setup.sas first. Programs 01-05 must have been run at least
  once, because this program uses the data sets they saved.
--------------------------------------------------------------------*/
%let out = &proj/results;
libname _res "&out";      /* creates the results folder (DLCREATEDIR) */
libname _res clear;

proc format;
  value armf  0 = "Control" 1 = "Experimental";
  value stopf 0 = "Continued to final" 1 = "Stopped at interim";
run;

ods listing gpath="&out" style=htmlblue;
ods graphics on / reset width=7in height=5in imagefmt=png;

/* Figure 1: OS Kaplan-Meier curves at the interim */
ods graphics / reset=index imagename="fig1_km_os";
title "Overall survival at the interim analysis (224 deaths)";
proc lifetest data=onc.interim plots=survival(atrisk=0 to 30 by 6) notable;
  time os_time*os_event(0);
  strata arm / test=logrank;
  format arm armf.;
run;

/* Figure 2: PFS Kaplan-Meier curves at the interim */
ods graphics / reset=index imagename="fig2_km_pfs";
title "Progression-free survival at the interim analysis";
proc lifetest data=onc.interim plots=survival(atrisk=0 to 30 by 6) notable;
  time pfs_time*pfs_event(0);
  strata arm / test=logrank;
  format arm armf.;
run;

/* Figure 3: observed test statistic against the O'Brien-Fleming boundary */
ods exclude all;
proc phreg data=onc.interim;
  model os_time*os_event(0) = ctrl / ties=efron;
  ods output ParameterEstimates=_est;
run;
ods exclude none;

data _est;
  set _est;
  where upcase(Parameter) = 'CTRL';
  _Scale_ = 'MLE';
  _Stage_ = 1;
  keep _Scale_ _Stage_ Parameter Estimate StdErr;
run;

ods graphics / reset=index imagename="fig3_seqtest";
title "Interim test statistic and O'Brien-Fleming boundary";
proc seqtest boundary=onc.bnd_obf
             parms(testvar=ctrl)=_est
             infoadj=prop
             order=stagewise;
run;

/* Figure 4: reported HR in 1,000 simulated trials (true HR 0.70) */
ods graphics / reset=index imagename="fig4_reported_hr";
title "Reported hazard ratio in 1,000 simulated trials (true HR 0.70)";
proc sgplot data=onc.oc_results;
  where scenario =: "Alternative";
  vbox hr_report / category=stop1;
  refline 0.70 / axis=y label="True HR 0.70" lineattrs=(pattern=dash);
  format stop1 stopf.;
  xaxis label=" ";
  yaxis label="Reported hazard ratio";
run;
title;

/* Table 1: design boundaries */
proc export data=onc.bnd_obf outfile="&out/design_boundaries.csv"
            dbms=csv replace;
run;

/* Table 2: operating characteristics by scenario */
proc means data=onc.oc_results noprint nway;
  class scenario;
  var reject stop1 deaths months;
  output out=_ocsum(drop=_type_ _freq_)
         mean= stderr(reject stop1)=se_reject se_stop1;
run;

proc export data=_ocsum outfile="&out/operating_characteristics.csv"
            dbms=csv replace;
run;

/* Table 3: interim hazard ratios for OS and PFS */
ods exclude all;
proc phreg data=onc.interim;
  model os_time*os_event(0) = arm / ties=efron risklimits;
  ods output ParameterEstimates=_hr_os;
run;
proc phreg data=onc.interim;
  model pfs_time*pfs_event(0) = arm / ties=efron risklimits;
  ods output ParameterEstimates=_hr_pfs;
run;
ods exclude none;

data _hr;
  length endpoint $ 3;
  set _hr_os(in=a) _hr_pfs;
  endpoint = ifc(a, 'OS', 'PFS');
  keep endpoint Estimate StdErr ProbChiSq HazardRatio HRLowerCL HRUpperCL;
run;

proc export data=_hr outfile="&out/interim_hazard_ratios.csv"
            dbms=csv replace;
run;

ods listing close;
%put NOTE: Figures and tables saved to &out..;
