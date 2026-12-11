/*--------------------------------------------------------------------
  05_operating_characteristics.sas
  Simulates many trials under the design to check:
    - power (true HR 0.70) and type I error (true HR 1.00)
    - probability of stopping at the interim
    - expected number of deaths and expected study duration
    - bias of the hazard ratio when a trial stops early
  Same design as 02_simulate.sas (480 patients, looks at 224 and 336
  deaths) and the O'Brien-Fleming boundaries saved by 01_design.sas.
  Runtime: a few minutes in SAS OnDemand. Set nsim=500 if it is slow.
  Run 00_setup.sas first in the same session.
--------------------------------------------------------------------*/
%let nsim = 1000;

/* Boundaries saved by 01_design.sas */
data _null_;
  set onc.bnd_obf;
  call symputx(cats('bound', _Stage_), Bound_UA);
run;
%put NOTE: z boundaries are &bound1 (interim) and &bound2 (final).;

%macro oc(hr=, scen=, seed=);

  /* 1. Simulate &nsim trials */
  data _sim;
    call streaminit(&seed);
    lam_os0  = log(2) / &med_os0;
    lam_drop = -log(1 - &drop_yr) / 12;
    do sim = 1 to &nsim;
      do id = 1 to &n_total;
        arm     = mod(id, 2);
        ctrl    = 1 - arm;
        entry   = &accrual * rand('uniform');
        t_death = rand('exponential') / (lam_os0 * (&hr ** arm));
        t_drop  = rand('exponential') / lam_drop;
        output;
      end;
    end;
    keep sim ctrl entry t_death t_drop;
  run;

  /* 2. Calendar times of the 224th and 336th deaths in each trial */
  data _deaths;
    set _sim;
    if t_death <= t_drop;
    cal = entry + t_death;
    keep sim cal;
  run;

  proc sort data=_deaths; by sim cal; run;

  data _cuts;
    set _deaths;
    by sim;
    retain k cut1 cut2;
    if first.sim then do;
      k = 0; cut1 = .; cut2 = .;
    end;
    k = k + 1;
    if k = &d_interim then cut1 = cal;
    if k = &d_final   then cut2 = cal;
    if last.sim then output;
    keep sim cut1 cut2;
  run;

  /* 3. Analysis data set at each look */
  data _looks;
    merge _sim _cuts;
    by sim;
    do look = 1 to 2;
      cut = ifn(look = 1, cut1, cut2);
      if entry < cut then do;
        fu       = cut - entry;
        os_time  = min(t_death, t_drop, fu);
        os_event = (t_death <= min(t_drop, fu));
        output;
      end;
    end;
    keep sim look ctrl os_time os_event;
  run;

  /* PHREG needs the data sorted by the BY variables */
  proc sort data=_looks; by sim look; run;

  /* 4. Cox model in every trial and look (benefit gives a positive estimate) */
  proc phreg data=_looks;
    by sim look;
    model os_time*os_event(0) = ctrl / ties=breslow;
    ods output ParameterEstimates=_pe;
  run;

  /* 5. Group sequential decision in each trial */
  data _oc;
    merge _pe(where=(look=1) keep=sim look Estimate StdErr
              rename=(Estimate=est1 StdErr=se1))
          _pe(where=(look=2) keep=sim look Estimate StdErr
              rename=(Estimate=est2 StdErr=se2))
          _cuts;
    by sim;
    length scenario $ 24;
    scenario  = "&scen";
    true_hr   = &hr;
    z1        = est1 / se1;
    z2        = est2 / se2;
    stop1     = (z1 >= &bound1);
    reject    = (stop1 = 1 or z2 >= &bound2);
    hr1       = exp(-est1);                 /* experimental vs control */
    hr2       = exp(-est2);
    hr_report = ifn(stop1, hr1, hr2);       /* HR reported when the trial ends */
    deaths    = ifn(stop1, &d_interim, &d_final);
    months    = ifn(stop1, cut1, cut2);
    label reject = "Rejected H0" stop1 = "Stopped at interim"
          deaths = "Deaths at end of trial" months = "Trial duration (months)"
          hr_report = "Reported HR";
    drop look;
  run;

  proc append base=oc_all data=_oc force; run;

%mend oc;

proc datasets lib=work nolist; delete oc_all; quit;

/* Quiet output while the simulations run */
options nonotes;
ods graphics off;
ods exclude all;
ods noresults;

%oc(hr=&hr_os, scen=Alternative (HR 0.70), seed=101);
%oc(hr=1,      scen=Null (HR 1.00),        seed=202);

ods results;
ods exclude none;
options notes;

data onc.oc_results; set oc_all; run;

/* Power / type I error (mean of reject), early stopping, expected deaths
   and duration. StdErr of a proportion = Monte Carlo standard error. */
title "Operating characteristics over &nsim simulated trials per scenario";
proc means data=onc.oc_results n mean stderr maxdec=3;
  class scenario;
  var reject stop1 deaths months;
run;

/* Check: every trial should have estimates at both looks (N = &nsim) */
title "Check: trials with Cox estimates at both looks";
proc means data=onc.oc_results n nmiss maxdec=0;
  class scenario;
  var est1 est2;
run;

/* Effect of stopping early on the reported hazard ratio (true HR 0.70) */
title "Reported hazard ratio under the alternative (true HR = 0.70)";
proc means data=onc.oc_results n mean median p25 p75 maxdec=3;
  where scenario =: "Alternative";
  class stop1;
  var hr_report;
run;
title;
