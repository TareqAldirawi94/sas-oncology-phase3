/*--------------------------------------------------------------------
  07_delayed_effect.sas
  What happens to the trial when the treatment effect is delayed?
  Immunotherapies often show no benefit for the first few months, so
  the proportional hazards assumption behind the design fails.

  Scenarios (OS, final analysis at 336 deaths, no interim look):
    1  PH:             HR 0.70 from time 0 (the design assumption)
    2  3-month delay:  HR 1 for 3 months, then HR 0.70
    3  6-month delay:  HR 1 for 6 months, then HR 0.70
    4  Null:           HR 1 throughout (type I error check)

  Tests compared (one-sided alpha 0.025):
    - log-rank
    - Fleming-Harrington FH(0,1) weighted log-rank, which gives more
      weight to late deaths
    - max-combo: the larger of the two standardized statistics, with
      a p-value from the bivariate normal (PROBBNRM)
    - difference in restricted mean survival time (RMST) up to 24
      months, from the Kaplan-Meier curves
  The test statistics are computed in a DATA step from the risk sets,
  and checked against PROC LIFETEST on one simulated trial.
  Also reported: average Cox hazard ratio, and RMST difference against
  its true value.

  Runtime: a few minutes in SAS OnDemand. Set nsim=500 if it is slow.
  Run 00_setup.sas first in the same session.
--------------------------------------------------------------------*/
%let nsim   = 1000;
%let tau    = 24;                         /* RMST horizon, months          */
%let delays = 0 3 6 0;                    /* months with no benefit         */
%let hrs    = &hr_os &hr_os &hr_os 1;     /* hazard ratio after the delay   */
%let zcrit  = %sysfunc(probit(0.975));    /* one-sided 2.5%                 */

proc format;
  value scenf 1 = "PH, HR 0.70"
              2 = "3-month delay, then HR 0.70"
              3 = "6-month delay, then HR 0.70"
              4 = "Null, HR 1.00";
run;

/*--------------------------------------------------------------------
  1. True RMST in each scenario (piecewise exponential survival)
--------------------------------------------------------------------*/
data truth;
  array dl[4] _temporary_ (&delays);
  array hz[4] _temporary_ (&hrs);
  lam0 = log(2) / &med_os0;
  do scen = 1 to 4;
    delay = dl[scen];
    hr    = hz[scen];
    lam1  = lam0 * hr;
    rmst0 = (1 - exp(-lam0 * &tau)) / lam0;
    rmst1 = (1 - exp(-lam0 * delay)) / lam0
          + exp(-lam0 * delay) * (1 - exp(-lam1 * (&tau - delay))) / lam1;
    true_diff = rmst1 - rmst0;
    output;
  end;
  label delay = "Delay (months)" hr = "HR after delay"
        rmst0 = "True RMST, control" rmst1 = "True RMST, experimental"
        true_diff = "True RMST difference";
  keep scen delay hr rmst0 rmst1 true_diff;
run;

title "True RMST to &tau months in each scenario";
proc print data=truth noobs label;
  format scen scenf. rmst0 rmst1 true_diff 6.2;
run;
title;

/* Quiet output while the simulations run */
options nonotes;
ods graphics off;
ods exclude all;
ods noresults;

/*--------------------------------------------------------------------
  2. Simulate &nsim trials per scenario
     Death time by inversion of the cumulative hazard: for a unit
     exponential e, death happens when the cumulative hazard reaches e.
--------------------------------------------------------------------*/
data _sim;
  call streaminit(707);
  array dl[4] _temporary_ (&delays);
  array hz[4] _temporary_ (&hrs);
  lam0     = log(2) / &med_os0;
  lam_drop = -log(1 - &drop_yr) / 12;
  do scen = 1 to 4;
    do sim = 1 to &nsim;
      do id = 1 to &n_total;
        arm   = mod(id, 2);
        entry = &accrual * rand('uniform');
        e     = rand('exponential');
        if arm = 0 or e <= lam0 * dl[scen] then t_death = e / lam0;
        else t_death = dl[scen] + (e - lam0 * dl[scen]) / (lam0 * hz[scen]);
        t_drop = rand('exponential') / lam_drop;
        output;
      end;
    end;
  end;
  keep scen sim arm entry t_death t_drop;
run;

/* Calendar time of the 336th death in each trial */
data _deaths;
  set _sim;
  if t_death <= t_drop;
  cal = entry + t_death;
  keep scen sim cal;
run;

proc sort data=_deaths; by scen sim cal; run;

data _cuts;
  set _deaths;
  by scen sim;
  if first.sim then k = 0;
  k + 1;
  if k = &d_final then output;
  keep scen sim cal;
  rename cal = cut;
run;

/* Final analysis data set (already in scen, sim order) */
data _final;
  merge _sim _cuts;
  by scen sim;
  if entry < cut;
  fu       = cut - entry;
  os_time  = min(t_death, t_drop, fu);
  os_event = (t_death <= min(t_drop, fu));
  keep scen sim arm os_time os_event;
run;

proc datasets lib=work nolist; delete _sim _deaths; quit;

/*--------------------------------------------------------------------
  3. Risk sets: one row per distinct death time with
     n, n1 = at risk (all, experimental) and d, d1 = deaths
     Counting from the longest time down gives the risk sets directly.
--------------------------------------------------------------------*/
proc sort data=_final out=_desc; by scen sim descending os_time; run;

data _risk;
  set _desc;
  by scen sim descending os_time;
  if first.sim then do;
    n = 0; n1 = 0;
  end;
  if first.os_time then do;
    d = 0; d1 = 0;
  end;
  n  + 1;
  n1 + arm;
  d  + os_event;
  d1 + os_event * arm;
  if last.os_time and d > 0 then output;
  keep scen sim os_time n n1 d d1;
run;

proc sort data=_risk; by scen sim os_time; run;

/*--------------------------------------------------------------------
  4. Test statistics in each trial
     Weighted log-rank: U = sum w (d1 - d n1/n), V = sum w^2 v, where v
     is the hypergeometric variance. Log-rank: w = 1. FH(0,1):
     w = 1 - S(t-), with S the pooled Kaplan-Meier curve. Negative
     values favor the experimental arm.
     RMST: area under each arm's Kaplan-Meier curve up to tau, with the
     usual variance sum over death times of A^2 d / (n (n - d)), where
     A is the area from that death time to tau. Writing A = R - a
     (R = RMST, a = area so far) lets the sum be built in one pass:
     var = R^2 H0 - 2 R H1 + H2.
--------------------------------------------------------------------*/
data _tests;
  set _risk;
  by scen sim;
  retain s_pool u_lr v_lr u_fh v_fh c_lrfh
         s1 s0 a1 a0 t_prev h0_1 h1_1 h2_1 h0_0 h1_0 h2_0;
  if first.sim then do;
    s_pool = 1; u_lr = 0; v_lr = 0; u_fh = 0; v_fh = 0; c_lrfh = 0;
    s1 = 1; s0 = 1; a1 = 0; a0 = 0; t_prev = 0;
    h0_1 = 0; h1_1 = 0; h2_1 = 0; h0_0 = 0; h1_0 = 0; h2_0 = 0;
  end;

  n0 = n - n1;
  d0 = d - d1;

  /* Weighted log-rank contributions at this death time */
  w   = 1 - s_pool;
  o_e = d1 - d * n1 / n;
  if n > 1 then v = d * (n1 / n) * (n0 / n) * (n - d) / (n - 1);
  else v = 0;
  u_lr   = u_lr + o_e;
  v_lr   = v_lr + v;
  u_fh   = u_fh + w * o_e;
  v_fh   = v_fh + w**2 * v;
  c_lrfh = c_lrfh + w * v;
  s_pool = s_pool * (1 - d / n);

  /* RMST pieces in each arm up to tau */
  if os_time <= &tau then do;
    a1 = a1 + s1 * (os_time - t_prev);
    a0 = a0 + s0 * (os_time - t_prev);
    t_prev = os_time;
    if d1 > 0 and n1 > d1 then do;
      h = d1 / (n1 * (n1 - d1));
      h0_1 = h0_1 + h;  h1_1 = h1_1 + a1 * h;  h2_1 = h2_1 + a1**2 * h;
    end;
    if d0 > 0 and n0 > d0 then do;
      h = d0 / (n0 * (n0 - d0));
      h0_0 = h0_0 + h;  h1_0 = h1_0 + a0 * h;  h2_0 = h2_0 + a0**2 * h;
    end;
    if n1 > 0 then s1 = s1 * (1 - d1 / n1);
    if n0 > 0 then s0 = s0 * (1 - d0 / n0);
  end;

  if last.sim then do;
    z_lr   = u_lr / sqrt(v_lr);
    z_fh   = u_fh / sqrt(v_fh);
    r_lrfh = c_lrfh / sqrt(v_lr * v_fh);      /* correlation of the two */
    m      = max(-z_lr, -z_fh);
    p_mc   = 1 - probbnrm(m, m, r_lrfh);      /* max-combo p-value      */

    rmst1     = a1 + s1 * (&tau - t_prev);
    rmst0     = a0 + s0 * (&tau - t_prev);
    se_rmst   = sqrt(rmst1**2 * h0_1 - 2 * rmst1 * h1_1 + h2_1
                   + rmst0**2 * h0_0 - 2 * rmst0 * h1_0 + h2_0);
    rmst_diff = rmst1 - rmst0;
    z_rmst    = rmst_diff / se_rmst;

    rej_lr   = (z_lr   <= -&zcrit);
    rej_fh   = (z_fh   <= -&zcrit);
    rej_mc   = (p_mc   <=  0.025);
    rej_rmst = (z_rmst >=  &zcrit);
    output;
  end;
  keep scen sim z_lr z_fh r_lrfh p_mc rmst0 rmst1 rmst_diff se_rmst
       z_rmst rej_lr rej_fh rej_mc rej_rmst;
run;

/*--------------------------------------------------------------------
  5. Cox hazard ratio in each trial (an average over follow-up when
     hazards are not proportional)
--------------------------------------------------------------------*/
proc phreg data=_final;
  by scen sim;
  model os_time*os_event(0) = arm / ties=breslow;
  ods output ParameterEstimates=_pe;
run;

ods results;
ods exclude none;
options notes;

data onc.nph_results;
  merge _tests
        _pe(keep=scen sim Estimate rename=(Estimate=log_hr))
        _cuts;
  by scen sim;
  hr = exp(log_hr);
  label rej_lr   = "Log-rank"
        rej_fh   = "Fleming-Harrington (0,1)"
        rej_mc   = "Max-combo"
        rej_rmst = "RMST difference"
        hr = "Cox HR" rmst_diff = "RMST difference" cut = "Months to 336 deaths"
        r_lrfh = "Correlation of log-rank and FH(0,1)";
run;

/*--------------------------------------------------------------------
  6. QC: the DATA step statistics against PROC LIFETEST on one trial
     (chi-square = z squared)
--------------------------------------------------------------------*/
data _qc;
  set _final;
  where scen = 2 and sim = 1;
run;

title "QC: PROC LIFETEST on trial 1 of the 3-month delay scenario";
proc lifetest data=_qc notable;
  time os_time*os_event(0);
  strata arm / test=(logrank fleming(0,1));
  ods select HomTests;
run;

data _qc2;
  set onc.nph_results;
  where scen = 2 and sim = 1;
  chisq_lr = z_lr**2;
  chisq_fh = z_fh**2;
  label chisq_lr = "Log-rank chi-square" chisq_fh = "FH(0,1) chi-square";
  keep chisq_lr chisq_fh;
run;

title "QC: the same trial from the DATA step (should match the table above)";
proc print data=_qc2 noobs label;
  format chisq_lr chisq_fh 10.4;
run;

/*--------------------------------------------------------------------
  7. Results
--------------------------------------------------------------------*/
/* Every trial should contribute every statistic (N = &nsim, no missing) */
title "Check: trials per scenario";
proc means data=onc.nph_results n nmiss maxdec=0;
  class scen;
  var z_lr z_fh p_mc z_rmst hr;
  format scen scenf.;
run;

/* Power (scenarios 1-3) and type I error (scenario 4).
   StdErr = Monte Carlo standard error of the proportion. */
title "Proportion of trials rejecting H0, one-sided alpha 0.025 (&nsim trials per scenario)";
proc means data=onc.nph_results n mean stderr maxdec=3;
  class scen;
  var rej_lr rej_fh rej_mc rej_rmst;
  format scen scenf.;
run;

/* Estimates: average Cox HR, RMST difference against the truth */
proc means data=onc.nph_results noprint nway;
  class scen;
  var hr rmst_diff cut r_lrfh;
  output out=_est(drop=_type_ _freq_)
         mean=mean_hr mean_diff mean_cut mean_corr
         median(hr)=median_hr;
run;

data _est;
  merge _est truth(keep=scen true_diff);
  by scen;
  bias = mean_diff - true_diff;
  label mean_hr = "Mean Cox HR" median_hr = "Median Cox HR"
        mean_diff = "Mean RMST difference" true_diff = "True RMST difference"
        bias = "Bias" mean_cut = "Mean months to 336 deaths"
        mean_corr = "Mean correlation, log-rank and FH(0,1)";
run;

title "Estimates by scenario (RMST to &tau months)";
proc print data=_est noobs label;
  var scen mean_hr median_hr mean_diff true_diff bias mean_cut mean_corr;
  format scen scenf. mean_hr median_hr mean_corr 6.3
         mean_diff true_diff bias 6.3 mean_cut 6.1;
run;
title;

/*--------------------------------------------------------------------
  8. Figures, saved to sas-oncology-phase3/results
--------------------------------------------------------------------*/
%let out = &proj/results;
libname _res "&out";      /* creates the results folder (DLCREATEDIR) */
libname _res clear;

ods listing gpath="&out" style=htmlblue;
ods graphics on / reset width=7in height=5in imagefmt=png;

/* Figure 5: true OS curves under each scenario */
data _curves;
  length curve $ 32;
  lam0 = log(2) / &med_os0;
  lam1 = lam0 * &hr_os;
  do t = 0 to 36 by 0.25;
    curve = "Control";                     s = exp(-lam0 * t);  output;
    curve = "Experimental, PH";            s = exp(-lam1 * t);  output;
    curve = "Experimental, 3-month delay";
    s = ifn(t <= 3, exp(-lam0 * t), exp(-lam0 * 3 - lam1 * (t - 3)));  output;
    curve = "Experimental, 6-month delay";
    s = ifn(t <= 6, exp(-lam0 * t), exp(-lam0 * 6 - lam1 * (t - 6)));  output;
  end;
  keep curve t s;
run;

ods graphics / reset=index imagename="fig5_true_os_curves";
title "True overall survival under each scenario";
proc sgplot data=_curves;
  series x=t y=s / group=curve lineattrs=(thickness=2);
  refline &tau / axis=x lineattrs=(pattern=dash) label="RMST horizon";
  xaxis label="Months since randomization" values=(0 to 36 by 6);
  yaxis label="Survival probability" values=(0 to 1 by 0.2);
  keylegend / title="" position=topright location=inside across=1;
run;

/* Figure 6: power of each test with Monte Carlo 95% intervals */
proc means data=onc.nph_results noprint nway;
  class scen;
  var rej_lr rej_fh rej_mc rej_rmst;
  output out=_pw(drop=_type_ _freq_)
         mean=p1-p4 stderr=se1-se4;
run;

data _pwlong;
  set _pw;
  length test $ 28;
  array p[4] p1-p4;
  array se[4] se1-se4;
  array lab[4] $ 28 _temporary_
    ("Log-rank" "Fleming-Harrington (0,1)" "Max-combo" "RMST difference");
  do j = 1 to 4;
    test  = lab[j];
    power = p[j];
    lcl   = max(0, power - 1.96 * se[j]);
    ucl   = min(1, power + 1.96 * se[j]);
    output;
  end;
  keep scen test power lcl ucl;
run;

ods graphics / reset=index imagename="fig6_power_by_test";
title "Power of each test when the treatment effect is delayed";
proc sgplot data=_pwlong;
  where scen <= 3;
  vbarparm category=scen response=power / group=test groupdisplay=cluster
           grouporder=data limitlower=lcl limitupper=ucl;
  refline 0.90 / axis=y lineattrs=(pattern=dash) label="Design power 90%";
  format scen scenf.;
  xaxis label=" " discreteorder=data;
  yaxis label="Power (one-sided alpha 0.025)" values=(0 to 1 by 0.1);
  keylegend / title="" position=bottom;
run;
title;

ods listing close;
%put NOTE: Figures saved to &out..;
