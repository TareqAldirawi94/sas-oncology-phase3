/*--------------------------------------------------------------------
  02_simulate.sas
  Simulates one Phase III trial (patient level) and creates the
  interim and final analysis data sets by cutting the data at the
  calendar time of the 224th and 336th deaths.
--------------------------------------------------------------------*/

data onc.trial;
  call streaminit(&seed);
  lam_os0   = log(2) / &med_os0;          /* control death hazard       */
  lam_prog0 = log(2) / &med_prog0;        /* control progression hazard */
  lam_drop  = -log(1 - &drop_yr) / 12;    /* monthly dropout hazard     */
  do id = 1 to &n_total;
    arm     = mod(id, 2);                 /* 1 = experimental, 0 = control */
    ctrl    = 1 - arm;                    /* used in PHREG so benefit > 0  */
    entry   = &accrual * rand('uniform'); /* calendar month of enrollment  */
    t_death = rand('exponential') / (lam_os0   * (&hr_os   ** arm));
    t_prog  = rand('exponential') / (lam_prog0 * (&hr_prog ** arm));
    t_drop  = rand('exponential') / lam_drop;
    output;
  end;
  keep id arm ctrl entry t_death t_prog t_drop;
run;

/* Cut the data at the calendar time of the k-th death */
%macro cut(in=, deaths=, out=);
  data _deaths;
    set &in;
    if t_death <= t_drop then cal_death = entry + t_death;
    else cal_death = .;
    if cal_death ne .;
    keep cal_death;
  run;

  proc sort data=_deaths; by cal_death; run;

  data _null_;
    set _deaths;
    if _n_ = &deaths then call symputx('cutoff', cal_death);
  run;

  data &out;
    set &in;
    if entry < &cutoff;                       /* enrolled before the cut */
    fu        = &cutoff - entry;              /* potential follow-up     */
    os_time   = min(t_death, t_drop, fu);
    os_event  = (t_death <= min(t_drop, fu));
    pfs_time  = min(t_prog, t_death, t_drop, fu);
    pfs_event = (min(t_prog, t_death) <= min(t_drop, fu));
    cutoff    = &cutoff;
    label os_time  = "OS time (months)"   os_event  = "Death"
          pfs_time = "PFS time (months)"  pfs_event = "Progression or death";
  run;

  %put NOTE: &out cut at month %sysfunc(putn(&cutoff, 6.1)) after &deaths deaths.;
%mend cut;

%cut(in=onc.trial, deaths=&d_interim, out=onc.interim);
%cut(in=onc.trial, deaths=&d_final,   out=onc.final);

/* Check: patients, deaths and PFS events by arm at each cut */
title "Interim data cut";
proc means data=onc.interim n sum mean maxdec=1;
  class arm;
  var os_event pfs_event cutoff;
run;

title "Final data cut";
proc means data=onc.final n sum mean maxdec=1;
  class arm;
  var os_event pfs_event cutoff;
run;
title;
