/*--------------------------------------------------------------------
  01_design.sas
  (1) Fixed-design number of deaths (Schoenfeld formula)
  (2) Two-stage group sequential design with an O'Brien-Fleming
      boundary and the interim at 2/3 of the deaths.
  The parameter is the log hazard ratio of CONTROL vs EXPERIMENTAL,
  so benefit is positive: log(1/0.70) = 0.35667.
--------------------------------------------------------------------*/

/* (1) Schoenfeld: one-sided alpha 0.025, power 0.90, 1:1 allocation */
data onc.design_fixed;
  alpha  = 0.025;
  power  = 0.90;
  hr     = &hr_os;
  z_a    = probit(1 - alpha);
  z_b    = probit(power);
  d_fixed      = 4 * (z_a + z_b)**2 / (log(hr))**2;
  d_fixed_ceil = ceil(d_fixed);
run;

title "Fixed design: required number of deaths";
proc print data=onc.design_fixed noobs;
  format d_fixed 8.1 z_a z_b 6.4;
run;

/* (2) Group sequential design, 2 looks at 2/3 and 3/3 information */
title "Group sequential design: O'Brien-Fleming, interim at 2/3 information";
proc seqdesign altref=0.35667;
  OBF: design nstages=2
              method=obf
              alt=upper
              stop=reject
              alpha=0.025
              beta=0.10
              info=cum(2 3);
  samplesize model=phreg(xvariance=0.25 xrsquare=0);
  ods output Boundary=onc.bnd_obf;
run;

title "Boundary data set saved for PROC SEQTEST";
proc print data=onc.bnd_obf noobs; run;
title;
