/* =====================================================================
   Frailty and the mortality burden of cumulative heat exposure in older
   adults: a nationwide cohort study
   Analysis code (SAS 9.4)

   Individual-level National Health Insurance Service (NHIS, Republic of
   Korea) data are not shareable; analyses were run in a closed-access
   environment. Dataset/variable names are generic; adapt to your source.

   Inputs
     claims       principal diagnoses of inpatient/outpatient claims
                  (id, date, dx_principal)
     hfrs_wt      the 109 HFRS ICD-10 codes and weights (icd3, weight)
     personyears  one row per person-year with:
                    id, start_age, end_age (attained-age interval = time scale),
                    year, all_death, py,
                    hw   (2-yr cumulative heatwave days, >=97.5th warm-season
                          percentile, lag of years t-1,t-2; primary exposure),
                    hw1 hw3 (1- and 3-year cumulative versions),
                    sex income urbanicity deprivation humidity temp pm25,
                    smoking alcohol physical_activity, province district
   ===================================================================== */

/* ---- covariate sets (hierarchical models) ---- */
%let clv  = sex income urbanicity;
%let clv3 = sex income urbanicity smoking alcohol physical_activity;
%let cov1 = sex year humidity;                           /* Model 1 */
%let cov2 = &cov1 income urbanicity deprivation;         /* Model 2 (primary) */
%let cov3 = &cov2 smoking alcohol physical_activity;     /* Model 3 */

/* =====================================================================
   0. Hospital Frailty Risk Score at baseline (2007-2010)
      Principal diagnosis of each claim -> 3-character ICD-10 -> summed
      weights from the 109-code table. Categories: <5, 5-15, >15.
   ===================================================================== */
data diag;
  set claims;
  y = input(substr(date,1,4),4.);
  icd3 = upcase(substr(compress(dx_principal,'. '),1,3));
  if 2007 <= y <= 2010;
  keep id icd3;
run;
proc sort data=diag nodupkey; by id icd3; run;

proc sql;
  create table hfrs_base as
  select a.id, sum(b.weight) as hfrs
  from diag a inner join hfrs_wt b on a.icd3=b.icd3
  group by a.id;
quit;

data hfrs_base;
  set hfrs_base;
  length hfrs_cat $14 hfrs_bin $10;
  if      hfrs < 5      then hfrs_cat="Non-frail";
  else if hfrs <= 15    then hfrs_cat="Mild frailty";
  else                       hfrs_cat="Severe frailty";
  if      hfrs < 5      then hfrs_bin="Non-frail"; else hfrs_bin="Frail";
run;

/* =====================================================================
   1. Analytic cohort: aged >=65 and enrolled at entry (2011); person-time
      after the year of death removed; one row per person-year.
   ===================================================================== */
proc sql;
  create table cohort0 as
  select a.*,
         coalesce(b.hfrs,0)               as hfrs,
         coalesce(b.hfrs_cat,"Non-frail") as hfrs_cat length=14,
         coalesce(b.hfrs_bin,"Non-frail") as hfrs_bin length=10
  from personyears a left join hfrs_base b on a.id=b.id
  where a.year >= 2011 and a.start_age >= 65;

  create table dyear as
  select id, min(case when all_death=1 then year end) as dyear
  from cohort0 group by id;
quit;

proc sql;
  create table cohort as
  select a.*, b.dyear from cohort0 a left join dyear b on a.id=b.id;
quit;
data cohort;
  set cohort;
  if not missing(dyear) and year > dyear then delete;
  death = (all_death=1);
  length age_grp $6;
  if start_age < 80 then age_grp="65-79"; else age_grp="80+";
run;

/* =====================================================================
   2. Proportional-hazards assessment (heat and frailty terms)
      Tested via interaction with log(attained age).
   ===================================================================== */
proc phreg data=cohort;
  class &clv / param=ref;
  model (start_age,end_age)*death(0) = hw hw_logt hfrs hfrs_logt &cov2 / ties=efron;
  hw_logt   = hw   * log(end_age);
  hfrs_logt = hfrs * log(end_age);
run;

/* =====================================================================
   3. Main association (per 10-day = exp(10*beta)). Models 1-3.
      The same macro is looped over hw, hw1, hw3 and the 95th/99th
      thresholds (Tables 2, S5).
   ===================================================================== */
%macro main_add(exp=, m=2, data=cohort);
  %if &m=1 %then %let cov=&cov1; %if &m=2 %then %let cov=&cov2; %if &m=3 %then %let cov=&cov3;
  %let cl=&clv; %if &m=3 %then %let cl=&clv3;
  proc phreg data=&data;
    class &cl / param=ref;
    model (start_age,end_age)*death(0) = &exp hfrs &cov / ties=efron rl;
    ods output ParameterEstimates=pe;
  run;
  data add_&exp._m&m;
    set pe; where Parameter="&exp";
    HR=exp(10*Estimate); LCL=exp(10*LowerWaldCL); UCL=exp(10*UpperWaldCL);
  run;
%mend;
%main_add(exp=hw, m=1); %main_add(exp=hw, m=2); %main_add(exp=hw, m=3);
%main_add(exp=hw1, m=2); %main_add(exp=hw3, m=2);

/* =====================================================================
   4. Effect modification by frailty (categorical). Product term;
      category-specific HR (per-10-day = HR**10) + Type 3 interaction test.
      (Table 3, Figure 2A)
   ===================================================================== */
%macro em_cat(exp=, m=2, mod=hfrs_cat, ref=Non-frail, data=cohort);
  %if &m=1 %then %let cov=&cov1; %if &m=2 %then %let cov=&cov2; %if &m=3 %then %let cov=&cov3;
  %let cl=&clv; %if &m=3 %then %let cl=&clv3;
  proc phreg data=&data;
    class &cl &mod(ref="&ref") / param=ref;
    model (start_age,end_age)*death(0) = &exp &mod &exp*&mod &cov / ties=efron rl;
    hazardratio &exp / at(&mod=ALL) cl=wald;
    ods output HazardRatios=hrt Type3=t3;
  run;
  data em_&exp._m&m;
    set hrt; HR10=HazardRatio**10; LCL10=WaldLower**10; UCL10=WaldUpper**10;
  run;
%mend;
%em_cat(exp=hw, m=1); %em_cat(exp=hw, m=2); %em_cat(exp=hw, m=3);
%em_cat(exp=hw1, m=2); %em_cat(exp=hw3, m=2);

/* =====================================================================
   5. Effect modification by frailty (continuous HFRS).
   ===================================================================== */
proc phreg data=cohort;
  class &clv / param=ref;
  model (start_age,end_age)*death(0) = hw hfrs hw*hfrs &cov2 / ties=efron rl;
run;

/* =====================================================================
   6. Subgroup analyses (Table S3): rerun the interaction within strata,
      dropping the stratifying variable from the covariates.
   ===================================================================== */
%macro subg(where=, cov=, cl=);
  proc phreg data=cohort(where=(&where));
    class &cl hfrs_cat(ref="Non-frail") / param=ref;
    model (start_age,end_age)*death(0) = hw hfrs_cat hw*hfrs_cat &cov / ties=efron rl;
    hazardratio hw / at(hfrs_cat=ALL) cl=wald;
  run;
%mend;
%subg(where=%str(sex="M"), cov=year humidity income urbanicity deprivation, cl=income urbanicity);
%subg(where=%str(sex="F"), cov=year humidity income urbanicity deprivation, cl=income urbanicity);
%subg(where=%str(age_grp="65-79"), cov=&cov2, cl=&clv);
%subg(where=%str(age_grp="80+"),   cov=&cov2, cl=&clv);
%subg(where=%str(deprivation_grp=0), cov=sex year humidity income urbanicity, cl=&clv);
%subg(where=%str(deprivation_grp=1), cov=sex year humidity income urbanicity, cl=&clv);

/* =====================================================================
   7. Sensitivity analyses (Tables S4-S6)
   ===================================================================== */
/* 7a. additional adjustment for annual mean temperature and PM2.5
       (PM2.5 restricted to available years 2008-2020) */
proc phreg data=cohort;
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  model (start_age,end_age)*death(0) = hw hfrs_cat hw*hfrs_cat &cov2 temp / ties=efron rl;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;
proc phreg data=cohort(where=(2008<=year<=2020 and not missing(pm25)));
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  model (start_age,end_age)*death(0) = hw hfrs_cat hw*hfrs_cat &cov2 pm25 / ties=efron rl;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;

/* 7b. binary frailty (Non-frail vs Frail) */
%em_cat(exp=hw, m=2, mod=hfrs_bin, ref=Non-frail);

/* 7c. tertiles of the baseline score (person-level cut points) */
proc sort data=cohort out=one nodupkey; by id; run;
proc rank data=one out=one_r groups=3; var hfrs; ranks hfrs_t_n; run;
proc sql;
  create table cohort_t as
  select a.*, b.hfrs_t_n from cohort a
  left join one_r(keep=id hfrs_t_n) b on a.id=b.id;
quit;
data cohort_t; set cohort_t; length hfrs_t $2;
  hfrs_t = cats("T", hfrs_t_n+1); run;
%em_cat(exp=hw, m=2, mod=hfrs_t, ref=T1, data=cohort_t);

/* 7d. cohort entry at age >=40 (build `cohort40` as in step 1 with
       start_age>=40), then rerun steps 3-4 with data=cohort40. */

/* 7e. 2-year HFRS ascertainment window: recompute step 0 with
       2007 <= y <= 2008, rebuild the cohort, rerun steps 3-4. */

/* 7f. time-on-study scale */
proc phreg data=cohort;
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  model py*death(0) = hw hfrs_cat hw*hfrs_cat start_age &cov2 / ties=efron rl;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;

/* 7g. baseline hazard stratified by province, then by district */
proc phreg data=cohort;
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  strata province;
  model (start_age,end_age)*death(0) = hw hfrs_cat hw*hfrs_cat &cov2 / ties=efron rl;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;
proc phreg data=cohort;
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  strata district;
  model (start_age,end_age)*death(0) = hw hfrs_cat hw*hfrs_cat &cov2 / ties=efron rl;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;

/* =====================================================================
   8. Cause-specific / competing-risk (Table S7)
      Outcome = heat-sensitive causes (ICD-10 I and J); other-cause death
      treated as a competing event. `death_hs`=1 for heat-sensitive death;
      `fg_event`=1 (heat-sensitive), 2 (other-cause), 0 (censored).
   ===================================================================== */
/* 8a. cause-specific hazards (main) */
proc phreg data=cohort;
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  model (start_age,end_age)*death_hs(0) = hw hfrs_cat hw*hfrs_cat &cov2 / ties=efron rl;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;
/* 8b. Fine-Gray subdistribution (supporting; SAS/STAT 14.1+) */
proc phreg data=cohort;
  class &clv hfrs_cat(ref="Non-frail") / param=ref;
  model (start_age,end_age)*fg_event(0) = hw hfrs_cat hw*hfrs_cat &cov2 / eventcode=1;
  hazardratio hw / at(hfrs_cat=ALL) cl=wald;
run;


