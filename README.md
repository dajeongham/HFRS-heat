# HFRS-heat


# Frailty and the mortality burden of cumulative heat exposure in older adults

Analysis code for a nationwide cohort study of baseline frailty (Hospital
Frailty Risk Score) as a modifier of the association between multi-year
cumulative heatwave exposure and all-cause mortality, on the relative and
absolute scales (Korean NHIS 5% sample, adults aged >=65 years, 2011-2023).

## Data availability
Individual-level NHIS data cannot be shared and analyses were run in a
closed-access environment. The code is provided for transparency and cannot be
executed without approved data access.

## Files
- `analysis.sas` (SAS 9.4) - HFRS scoring, cohort construction, proportional-
  hazards check, main heat-mortality association (Models 1-3), effect
  modification by frailty (categorical and continuous), subgroup and
  sensitivity analyses (temperature/PM2.5 adjustment, binary/tertile frailty,
  entry age >=40, 2-year window, time-on-study, province/district
  stratification), cause-specific and Fine-Gray competing-risk analyses, and
  the potential-impact-fraction burden.
