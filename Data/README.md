# Data provenance

The observation workbooks contain public COVID-19 series compiled by
[Coronaboard](https://coronaboard.kr/en/) from its documented upstream providers.
Those include Korean public-health reporting, WHO, Worldometer, NHK and Japan's
Ministry of Health, Labour and Welfare. Follow the portal's reference links.
Source documentation was consulted on 16 October 2026. The original download date was not recorded. Observation dates describe the
included snapshots, not their retrieval date. No new third-party data license
is assigned by this package; applicable terms remain with the providers.

## Contents

- `Case_Data/` holds the three original observation workbooks.
- `Protocols/` defines the country windows and synthetic study.
- `Frozen_Inputs/Expanded/` holds 21 matched inputs. Nine cover full waves, nine
  cover the first 70% of each wave and three end at the selected peaks.
  These files provide common initial conditions and covariance estimates.
- `Sensitivity/` holds the PRCC design and inputs. See its README for details.
- `Japan/Results/` holds ten numerical fields extracted from the November 4
  Japanese full-wave run for `Methods/review_japan_initializer.m` only.
  It permits an optional check of the two wave 3 starting vectors.
  The main workflow constructs the policy inputs from its own full-wave fits.
  This compact file is insufficient for a policy run by itself.
