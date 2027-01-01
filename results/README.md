# Aggregate results

One CSV file per part of the analysis. The [current crosswalk](../docs/crosswalk.md) links the article to the source tables. The [baseline guide](../BASELINE.md#from-the-paper-to-the-code) documents the historical file names. Shares are percentages (0-100) and differences are percentage points.

## Tables of estimates

`main_comparisons`, `routes_and_excess`, `time_since_departure`, `hub_comparisons`, `number_of_institutions`,
`narrower_comparisons`, `earlier_links`, `coauthors`, `orcid_job_histories`, `printed_addresses`, `late_papers` and
`clean_break` have one row per estimate. The columns:

| Column | Meaning |
| --- | --- |
| `id` | name of the estimate; the last part is often the sample |
| `quantity` | the same in words |
| `sample` | people used: `main`, `second`, `five_years` (see the main README), `confirmed` (everyone with a confirmed return, also to an unknown region) or as named |
| `rule` | rule for "same institution": `identifier`, `group`, `site` or `small groups` (as `group`, but groups with more than 20 institutions are not merged) |
| `n` | people in the comparison; for `C2.` in `main_comparisons` and `narrower_comparisons` and for `time.T1` the sum of the cell weights (the people are in `people_in_comparisons`) |
| `events` | people of `n` with the outcome; for comparisons of early and late returnees (`C2.`, `time.`, `address.C2.`, `address.time.`) the number of cells |
| `value` | estimate |
| `lo`, `hi` | 95% interval, wild cluster bootstrap by country of origin with 99,999 draws; `late_papers`: 9,999 draws of whole countries |
| `lo90`, `hi90` | 90% interval |
| `p` | two-sided P value of the same bootstrap |
| `unit` | `points`, `percent`, `ratio` or `institutions` |
| `systems` | countries of origin in the comparison |
| `note` | the two or more values behind a difference |
| `webb_lo`, `webb_hi`, `p_webb` | the same bootstrap with Webb's six-point weights |
| `jack_lo`, `jack_hi`, `jack_p` | jackknife over countries, t distribution |
| `loo_min`, `loo_max` | range of the estimate when one country is left out |
| `eff_systems` | effective number of countries (equal weights would give `systems`) |
| `positive_systems` | countries with a positive estimate; empty for the difference between two shares |

Empty cells: the quantity does not exist for this estimate.

In `clean_break` every `id` is repeated for several groups of the main sample, and `sample` names the group: `all`;
`no affiliation in the origin country, B to L-2`, the returnees who listed no institution of their country of origin from
the baseline year B (the second year abroad) to two years before the year L in which the return is confirmed; the same
to L-3; the same to L-2 for returns after 6 to 10 and after 2 to 5 years; and `not ...`, the rest of the main sample.
Destinations are exchanged within country, period, domain (C1: field) and group. `share.difference` is the group minus
the rest.

## Other tables

| File | Row | Columns |
| --- | --- | --- |
| `sample_steps` | step from the database to the 25 countries | people and countries of origin left after the step |
| `sample_numbers` | single number | `id`, `quantity`, `value`, `n` (number it refers to), `unit` |
| `sample_by_country` | country of origin | `movers` who left, with a known former region, `returned`, `both` regions known (main sample), routes `O`, `A`, `D` (identifier rule), `O_group` and `O_site` (route O under the other rules), `late` returnees, `hub`: had left a hub |
| `sample_by_field` | field (number of OpenAlex) | main sample and routes, identifier rule |
| `regions_by_country` | country and period (0: 1998-2004, 1: 2005-2011, 2: 2012-2019) | `J` regions with active authors, `regions_seen` former regions of returnees, `hub_regions` |
| `people_in_comparisons` | comparison and rule | cells (`strata`), people who did not go back to a former institution, all people, `weight`, countries; `T1`: people back in their former region |
| `corrected_p_values` | comparison | P value under each rule, the largest, and the largest after Holm's correction for three comparisons |
| `excess_by_country` | rule and country | returnees (`n`), how many of them returned to the region (`returned_region`), excess for the region and for the former institution |
| `hub_difference_by_country` | rule and country | returnees from hubs and from other regions, difference in route A, weight |
| `yearly_rates` | rule and year since the move | people at risk, returns, returns to a known region, routes; `rate_`: returns per 1,000 people at risk |
| `coauthors_shares` | version (`all`: everyone; `clean`: return also confirmed by papers without earlier co-authors) and route | people who left by 2009: share who published with a former local co-author within five years after the return, 95% interval |
| `unknown_regions` | quantity and assumption (`miss`: people with an unknown region may have gone anywhere; `possible`: only to regions that their records allow) | lowest and highest possible value; `known_only`: value when people with an unknown region of return count as not returned through route A (hubs) or are left out (change with time) |
| `interval_coverage` | comparison, rule and assumption about the noise | share of simulated data sets whose 95% interval contains the true value, for the bootstrap and for the normal distribution |
| `published_from_home` | group of returnees | share who had published from the institution at home while still abroad |
| `printed_address_readings` | sample, reader and group (`all`, or people who had left a `hub` or an `other` region) | returns through another institution read as same, different or not readable |
| `former_institution_in_address` | years between move and return | share of returns to a former institution whose printed address names it or its group |
| `reader_quality` | reader and measure | results on returns whose answer is known, and agreement between two readings of the same case |
| `orcid_records` | step | number of ORCID records and job entries |
| `yearly_affiliations` | year before the confirmed return (`years_before_L`; 1 is the year before L, the first of the two years that confirm the return), `timing` (`all`; `early`: return after 2-5 years; `later`: after 6-10 years) and `route` | returnees whose baseline year lies before that year (`n`); share with any affiliation record in the year; share who listed a former institution, an institution of the year of return, any institution in the country of origin |
| `affiliations_before_return` | interval (`window`: baseline year B to L-2 or to L-3), `route` (`A or D`: both together) and `timing` | returnees (`n`); share who listed such an institution at least once in the interval; share with no institution in the country of origin |
| `affiliation_records` | interval | affiliation records (person, year, institution) of the main sample in the interval; records whose institution has no country in the database, which count as outside the country of origin |
| `clean_break_counts` | group (`clean2=1`: no institution in the country of origin listed from B to L-2; `clean2=0`: the others; `clean3`: the same to L-3) | returnees, routes (identifier rule), early and later returnees, countries of origin, median years until the return |
