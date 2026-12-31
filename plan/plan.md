# Plan of the final run

Fixed on 27 December 2026, before any printed address was read. It turns file 03 of the review (27 December) into exact rules. Later changes are listed at the end with their reason; the text above that list is not edited.

**Status.** Not preregistered. All results from data already on disk had been seen when this plan was written. The printed addresses had not been seen.

## 1. Samples

A mover has a verified origin system and region, and a second qualifying year abroad (B). Return is confirmed in the second of the first two consecutive origin-system years after B (L). Time to return is L − B.

| Sample | Rule | People |
|---|---|---|
| Main | B in 1998–2014, L − B from 2 to 10, region known at both ends, origin system with at least five regions | 10,595 in 25 systems |
| Check | B in 2015–2019, L − B up to 5, otherwise the same | 2,555, none in the main sample |
| Old | L − B up to 5, all B (sample of the present text) | 8,052, SI only |

Early return is 2–5 years, late return 6–10 years.

## 2. Routes and organisation rules

The old institutions are those recorded in the last two origin-system years before leaving. The new ones are those recorded in year L.

- **O**: old and new share an institution. **A**: same region, no shared institution. **D**: another region.
- **Recorded institution** (main): shared OpenAlex institution.
- **Groups merged**: also shared when linked by any chain of parent and child links in ROR within the region.
- **Strict**: also shared when the two are at the same map point (within 1 m) or in the same group.
- **Small groups only** (SI): groups with more than 20 institutions among those used by returnees stay unmerged.

## 3. Three main comparisons

- **C1.** People who did not return to the old institution: share returning to the old region, minus the share expected when destinations are exchanged at random among people of the same origin system, entry period and field, and nobody can receive an institution that counts as their own old one. A second version also separates early and late returnees.
- **C2.** Late minus early change of that regional excess, minus the late minus early change of the excess return to the old institution. Same cells for both parts, early and late exchanged separately, weight = the smaller of the two groups of people without the old institution.
- **C3.** Share returning through route A, hub regions minus other regions of the same origin system, entry period and domain, weight = the smaller group.

Each has three versions (recorded, groups merged, strict). The P value of a comparison is the largest of its three. The three P values are corrected together (Holm). A comparison is called robust only if the corrected value is below 0.05.

## 4. Intervals

Wild cluster bootstrap by origin system: Rademacher weights, 99,999 draws, null imposed, interval by inversion, for every estimate that has an interval. Ratios and differences of ratios are handled through the scores of each system. The SI gives, for the main comparisons, Webb weights, the leave-one-system-out t interval, the range when one system is left out, and the effective number of systems. Chance expectations from random exchange use at least 20,000 sweeps after 1,000 burn-in sweeps.

## 5. Estimates without a claim of significance

1. Counts and shares by route; excess and the part due to the old institution, for all, early and late.
2. Yearly return rates by route, years 2 to 10, per 1,000 people still away.
3. Time comparison within the same entry year, within the same return year, and among all confirmed returnees, placed or not.
4. Excess return to the old institution among people back in their region, early and late (the main time test of round 15), under every organisation rule.
5. The same time comparison in ORCID employment histories.
6. Hub comparison for the old institution, ratio of hubs to other regions, and the hub gap per 100 people who left.
7. Equivalence test for the regional change, margin ±3.6 points (the fall that would match the 31% fall of the institutional excess). The margin was chosen after the result was known, and the paper must say so.

## 6. Items for the SI in the main sample

1. Connected institutions: earlier affiliations, institutions of co-authors before the return, and members of the same group. The same people are shown before and after such institutions are barred, with the part of the excess that runs through them.
2. Regional supply: the expected value recomputed with regions matched on hub status and on number and size of institutions.
3. Distance: nothing within 50 km allowed.
4. Hub gap before and after counting the institutions of the region.
5. Old co-authors, one outcome: any joint paper with an old local co-author in years 1–5 after return, people who left by 2009. The same measure 2–4 years before the return and around it. One version without people whose return is confirmed only by papers with an old co-author. C1 to C3 repeated for people who left by 2009.
6. Returnees whose region is unknown: possible ranges for C3 and for both halves of C2.
7. All main results in the check sample (not C2) and in the old sample.

## 7. Printed addresses

**Source.** Five columns of the OpenAlex works table, release of 14 October 2026: work, publication date, author, printed address, institution assigned to that address. The publisher replaced 25 of the 1,898 files on 22 December 2026, and the old versions are gone. Addresses from these 25 files are used only where paper, author and assigned institutions equal the paper's own data.

**Test.** A few files are read first and only the share of records with a printed address is looked at, by period. The work stops if fewer than half of the records in the two confirming years have one.

**Records used.** Papers of the last two origin-system years before leaving, and papers of year L. A second version adds year L − 1.

**Three outcomes for a return to another institution (A).**
1. *Same organisation*: an address of year L names an old institution or a member of its group, or an address printed before leaving names the new institution or a member of its group.
2. *Different organisation*: not 1, an address of year L names the new institution, and an address before leaving names the old one.
3. *Not readable*: everything else.

**Two readers.**
- Reader 1 is a program. It compares the address with the names, alternative names and acronyms of the institutions in the OpenAlex institutions table. It is adjusted only on addresses from other years, then frozen. Its quality is then measured on routes O and D before any case of route A is read.
- Reader 2 is an AI model. It reads the addresses of all A cases mixed with O and D controls. It does not see the person, the route, the region, hub status or identifiers. It answers like the two human coders: same organisation, related units of one organisation, separate organisations, cannot tell. "Related" counts as the same organisation.

**Corrected C3.** Only "different organisation" counts as route A. Cases that cannot be read are (a) not counted, (b) counted, (c) left out of the sample. Version (a) is the main one. C1 and C2 are repeated with (a).

**Decision.** Result 4 (hub regions) stays in the main text if the 95% interval of version (a) excludes zero with both readers. Otherwise it moves to the SI. When the two human coders have finished, their error rate for each reader enters the interval, separately for hubs and other regions.

**Second use.** Route O: share whose address in year L really names the old institution, by time to return, and the late minus early change when only these count.

## 8. Blind check by two people

60 A cases with an old region that is a hub, 60 A cases from other regions, 10 O and 10 D controls, drawn at random within these groups. Each coder gets the cases in a different random order, with the institution names, the printed addresses without names of people or e-mail addresses, and five-year periods. The key is kept in a separate file. If the interval of the corrected C3 includes zero, or the coders agree in fewer than 80% of cases, the check is extended to 150 and 150.

## 9. Not in this run

New partners outside both institutions, presence in the region after return, net gain of hubs, world-political events, prediction for a left-out system, further splits by country, field or partner type.

## 10. Later changes

1. **Columns read.** For 1,873 of the 1,898 files only two columns were read from the bucket (printed address, assigned institution). Work, year and author came from the local copy of the same files, which has the same rows in the same order. The 25 replaced files were read with all five columns. The publication year is used, not the date.
2. **Rows kept.** Addresses of all 23,537 confirmed returnees were kept, because the release may disappear in January. The 10,387 whose region is not known were not analysed.
3. **Reader 1.** The exact rule was fixed on 27 December, 21:37, before any case of route A was read. SHA-256 of the script: `a115141094423abb60e714d16c0342e63b847b52763e1142be78ecc861cd540a`. An address names an institution when at least 92% of the weight of the words of its name, or of one of its other names, stand together in the address, or when its acronym is printed in capital letters. Names made only of common words count only when all words stand together and the city is printed as well.
4. **Reader 2.** It sees only the printed addresses in the home country, at most five for each side, and no institution names from the database. People without such an address on one side were not sent and count as not readable. All cases of route A from the main and the check sample were read, mixed with up to 200 cases each of routes O and D. 210 cases were read twice, always by another agent.
5. **C1 and C2 with the addresses.** Section 7 asks for version (a). A case of route A that is read as the same organisation, or cannot be read, is treated as a return to the old organisation, and groups are barred in the exchange. A second version uses only people whose addresses can be read on both sides, whatever their route.
6. **Second version of the records.** When year L − 1 is added, its addresses can also name the new institution.
7. **Number and size of institutions.** An institution is active when it has at least 10 authors in total in the five years before the person left and authors in at least three of these years. The person's own old institutions are left out. The regression uses log(1 + number) and log(1 + size) with the weights and cells of C3.
8. **Connected institutions.** The first version counted every link made up to two years before the confirmed return. Most of these links were addresses first printed while the person was still abroad, that is, returns that had already begun. The text and the figures therefore use links made before leaving, as in rounds 12 and 13 and in the present text. Both versions are in the tables.
9. **Joint restrictions.** The present text also bars connected institutions and compares only similar regions. This comparison was repeated in the main sample.
10. **Two errors found by the independent recomputation and fixed.** (a) Map points were first known only for the institutions used by returnees, so the strict number of other institutions was too high. (b) The earlier affiliations of three people without early papers were missing.
11. **An error in reader 1, found after route A had been read.** Both readers read route A on 27 December, 22:14 to 22:17. They disagreed on 35% of the cases that both could read. I then looked at such cases. Reader 1 finds "Nagoya University" in "Meijo University, Nagoya", because the words of the name stand together. The controls could not show this: on route D the new address lies in another region. The result of reader 1 is reported as it is and is used for the decision. A corrected version (`reader_corrected.py`, SHA-256 `af7920830c843bdc48407c9d1f53ac0ff9cd8fb3165b4888de9c2ff48ccdf6c9`) was adjusted on routes O and D only and fixed at 22:21. It takes the words of the assigned institution out of the address first, and the name must stand in one part of the address. On test addresses of routes O and D it wrongly finds another institution of the same region in 0.8% of the addresses, against 4.5% before. It finds 81% of true second institutions, against 86%. It is shown next to the two readers in two versions and has no part in the decision. In the first, groups count as one organisation, as section 7 says. In the second, only the old or the new institution itself counts; this departs from section 7.
12. **Instructions for the coders.** Two lines were added on 27 December, 22:25, before anybody has coded, but after the two readers had disagreed on this point: campuses with the same university name count as related units, and universities with different names count as separate organisations. The AI model had been told the same in other words (units with one parent are related; separate organisations have no common parent). The check therefore tests how well the addresses are read under this definition, not the definition itself.
13. **Rule for the end of the blind check.** Section 7 says that the coders' error rates enter the interval, and section 8 says when the check grows. Proposed on 27 December, before anybody has coded: if the interval still includes zero after the larger check, result 4 moves to the SI.
14. **Coverage of the intervals.** The simulation was repeated for all three main comparisons and all three rules with the real number and size of the origin systems.
15. **Number of institutions, an error found on 29 December.** The table of authors by institution has one set of rows for all fields together and one set for each field. The first run added both, so every author-year counted about twice and too many institutions passed the threshold of change 7. Now only the rows for all fields are used. With the number of institutions held constant, C3 is 4.2 [0.01, 8.8], 1.7 [-2.2, 5.5] and -1.2 [-3.6, 1.2] points under the three rules, where the first run gave 4.1 [-0.03, 8.7], 1.5 [-2.5, 5.5] and -1.3 [-3.9, 1.1]. Under the recorded rule the interval now just excludes zero. The median number of other institutions is 147 for people from hubs and 34 for the others (first run: 181 and 42). The narrower comparisons of section 6, item 2, change by up to 0.6 points. C1, C2 and C3 do not use this table.
16. **Code prepared for publication, 29 December.** All scripts were written again in a shorter form with the names of the paper and run from the source files. They give the same people and the same results as the first run, except for changes 15 and 19. The two checksums in changes 3 and 11 belong to the first files of the program. The public files read the addresses of all 13,150 people in the same way.
17. **Two versions that the paper does not report.** Their code and tables are not in this repository; "both versions are in the tables" in change 8 refers to the tables of the first run. (a) Addresses of year L - 1 added (section 7 and change 6), read by the program: C3 is 5.9 points [4.1, 8.3], C1 6.0 [3.2, 9.6] and C2 8.8 [3.3, 14.8], where addresses of year L alone give 6.2, 6.7 and 8.0. (b) Links counted until two years before the return (change 8): the regional excess of people without a link is 7.8 [4.3, 12.5], 9.4 [6.4, 13.3] and 6.3 [2.7, 10.2] points under the three rules, where links made before leaving give 6.9, 8.6 and 5.0.
18. **Blind check.** The check of section 8 was not finished when this code was published on 29 December 2026. Its files are not part of the repository.
19. **C2 with the addresses, an error found on 29 December.** Change 5 counts cases that cannot be read as returns to the old organisation, and groups count as one organisation. In the change with time the first run left both out of these returns, although they were taken out of the other group. Now they count. C2 is 8.0 [2.6, 14.4] with the program, 8.2 [3.0, 13.2] with the AI model, and 8.1 [3.0, 13.9] and 8.3 [3.4, 13.9] with the two corrected versions, where the first run gave 8.3, 8.5, 8.3 and 9.1. C1 and C3 are not affected.
20. **Affiliations at home before the confirmed return, added on 31 December.** This analysis was not planned. It was added after all other results were known, to see whether the returns to a former institution come from people who kept an affiliation at home while they were abroad. For every returnee of the main sample the institutions listed from the baseline year B to L - 2 were read (L - 1 and L are the two years that confirm the return); a second version ends at L - 3. Of the 73,519 records in this interval, 641 name an institution without a country; they count as outside the country of origin. About two thirds of the returnees listed an institution of their country of origin in this interval, on every route: 66.4% on route O, 68.0% on route A and 67.8% on route D. The main quantities were then calculated separately for the 3,466 returnees without such a listing and for the 7,129 others, with destinations exchanged within country, period, domain and this status. Without a listing the former institution explains 91.7% [83.2, 99.7] of the regional excess (everyone: 89.9%), and C1 is 10.9 [7.8, 14.3] points (everyone: 12.1). Script `analysis/clean_break.py`, second count `checks/recount_clean_break.py`.
