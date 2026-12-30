# Does a psychiatric diagnosis measure one real thing, the same way twice?

**Partly. Some diagnoses repeat well and major depression does not. Nothing here shows that a diagnosis, or the general factor "p", is one thing with one cause, and the best-known argument against one cause fails too.**

Read by AI and checked twice against the sources, by no person. Every number is in [numbers.tsv](numbers.tsv) with its table or section. Every calculation is in [check.py](check.py). [What the second reading corrected](../FAILURES.md).

| Claim | What the source shows | Verdict |
|---|---|---|
| DSM diagnoses are reliable | Two clinicians, each blind to the other, saw the same patient 4 hours to 2 weeks apart. PTSD 0.67 (0.59 to 0.75), schizophrenia 0.46 (0.34 to 0.59), generalised anxiety 0.20 (0.02 to 0.36, one site) | holds, smaller than sold |
| An ordinary clinical interview finds major depression reliably | 0.28 (0.20 to 0.35), four adult sites, 0.13 to 0.42 | fails |
| A diagnosis names one thing | 1,030 symptom profiles in 3,703 depressed outpatients; 2,181 in [3,511 people with PTSD](https://pmc.ncbi.nlm.nih.gov/articles/PMC9856854) by questionnaire | not shown either way |
| Diagnoses are stable | [First-episode psychosis](https://pmc.ncbi.nlm.nih.gov/articles/PMC5049518), mean 4.5 years: 90% keep schizophrenia (85 to 95), 36% keep "not otherwise specified" (27 to 45) | holds for some |
| Diagnosis predicts course | [After a first admission for psychosis](https://pmc.ncbi.nlm.nih.gov/articles/PMC8379532) (316 people), diagnosis at six months explains 6% to 25% of ten psychiatric and social outcomes at 20 years, and less of the brain and blood-pressure ones | holds, smaller than sold |
| "p" is one underlying cause | Good fit can't show it | can't be answered this way |

## What the reliability number is

Kappa is agreement beyond chance: 0 is chance and 1 is perfect. These come from the [DSM-5 field trials](https://ajp.psychiatryonline.org/doi/10.1176/appi.ajp.2012.12070999): [2,246 patients](https://psychiatryonline.org/doi/10.1176/appi.ajp.2012.12070998), ordinary clinical interviews with a checklist, 23 diagnoses measured precisely. Five reached 0.60, nine more reached 0.40, six fell between 0.20 and 0.39, and three were lower.

**What 0.28 means.** Major depression was diagnosed in 19% to 37% of patients, depending on site. If one clinician says yes, a second says yes about half the time (44% to 54% across the interval). Chance gives 30%.

**When a diagnosis is rare, kappa misleads in two ways** (standard: Kraemer 1979, Feinstein and Cicchetti 1990).
- It can look bad for good clinicians. Take two who each catch 80% of cases and clear 95% of everyone else. Kappa is 0.59 if 30% of patients have the disorder, 0.33 at 5% and 0.10 at 1%.
- Plain agreement can look good for bad ones. At kappa 0.28 with 1% affected, the two agree on 98.6% of patients, and a first yes is confirmed 29% of the time.

Rarity doesn't excuse depression, which was common in these clinics. Major neurocognitive disorder was found in 7% and 19% of patients and still scored 0.78.

## What else fails

**The bar moved.** The DSM-III authors [called agreement good above 0.7](https://psychiatryonline.org/doi/10.1176/appi.ajp.2012.12010083). The DSM-5 planners [called 0.4 to 0.6 realistic and 0.2 to 0.4 acceptable](https://psychiatryonline.org/doi/10.1176/appi.ajp.2011.11010050). By the older bar one of the 23 passes.

**Pooled figures hide sites.** Bipolar I scored 0.73 at one site and 0.27 at the other, reported as 0.56, "good". Borderline personality disorder scored 0.75 and 0.34. Neither gap looks like chance.

**Better fit as evidence for p.** In [56 studies](https://gwern.net/doc/psychiatry/2019-greene.pdf) the bifactor model (p plus specific factors) was judged better in 95%. The same paper simulated data without that structure, and several fit measures still preferred it. In [1,000 random data sets](https://escholarship.org/content/qt5j04v50q/qt5j04v50q_noSplash_7cbc69033348afa5fb249f2fad1b129b.pdf) it fitted 27% at a middling limit, where a one-factor model fitted 0.3%.

**p in the original paper.** [The first bifactor model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4209412) gave an impossible value, so its thought disorder factor was dropped and those symptoms went into p. The link between the two remaining factors went from +0.33 to −0.47.

**p from symptoms that only push each other.** We simulated 12 symptoms in three clusters, every direct link positive, no common cause. A bifactor model passed the usual fit limits in all 200 samples and gave p a reliability of 0.76. A [US survey of 43,093](https://moffittcaspi.trinity.duke.edu/sites/moffittcaspi.trinity.duke.edu/files/Forbes%20J%20Ab%20Psych%202021.pdf) gave 0.72. One strict index, BIC, never preferred it. The 0.76 depends on our settings. The point is not ours: see the credits.

## What survives

- PTSD, autism (0.69) and major neurocognitive disorder repeat well without structured interviews. ADHD does on average (0.61), with 0.71 at one site and 0.45 at the other.
- Structured interviews do better: depression [0.64](https://agingandmentalhealthlab.uccs.edu/sites/g/files/kjihxj1911/files/inline-files/Reliability-SCID-review-1994.pdf) in 390 patients within two weeks, and 0.42 in 202 people who were not patients.
- "Reliability got worse since DSM-III" is not shown. In the DSM-III trial clinicians [chose their patients, and independence was taken on trust](https://psychiatryonline.org/doi/10.1176/appi.ajp.2012.12010083r).
- Schizophrenia, once given, usually stays. It is often missed at first: of 234 people with a [schizophrenia spectrum diagnosis at ten years](https://pmc.ncbi.nlm.nih.gov/articles/PMC3589618), about 110 did not have it at the start.
- **1,030 profiles do not refute one cause.** One cause plus noise, at the [published symptom rates](https://pmc.ncbi.nlm.nih.gov/articles/PMC4397113), gives about 1,100, with 527 held by one person each. The study found 1,030 and 501. Twelve unrelated symptoms would give about 1,440. We left out that patients had to meet criteria to enter.

## Two realities the results can't tell apart

A patient asks: is there one thing wrong with me that explains all this?

1. **Yes.** One hidden state produces the symptoms.
2. **No.** Poor sleep feeds fatigue, fatigue feeds low mood, and nothing sits underneath.

`check.py` builds one of each with nine symptoms. All 512 symptom patterns are equally likely in both, so asking once can never separate them.

They differ when one symptom is changed directly. Hold one at zero and the others stay put under a common cause. In our network they fall by 39%, a size that depends on our settings. The test is a trial that acts on one symptom and measures the rest often.

Other evidence is mixed. In [genetic data on 11 disorders](https://pmc.ncbi.nlm.nih.gov/articles/PMC9117465) a model with p fitted overall, but only 2 locations acted through p and 69 did not fit it. In [1,482 young people followed from about 13 to 20](https://pmc.ncbi.nlm.nih.gov/articles/PMC11136614) mutual links fitted better than a common cause. Neither fitted well, and most links were not positive, against the theory's own prediction.

## Who said it first

- Positive correlations without a common cause: [van der Maas and others 2006](https://pubmed.ncbi.nlm.nih.gov/17014305/), for intelligence. Applied to p: [van Bork and others 2017](https://pure.uva.nl/ws/files/22217323/0959354317737185.pdf).
- Every such model has a network twin: Epskamp and others 2017, as cited by van Bork; [Marsman and others 2018](https://www.pubmed.gov/29111774/).
- Fit bias: Greene and others 2019, linked above. The moved bar: Spitzer and others 2012, linked above.
- Profile counts: [Spiller and others 2024](https://jamanetwork.com/journals/jamapsychiatry/article-abstract/2821872) showed that checklist definitions alone make a few profiles common and most rare. We found no one-cause check of the 1,030 count in two short searches. That is not proof there is none.

## Not checked

Paywalled papers read only as abstracts are marked in `numbers.tsv`. The 1992 structured interview study was read through a 1994 review. The page text came through a tool that extracts it, so a person should look at the tables.
