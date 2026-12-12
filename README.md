# Cortical Hierarchy of Stroke Recovery

Portable plotting scripts for clinical trajectories, cortical hierarchy associations,
transcriptomic enrichment, and clinical prediction in stroke rehabilitation.

These scripts organize the plotting procedures used during manuscript preparation.
They render supplied observations and analysis outputs; they do not fit the regional
mixed-effects models, generate spin permutations, run enrichment tests, or train
prediction models. Figure layout and typography are configurable in the source.
The historical workstation-specific scripts and image-label editing utilities are
not required. Exact manuscript reproduction requires the corresponding final
analysis tables and plotting settings. Participant-level data are not distributed
in this repository.

## Installation

Use Python 3.10 or later:

```sh
python -m venv .venv
python -m pip install -r requirements.txt
```

Activate the virtual environment before installing dependencies and running scripts.
The default font is Arial, with DejaVu Sans as a fallback. Each script exports a
white-background 600-dpi LZW-compressed TIFF, a vector PDF, and a PNG preview.
Output arguments are file stems without extensions. Default canvas width is 170 mm.

## Clinical trajectories — Figure 2

```sh
python scripts/plot_clinical_trajectories.py --scores data/clinical.csv --contrasts data/contrasts.csv --output outputs/figure2
```

`clinical.csv`: `participant,visit,MAL_QOM,FMA`. Use anonymized participant IDs and
visits A (baseline), B (mid-treatment), C (post-treatment), D (follow-up), corresponding
to weeks 0, 1, 2, and 4. Missing scores may be blank. One row per participant and visit.
Scores remain in their supplied units. Stable participant colors and horizontal
offsets are shared across panels and visits; lines break at missing observations.
Boxes show the median and interquartile range; whiskers extend to observations
within 1.5 interquartile ranges. Individual observations are displayed.

Optional `contrasts.csv`: `outcome,visit,p_adjusted`, with outcomes `MAL_QOM` or `FMA`
and visits B/C/D representing comparisons with A. Supply final mixed-model post-hoc
P values, including the intended multiplicity correction. The script does not
substitute paired t tests or recalculate the contrasts. Stars use adjusted
P < .05, .01, and .001. Report the model, t statistics, degrees of freedom,
sample sizes, and correction family in the figure legend.

## Cortical hierarchy associations — Figure 3 scatter panels

```sh
python scripts/plot_sa_associations.py --coefficients data/coefficients.csv --statistics data/spatial_statistics.csv --output outputs/figure3_scatter
```

`coefficients.csv`: `outcome,feature,region,SA_rank,beta`, with 400 unique parcels per
outcome–feature pair. Outcomes: `MAL_QOM`, `FMA`. Features: `Tethering`, `FC gradient`,
`SC gradient`. `spatial_statistics.csv`: `outcome,feature,r,p_spin`.

Supply coefficients in the final intended scale and region order. No outcome or
imaging standardization is applied by the plotting script. The supplied correlation
must agree with the coefficients. Spin P values are read unchanged; their correction
status and permutation count must be documented in the figure legend. Linear fits
are descriptive. The cortical surface-rendering panels require separate surface
meshes and are not produced by this script.

## Transcriptomic associations and GO enrichment — Figure 4

```sh
python scripts/plot_transcriptomic_enrichment.py --genes data/gene_correlations.csv --go data/go_results.csv --output outputs/figure4
```

`gene_correlations.csv`: `outcome,feature,Gene,r,p_spin`, with outcomes `MAL_QOM` and
`FMA`, and features `Tethering` and `FC gradient`. Optional `label` values of `true`
or `1` label selected genes; keep labels sparse and inspect their placement.

`go_results.csv`: `outcome,feature,direction,Description,ontology,q,Count,gene_ratio`.
Directions: `positive` or `negative`; ontology codes: BP, CC, MF. `Count` is the number
of overlapping genes, and `gene_ratio` is a numeric fraction using the corresponding
annotated input list as denominator. Supply the final BH-adjusted values in `q`.
The script neither changes the correction family nor recalculates enrichment.
Only BP terms with q < .05 are displayed, up to ten per feature and direction.

Volcano colors use the supplied **unadjusted spin P < .05** by default, with red for
positive and blue for negative correlations; this is an exploratory gene-selection
threshold, not gene-level FDR significance. `--threshold` changes this threshold.
GO color and bubble-area scales are shared across outcomes. The color range defaults
to −log10(q) = 1.3–7.5 and is configurable using `--q-range LOW HIGH`; values outside
that range saturate. Bubble area is proportional to overlapping gene count.
The correction family used to produce `q` must be reported explicitly in the legend.

## Held-out prediction performance — Figure 5

```sh
python scripts/plot_prediction_performance.py --predictions data/predictions.csv --metrics data/prediction_metrics.csv --outcome MAL_QOM --output outputs/figure5
```

`predictions.csv`: `participant,outcome,model,observed,predicted`, one held-out
prediction per participant and model. `prediction_metrics.csv`:
`outcome,model,r2,nrmse`. Model names: `Cortical Thickness`, `Myelin`, `Clinical`,
`FC gradient`, `SC gradient`, `Tethering`.

The script reads reported R² and NRMSE without recomputing them. Document the NRMSE
normalization denominator and validation procedure with the input tables. Each
participant must occur in all six models. Red lines are descriptive ordinary
least-squares fits between observed and predicted changes; shading is the analytic
95% confidence interval for the fitted mean, not a prediction interval or an
estimate of cross-validation uncertainty. Annotation color, font, and relative
position are shared across all panels. No incremental-prediction hypothesis tests
are performed here.

## Data handling

Local `data/` and generated `outputs/` directories are ignored by Git. Keep identifiable
clinical records outside the repository. Input files must correspond to one documented
analysis version; changing labels or scaling does not reconcile different model outputs.
