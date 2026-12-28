# Do other stars behave like Mon-935?

I expanded the small infrared pilot to the [529 optical candidates](OPTICAL.md). **Two of 149 stars with complete coverage show particularly strong opposing trends** in visible red light and at 4.6 μm. One is [Mon-935](INFRARED.md). The other is Mon-1074, a known variable that triggered a Gaia alert in 2019. The same stars lead a more inclusive check of 249 complete records.

![Infrared versus red correlations across the field, a local parallax comparison and the two outstanding cases](results/population.png)

## Mon-1074, also called Gaia19ave

[Gaia reported the optical fade](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia19ave/) on 17 February 2019. Public Gaia alert measurements on March 5 still give G = 19.05 and 18.77. The **March 8 NEOWISE visit is the brightest in both infrared bands among 19 usable visits from 2015 to 2024**. By March 2024 the red brightness had almost tripled compared with March 2019, while W2 had dropped to 60%. This compares six versus seven red nights within the 28-day windows, and twelve versus six infrared exposures.

![The known visible fade alongside infrared light and annotated NASA cutouts from March 2019 and March 2024](results/alert.png)

* From March 2019 to March 2024, ZTF r went from 18.914 to 17.782, W1 from 13.227 to 13.542, and W2 from 12.651 to 13.207. The [full visit history](results/alert_history.csv) and [matched windows](results/alert_match.csv) include point counts and scatter. The 2019 red measurements have a large median absolute deviation of 0.408 mag. These are visit summaries, not instantaneous colors.
* I selected [48 W2 exposures by time](results/alert_manifest.csv), then performed the [same aperture experiment](INFRARED.md#counting-photons-a-second-way) used for Mon-935. [43 measurements](results/alert_frames.csv) survived in the default extraction, with all visits represented. The independent aperture method gives a 0.427 mag loss from March 2019 to March 2024, versus 0.556 in the catalog. Three usable images in the earlier visit are each brighter than the four in the later one. The largest absolute change among [13 nearby comparison stars](results/alert_controls.csv) is 0.131 mag. [Aperture and sky variants](results/alert_contrasts.csv) give 0.427–0.583 mag. Requiring an entirely unmasked aperture leaves only four measurements overall. Direct apertures give a correlation of −0.91 with red light at the 12 visits. The faint source and neighboring light limit precision.
* The [cross-identifications](results/crossrefs.csv) are Gaia19ave, [AT2019bmp](https://www.wis-tns.org/object/2019bmp), 2MASS J06400842+0959259, VarWISE J064008.42+095925.8, Gaia DR4 3326910568319185408 and Rapson 47807. The Gaia alert and [Marton et al. 2019](https://arxiv.org/abs/1905.03063) already discuss the object. [VarWISE](https://doi.org/10.3847/1538-4365/ae562f) flags infrared variability. [Rapson et al. 2014](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/794/124) list class III/F, which leaves the presence of a disk open. I did not find a published account of the timed infrared maximum relative to the alert or the later contrasting recovery in searches by these aliases. This is a candidate archival observation, with no claim about the cause.

## Accounting for the search

I read NEOWISE-R mission years 5–11 in the same HEALPix tile, found the nearest census position for each detection, then applied the [pilot cuts](INFRARED.md#could-the-pattern-be-accidental). At least five infrared exposures and five optical nights are required per retained visit. Of 529 optical stars, 488 have a detection within 1.01″, 284 have two or more good matched visits, 252 have at least six and 149 have twelve. All twelve visit medians for Mon-935 reproduce the original cone-query result within a millionth of a magnitude. The sample is incomplete and biased toward bright, isolated objects. [All stars](results/population_strict.csv) and [all qualifying visits](results/matched_strict.csv) are included.

For the complete sample I applied each of the 720 permutations of six consecutive October–March pairs to the infrared measurements, using the **same permutation at every star**. Optical dates stay fixed. This preserves scan season, the dependence between consecutive fall and spring points, and simultaneous behavior across the field. I then counted permutations in which **any star** reached at least the observed absolute correlation, allowing positive and negative extremes.

| Test | Complete records | Mon-1074 correlation | Any as extreme | Mon-935 correlation | Any as extreme |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Both IR bands clean](results/family_strict.csv) | 149 | −0.890 | 20 / 720 | −0.886 | 24 / 720 |
| [Require W2 only](results/family_w2.csv) | 249 | −0.890 | 42 / 720 | −0.888 | 50 / 720 |

The W2-only check relaxes the W1 quality, fit, artifact, moon and signal-to-noise requirements. See [alternate sample](results/population_w2.csv) and [visits](results/matched_w2.csv). These counts illustrate sensitivity to quality cuts. They do not correct for the decision to pursue these tests after seeing the pilot. Exchanging years also breaks long-term trends. Preserving order by circular shifts leaves only six alignments. There is no strong basis here for inferring a physical coupling.

In the strict October 2019–2021 comparison, Mon-935 has the largest joint change of 198 candidates with both dates, measured by the lesser of the r magnitude increase and W2 magnitude decrease. But if both dates can be chosen from any two fall or any two spring visits at any complete star, 216 of 720 permutations reach that 0.527 mag threshold. The largest actual such gap is 0.574 mag at Mon-935 from October 2018 to October 2021. It is matched in 72 of 720 permutations. This is why the claim concerns the observed dates and signs of the changes.

## Are these cluster members?

A match in a young-star census does not guarantee physical membership. I matched sample c to Gaia DR4 within 0.5″ in a 0.56° circle centered at (100.25°, +9.75°), G < 19.8. There were 1,289 unique matches. For comparison I used 845 ordinary six-parameter solutions with no unreliable-astrometry warning, ≥12 visibility periods, RUWE <1.4, parallax error <0.15 mas and a published tentative bias. I subtracted that bias according to the [ESA source table definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html). Raw values remain in the [target table](results/membership_ids.csv). Missing corrections are left blank.

* Mon-935 has adjusted parallax 1.073 mas (formal raw error 0.080) versus median 1.410 for 336 other census stars within 20′ and one magnitude. Only two have lower values. Raw values give nearly the same offset. The star could be behind the cluster.
* Mon-1074 has adjusted parallax 1.604 mas (raw error 0.080) versus 1.408 for 193 comparisons. Its proper motion differs from the local median by 1.16 mas per year. Its association is also uncertain.
* For contrast the southwest source at Mon-6975, Mon-21, Mon-56 and GQ Mon are much closer to their comparison medians. V366 Mon has a less precise solution and elevated RUWE. Mon-94 lacks a reported parallax in this table. [Three comparison sets](results/membership_check.csv) give sensitivity to position and brightness cuts. Residuals divided by catalog uncertainties are descriptive only. They ignore systematics, correlations and the cluster's intrinsic depth.

## Reproduce

Run these commands after the [README setup](README.md#reproduce). The footprint comparison downloads an additional 2.25 GiB in seven public annual partitions plus roughly 190 MiB of NASA images. The large tiles are processed in batches.

```sh
python colors.py
python irfield.py
python localgaia.py
python crossrefs.py
python comparison.py
python alertimages.py
```

Resources include the [NEOWISE-R source table](https://doi.org/10.26131/IRSA144) and [image sets](https://doi.org/10.26131/IRSA147), accessed 28 December 2026 UTC via [AWS Open Data](https://registry.opendata.aws/wise-neowiser/). See [NEOWISE, VarWISE and WISE credits](INFRARED.md#credits), [ZTF and IRSA credits](OPTICAL.md#data-credits) and [Gaia DR4 credits](PAIR.md). We acknowledge ESA Gaia, DPAC and the Photometric Science Alerts Team at the Cambridge Institute of Astronomy for the [alert data](https://gsaweb.ast.cam.ac.uk/alerts/), and the AAVSO International Variable Star Index and CDS VizieR for cross-references.
