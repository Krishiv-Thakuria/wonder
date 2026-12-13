# Transfer beyond the benchmark

These additional checks use the original coefficients and the same history, cadence and exclusion rules. Sources are heterogeneous. Within a release, average errors over tracks rather than pooling time points. The tests are descriptive. A group of animals sharing a farm, colony or study is not a collection of independent studies.

```sh
python -m pip install -r external-requirements.txt
python external_fetch.py fulmar cattle raptors buffalo gulls
python external.py fulmar cattle raptors buffalo gulls
```

| Public deposit | Setting | Eligible tracks | Forecasts | Gain vs local | Gain over strong when adding the term |
|---|---|---:|---:|---:|---:|
| [Pirotta et al., CC0](https://doi.org/10.5281/zenodo.5018578) | Northern fulmars | 6 | 681 | −0.0010 | +0.0020 |
| [Padrón Tejera et al., CC BY 4.0](https://doi.org/10.5281/zenodo.18760054) | Cattle | 39 | 11,942 | +0.0492 | +0.0112 |
| [Mirski et al., CC0](https://doi.org/10.5281/zenodo.10439090) | Birds of prey | 25 | 4,277 | +0.0381 | +0.0144 |
| [University of Western Macedonia, CC BY 4.0](https://doi.org/10.5281/zenodo.19627348) | Water buffalo | 24 | 42,834 | +0.0357 | −0.0117 |
| [Camphuysen et al., CC BY 4.0](https://doi.org/10.5281/zenodo.14534401) | Caspian gulls | 10 | 346,311 | +0.0028 | +0.0026 |

The unweighted mean improvement across these five deposits was 0.0250 vs local and 0.0037 vs strong. Both comparisons favored the added term on four of five deposits, but the failures differed. Gains were small on the high-frequency gull tracks and some raptor species lost accuracy against local. Water buffalo improved over local yet lost accuracy against strong. Within the latter study most observations were concentrated within a small area. This is an important setting for a strong spatial comparator.

The links credit the source teams. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) applies where indicated. The downloads are unchanged. Derived summaries use time sorting, coordinate checks, duplicate removal and forecast filtering. For the Greek buffalo deployment exclude positions outside 39–42° N and 20–24° E after observing implausible off-site coordinates, leaving 118,185 of 118,415 rows before ordinary processing. Supplied naive timestamps are used as a common time base within each study. No animal identifiers, timestamps or positions appear in the derived tables. Raptor labels follow the deposit's table. The 25 qualifying individuals cover five labels. Device identifiers are treated as track identifiers, which need not exactly match animal identities.
