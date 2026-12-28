# Mon-21 image test fixed before downloading these frames

The earlier question was whether the double dip reappeared. This test addresses a separate question about the broader, roughly 3.15-day signal reported by [Stauffer et al. 2015](https://arxiv.org/abs/1501.06609). Is the drop and rebound in its apparent strength visible in a second instrument?

I inspected ASAS-SN g seasonal fits and earlier ZTF DR24 g and r catalog fits before selecting seasons. At this position ZTF light curves have the bright-star halo flag even on otherwise clean nights. The earlier overlapping surveys both suggest a strong wave in 2019 and a weak one in 2023. The 2025 ASAS-SN fit suggests recovery. For this last season I restrict ZTF to **November 2025 onward**, beyond the DR24 g measurements inspected here. Times below use July–June seasons.

[Thirty-six ZTF g images](results/phase_frames.csv) were selected by metadata and **only the ASAS-SN fit** within each season. Fit a 3.15-day sine and cosine with reference-dependent additive offsets, retaining each visit with equal weight. Keep at most one high-quality frame per date. Take six dates nearest each fitted flux extreme. The expected differences of median fluxes are +0.396, +0.117 and +0.291 mJy. These are predictions across instruments for existing exposures. They are not predictions of future sky behavior.

* Primary measurement is full 2.5-pixel aperture photometry calibrated to stable stars on that quadrant, following [the earlier technique](IMAGES.md). Use nominal AB fluxes, subtract the median of the low group from that of the high group and report all three differences. Require at least five finite measurements per side per season.
* Count the strength pattern as supported if the 2019 and 2025 differences are both above +0.18 mJy and the absolute 2023 difference is below half the smaller of those two. Require the later 2025–26 high dates to be brighter than the low dates in at least 30 of 36 pairwise comparisons. These comparisons are dependent. The rule is descriptive.
* Show sensitivity to a 3.5-pixel aperture. Check same-frame comparison stars and disclose missing or compromised frames. Report a failed or incomplete test even if another statistic looks better. We cannot resolve the 1.18″ companion. Differences between seasons could also reflect changes in waveform, phase coherence or sampling.

Run `python -c 'from phaseframes import select; print(select())'` to reconstruct the selection with a live ASAS-SN query. Use `python phaseframes.py` to fetch the original frozen list.
