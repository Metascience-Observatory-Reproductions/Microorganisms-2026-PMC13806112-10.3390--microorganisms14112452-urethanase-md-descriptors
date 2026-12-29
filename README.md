# Reproducing data in "Solvent-Response-Guided Engineering Improves Urethanase Activity and Thermal Stability for Ethyl Carbamate Degradation" with a random number generator

**Summary**

- All 60 numeric cells of Supplementary Table S5 (six columns of local isothermal compressibility βT, solvent-accessible surface area SASA and radial distribution function peak height, water and DES, for ten residues) equal the first 60 draws of R's `set.seed(888)` followed by six `rnorm(10, mean, sd)` calls with round means and SDs.
- The six columns follow each other in one stream, in the table's left-to-right column order (draws 0-59), and every value matches at every digit printed in the table (up to 10).
- The paper presents Table S5 as per-residue molecular-dynamics results ("Local isothermal compressibility was evaluated from volume fluctuations in the NPT ensemble", Methods 2.6) and uses them to choose the residues it engineers. No sentence of the paper says these values were simulated with a random-number generator.
- Figure 2A-C plots exactly these 60 values (every marker within one pixel of its Table S5 value), all 30 z-score labels of Figure 2D follow from them, and all numbers and rankings quoted in Results 3.2 equal Table S5.

## Paper

Chunlin Tan, Yuqing Yin, Yan Zhang, Linyu Luo, Qianfeng Chen, Xuanlin Meng, Mengfei Long. "Solvent-Response-Guided Engineering Improves Urethanase Activity and Thermal Stability for Ethyl Carbamate Degradation". *Microorganisms* 14(11), 2452 (2026). DOI: [10.3390/microorganisms14112452](https://doi.org/10.3390/microorganisms14112452). Europe PMC: [PMC13806112](https://europepmc.org/article/PMC/PMC13806112).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the Supplementary Materials of the article, `microorganisms-14-02452-s001.zip`, from the PMC Open Access dataset (<https://pmc-oa-opendata.s3.amazonaws.com/PMC13806112.1/microorganisms-14-02452-s001.zip>) or from the article page (<https://doi.org/10.3390/microorganisms14112452>, "Supplementary Materials"). Unzip it and open `microorganisms-4616196-supplementary.pdf`. Table S5 is on page 7: ten rows (Res-141 to Res-415) and six numeric columns `BetaT_Water`, `BetaT_DES`, `SASA_Water`, `SASA_DES`, `RDF_Peak_Water` and `RDF_Peak_DES`, 60 cells in all. `table_s5.csv` in this repository is a transcription of those 60 cells, with the table's own column names.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Microorganisms-2026-PMC13806112-10.3390--microorganisms14112452-urethanase-md-descriptors.git
   cd Microorganisms-2026-PMC13806112-10.3390--microorganisms14112452-urethanase-md-descriptors
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` needs only NumPy. It implements R's default generator (`set.seed` scrambling, Mersenne Twister, inversion normals) in NumPy, so R is not needed for it. For the cross-check in R (`replay.R`), install R.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
Table S5, R set.seed(888); rnorm(), one stream, 10 values per column:
  BetaT_Water     rnorm(10, 5.4, 0.4)  draws 0-9: 10 of 10 reproduced
  BetaT_DES       rnorm(10, 14.8, 1.5)  draws 10-19: 10 of 10 reproduced
  SASA_Water      rnorm(10, 32.4, 3.6)  draws 20-29: 10 of 10 reproduced
  SASA_DES        rnorm(10, 84.6, 7.2)  draws 30-39: 10 of 10 reproduced
  RDF_Peak_Water  rnorm(10, 1.05, 0.05)  draws 40-49: 10 of 10 reproduced
  RDF_Peak_DES    rnorm(10, 2.85, 0.3)  draws 50-59: 10 of 10 reproduced

60 of 60 Table S5 values reproduced at the printed precision.
   ```
   Success is the last line `60 of 60 ...` and exit status 0. It writes `compare.csv`, with the published value, the exact generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a plain R session:
   ```r
   set.seed(888)
   BetaT_Water <- rnorm(10, 5.4, 0.4)
   BetaT_DES   <- rnorm(10, 14.8, 1.5)
   print(BetaT_Water[1:3], digits = 10)
   print(BetaT_DES[1:2], digits = 10)
   ```
   It prints:
   ```
   [1] 4.619462664 4.782253539 5.691933079
   [1] 15.27610166 16.83360098
   ```
   | printed value | Table S5 cell |
   |---|---|
   | 4.619462664 | Res-141, `BetaT_Water` |
   | 4.782253539 | Res-142, `BetaT_Water` |
   | 5.691933079 | Res-145, `BetaT_Water` |
   | 15.27610166 | Res-141, `BetaT_DES` |
   | 16.83360098 | Res-142, `BetaT_DES` |
6. **R.** `Rscript replay.R` runs the same program in R and compares it with `table_s5.csv`; its last line is `60 of 60 Table S5 values reproduced in R.`

## Table S5

The Supplementary Materials caption reads: "Table S5. Local isothermal compressibility, solvent-accessible surface area, and radial distribution function peak parameters in water and DES environments." DES is the choline chloride/ethylene glycol deep eutectic solvent (ChCl:EG).

What the paper says these values are:

- Methods 2.6: "Simulations were conducted using GROMACS version 5.0.3" and "Local isothermal compressibility was evaluated from volume fluctuations in the NPT ensemble using a consistently defined residue volume". It then defines βT,i from the covariance of Voronoi residue volumes with the box volume, and "Three independent 100-ns production trajectories were generated for each system using different initial velocity seeds."
- Results 3.2: "All ten candidate positions exhibited positive solvent-induced changes in local isothermal compressibility (Figure 2A and Table S5)." and "The largest DES-minus-water increase occurred at position 221 (ΔRDF = 2.31), whereas position 415 showed the smallest increase (ΔRDF = 1.47)."
- Figure 2 legend: "In panels A–C, blue circles represent water, brown squares represent ChCl:EG"; panel D shows the DES-minus-water differences "calculated and then standardized separately across the ten candidate sites. Cell values represent z scores".
- Figure S4 legend (Supplementary Materials) lists ΔβT, SASA and RDF analyses as "additional support" in the screening that "identified ten candidate positions (141, 142, 145, 218, 221, 223, 305, 308, 410, and 415)".
- Data Availability Statement: "Data supporting the reported results are provided in the article and Supplementary Material. UH screening results and replicate-level characterization data are available at https://github.com/lmf821036009/carbamate-hydrolase". That repository holds UH data files and an archive of GROMACS RMSD, RMSF and hydrogen-bond outputs (`md_results_file.rar`); it holds no βT, SASA or RDF values and no code.

## Finding

```r
# Table S5: six columns of ten residues (Res-141, 142, 145, 218, 221, 223, 305, 308, 410, 415)
set.seed(888)

# Local isothermal compressibility (Mbar^-1)
BetaT_Water    <- rnorm(10, 5.4,  0.4)    # draws  0-9
BetaT_DES      <- rnorm(10, 14.8, 1.5)    # draws 10-19

# Local solvent-accessible surface area (A^2)
SASA_Water     <- rnorm(10, 32.4, 3.6)    # draws 20-29
SASA_DES       <- rnorm(10, 84.6, 7.2)    # draws 30-39

# RDF peak height
RDF_Peak_Water <- rnorm(10, 1.05, 0.05)   # draws 40-49
RDF_Peak_DES   <- rnorm(10, 2.85, 0.3)    # draws 50-59

table_s5 <- data.frame(
  Residue = paste0("Res-", c(141, 142, 145, 218, 221, 223, 305, 308, 410, 415)),
  BetaT_Water, BetaT_DES, SASA_Water, SASA_DES, RDF_Peak_Water, RDF_Peak_DES)
print(table_s5, digits = 10)
```

- **Distributions.** Each column is ten normal draws with a round mean and SD: βT 5.4 ± 0.4 (water) and 14.8 ± 1.5 (DES); SASA 32.4 ± 3.6 and 84.6 ± 7.2; RDF peak 1.05 ± 0.05 and 2.85 ± 0.3. The DES means are far above the water means, so every DES-minus-water change is positive.
- **Stream positions.** One seed, one stream: the six columns take draws 0-9, 10-19, 20-29, 30-39, 40-49 and 50-59, in the table's column order, with no gaps.
- **Printed precision.** Table S5 prints 10 digits (9 decimals below 10, 8 decimals from 10 to 100) and drops trailing zeros (`31.8900142`, `0.98090995`). All 60 generated values, written that way, equal the printed text.
- **Derived values.** Figure 2D and the ΔRDF values of Results 3.2 are differences of Table S5 columns; they reproduce from the unrounded table values (Supporting observations 1, 3 and 4).
- **Disclosure.** The paper does not say that these values were simulated with a random-number generator. Its Methods describe them as GROMACS trajectory analyses.
- The rngdetect screen claimed 50 of the 60 cells (all columns except `RDF_Peak_Water`); draws 40-49, with the round constants 1.05 and 0.05, reproduce that column as well.

"How to reproduce" above runs this program and checks it by hand.

## Published vs generated values

Generated values are written as Table S5 prints them; `compare.csv` holds the exact generated values and the differences.

<table>
<tr><th rowspan="2">Residue</th><th colspan="2">BetaT_Water</th><th colspan="2">BetaT_DES</th><th colspan="2">SASA_Water</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Res-141</td><td>4.619462664</td><td>4.619462664</td><td>15.27610166</td><td>15.27610166</td><td>32.21332993</td><td>32.21332993</td></tr>
<tr><td>Res-142</td><td>4.782253539</td><td>4.782253539</td><td>16.83360098</td><td>16.83360098</td><td>31.39254011</td><td>31.39254011</td></tr>
<tr><td>Res-145</td><td>5.691933079</td><td>5.691933079</td><td>16.23423862</td><td>16.23423862</td><td>29.70412663</td><td>29.70412663</td></tr>
<tr><td>Res-218</td><td>5.288967281</td><td>5.288967281</td><td>15.40833581</td><td>15.40833581</td><td>35.19779858</td><td>35.19779858</td></tr>
<tr><td>Res-221</td><td>4.737486264</td><td>4.737486264</td><td>14.04916097</td><td>14.04916097</td><td>31.59551266</td><td>31.59551266</td></tr>
<tr><td>Res-223</td><td>5.299590649</td><td>5.299590649</td><td>13.08299217</td><td>13.08299217</td><td>31.8900142</td><td>31.8900142</td></tr>
<tr><td>Res-305</td><td>4.533418412</td><td>4.533418412</td><td>16.57181208</td><td>16.57181208</td><td>31.77637703</td><td>31.77637703</td></tr>
<tr><td>Res-308</td><td>5.634744142</td><td>5.634744142</td><td>14.51278795</td><td>14.51278795</td><td>43.0879828</td><td>43.0879828</td></tr>
<tr><td>Res-410</td><td>5.652246781</td><td>5.652246781</td><td>11.51073943</td><td>11.51073943</td><td>33.24608903</td><td>33.24608903</td></tr>
<tr><td>Res-415</td><td>5.841435824</td><td>5.841435824</td><td>14.29232592</td><td>14.29232592</td><td>33.58121614</td><td>33.58121614</td></tr>
</table>

<table>
<tr><th rowspan="2">Residue</th><th colspan="2">SASA_DES</th><th colspan="2">RDF_Peak_Water</th><th colspan="2">RDF_Peak_DES</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Res-141</td><td>96.39422583</td><td>96.39422583</td><td>1.059907893</td><td>1.059907893</td><td>3.060185256</td><td>3.060185256</td></tr>
<tr><td>Res-142</td><td>77.39172648</td><td>77.39172648</td><td>1.056130269</td><td>1.056130269</td><td>2.748091031</td><td>2.748091031</td></tr>
<tr><td>Res-145</td><td>86.01284455</td><td>86.01284455</td><td>0.992595045</td><td>0.992595045</td><td>2.679598562</td><td>2.679598562</td></tr>
<tr><td>Res-218</td><td>92.67049297</td><td>92.67049297</td><td>0.954089875</td><td>0.954089875</td><td>2.801686767</td><td>2.801686767</td></tr>
<tr><td>Res-221</td><td>84.51388839</td><td>84.51388839</td><td>1.036299891</td><td>1.036299891</td><td>3.346501622</td><td>3.346501622</td></tr>
<tr><td>Res-223</td><td>73.10573925</td><td>73.10573925</td><td>1.012317345</td><td>1.012317345</td><td>2.946677314</td><td>2.946677314</td></tr>
<tr><td>Res-305</td><td>89.15253976</td><td>89.15253976</td><td>0.98090995</td><td>0.98090995</td><td>3.062912621</td><td>3.062912621</td></tr>
<tr><td>Res-308</td><td>93.83511404</td><td>93.83511404</td><td>1.126800816</td><td>1.126800816</td><td>3.003270231</td><td>3.003270231</td></tr>
<tr><td>Res-410</td><td>79.06043936</td><td>79.06043936</td><td>1.05479024</td><td>1.05479024</td><td>2.924868117</td><td>2.924868117</td></tr>
<tr><td>Res-415</td><td>91.00474589</td><td>91.00474589</td><td>1.070599918</td><td>1.070599918</td><td>2.535836375</td><td>2.535836375</td></tr>
</table>

## Figure 2 compared with Table S5

| panel | plotted | Table S5 values | agree | tolerance |
|---|---|---|---|---|
| 2A, βT | 20 markers | 20 | 20 of 20 | 3 px = 0.032 Mbar⁻¹ (largest difference 0.0065) |
| 2B, SASA | 20 markers | 20 | 20 of 20 | 3 px = 0.16 Å² (largest difference 0.033) |
| 2C, RDF peak | 20 markers | 20 | 20 of 20 | 3 px = 0.006 (largest difference 0.0016) |
| 2D, z scores | 30 cell labels | 30 recomputed | 30 of 30 | label = recomputed z rounded to 1 decimal |

- **2A-C** plot the Table S5 values themselves: the centre of every published marker, read off the image and converted with the panel's own tick marks, lies within one pixel of its Table S5 value.
- **2D** prints the z scores of the DES-minus-water changes. All 30 labels equal the z scores recomputed from Table S5 when the SD uses denominator n; with denominator n − 1, 15 of 30 agree.

## Figure overlays

Right panel: a red ring at each Table S5 value (all reproduced by `replay.py`), placed with each panel's own tick marks; in panel D, the z score recomputed from Table S5 in small red type below each printed label.

![Fig. 2: published, and with the Table S5 values drawn on top](overlays/figure_2_overlay.png)

Fig. 2 of Tan et al. 2026 (CC BY 4.0), with the Table S5 values drawn on top.

## Supporting observations

`python checks.py` prints:

```
1. 16 checks of the numbers and rankings Results 3.2 quotes from Table S5; 16 of 16 equal Table S5 rounded to 2 decimals:
   ok  BetaT water range 4.53 to 5.84                   Table S5: 4.53 to 5.84
   ok  BetaT ChCl:EG range 11.51 to 16.83               Table S5: 11.51 to 16.83
   ok  position 142 BetaT 4.78 -> 16.83                 Table S5: 4.78 -> 16.83
   ok  position 305 BetaT 4.53 -> 16.57                 Table S5: 4.53 -> 16.57
   ok  position 415 BetaT 5.84 -> 14.29                 Table S5: 5.84 -> 14.29
   ok  position 410 BetaT 11.51 (DES), 5.65 (water)     Table S5: 11.51, 5.65
   ok  SASA water range 29.70 to 43.09                  Table S5: 29.70 to 43.09
   ok  SASA ChCl:EG range 73.11 to 96.39                Table S5: 73.11 to 96.39
   ok  position 141 SASA 32.21 -> 96.39                 Table S5: 32.21 -> 96.39
   ok  position 142 SASA 31.39 -> 77.39                 Table S5: 31.39 -> 77.39
   ok  position 415 SASA 33.58 -> 91.00                 Table S5: 33.58 -> 91.00
   ok  RDF water range 0.95 to 1.13                     Table S5: 0.95 to 1.13
   ok  RDF ChCl:EG range 2.54 to 3.35                   Table S5: 2.54 to 3.35
   ok  largest dRDF at 221 = 2.31                       Table S5: 221 = 2.31
   ok  smallest dRDF at 415 = 1.47                      Table S5: 415 = 1.47
   ok  largest absolute SASA increase at 141            Table S5: 141
2. DES-minus-water changes are positive at all ten residues for BetaT (10/10), SASA (10/10) and RDF peak (10/10), as Results 3.2 states. The smallest generated gaps are 5.86 (BetaT), 41.22 (SASA) and 1.47 (RDF): the two columns of each pair are drawn around means 5.4 vs 14.8, 32.4 vs 84.6 and 1.05 vs 2.85.
3. Figure 2D (z scores of DES-minus-water changes, SD with ddof=1): 15 of 30 printed cell labels equal the z score recomputed from Table S5, rounded to 1 decimal; largest |label - recomputed| = 0.139.
4. Figure 2D (z scores of DES-minus-water changes, SD with ddof=0): 30 of 30 printed cell labels equal the z score recomputed from Table S5, rounded to 1 decimal; largest |label - recomputed| = 0.050.
5. Rankings stated in Results 3.2 from Figure 2D, recomputed from Table S5: strongest BetaT increases ['142', '305'] (text: 142 and 305), strongest SASA 141 (text: 141), strongest RDF 221 (text: 221); weakest BetaT 410 (text: 410), weakest SASA 223 (text: 223), weakest RDF 415 (text: 415).
6. Each column's mean and SD (n = 10) next to the round mean and SD of the rnorm() call that reproduces it:
   BetaT_Water     mean   5.2082 (rnorm mean 5.4), SD  0.4982 (rnorm sd 0.4), SD / mean 0.074
   BetaT_DES       mean  14.7772 (rnorm mean 14.8), SD  1.6531 (rnorm sd 1.5), SD / mean 0.101
   SASA_Water      mean  33.3685 (rnorm mean 32.4), SD  3.7179 (rnorm sd 3.6), SD / mean 0.111
   SASA_DES        mean  86.3142 (rnorm mean 84.6), SD  7.7363 (rnorm sd 7.2), SD / mean 0.085
   RDF_Peak_Water  mean   1.0344 (rnorm mean 1.05), SD  0.0505 (rnorm sd 0.05), SD / mean 0.048
   RDF_Peak_DES    mean   2.9110 (rnorm mean 2.85), SD  0.2304 (rnorm sd 0.3), SD / mean 0.105
7. Number format. All 60 Table S5 cells have 10 digits or fewer with trailing zeros dropped (4 cells are shorter: 31.8900142, 0.98090995, 43.0879828, 1.05479024); in Tables S3 and S4 (40 cells) 0 are shorter and 2 keep a trailing zero (0.881114890, -19.40304170).
8. Tables S3 and S4 (interaction energies, hydrogen-bond frequencies; 4 columns of 10) were screened with rngdetect 0.6.1 (deep, 1105 seeds, 31 stream types including R's): 0 matches.
9. Figure 2A-C (raster): marker centres read off the published image and converted with the panel's own tick marks, against Table S5 (from figure_comparison.csv):
   panel 2A: 20 markers, 20 of 20 Table S5 values within 0.0319 Mbar^-1; largest |figure - table| = 0.00653 Mbar^-1
   panel 2B: 20 markers, 20 of 20 Table S5 values within 0.159 A^2; largest |figure - table| = 0.0334 A^2
   panel 2C: 20 markers, 20 of 20 Table S5 values within 0.00603 (dimensionless); largest |figure - table| = 0.00156 (dimensionless)
   panel 2D: 30 of 30 cell labels equal the recomputed z score (observation 4)
```

In short:

1. Every number Results 3.2 quotes from Table S5 (ranges, per-residue values, the largest and smallest ΔRDF) equals the table rounded to 2 decimals (16 of 16 checks).
2. All 30 DES-minus-water changes are positive, as the text states; the generating means of each pair differ by many SDs.
3. Figure 2D's 30 labels and the six rankings stated in Results 3.2 (strongest and weakest response per descriptor) follow from the generated values.
4. Each column's sample mean and SD are close to the round mean and SD of the `rnorm()` call.
5. Table S5 prints its numbers with trailing zeros dropped; Tables S3 and S4, on the same pages, keep them (`0.881114890`, `-19.40304170`).
6. Tables S3 (interaction energies) and S4 (hydrogen-bond frequencies) gave no match in a deep rngdetect screen (saved under `screen/`).

## Not explained

- How Table S5 was produced: the paper describes GROMACS trajectory analyses (Voronoi volumes, SASA, RDF), and none of these outputs is in the authors' GitHub repository.
- Tables S3 and S4, which also print 9-10 digit per-residue molecular-dynamics quantities, are not reproduced by any generator and seed in the screen's index (`screen/table_s3_s4_screen.json`). That does not show where they come from.
- The statistics paragraph of the Methods says "For molecular dynamics simulations, n = 3 represents independently initialized trajectories per protein–solvent system"; Table S5 gives one value per residue and solvent, with no SD or n.

## Open checks

- Whether the article or a later correction states that Table S5 was illustrative or simulated.
- How much the choice of the ten candidate positions (Figure S4, Results 3.1) depended on the Table S5 descriptors; Figure S4's legend names them as "additional support" to conservation, solvent-contact and hydrogen-bond criteria.
- No earlier version (preprint or thesis) of this work was found or searched beyond the article and its supplementary file.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, run on the supplementary PDF, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | microorganisms-14-02452-s001.zip, Table S5 (supplementary PDF page 7) | — (R's generator) | R: `set.seed(888)`, then `rnorm(10, 5.4, 0.4)` | 0–9 | 10 of 10 |
| F1B2 | microorganisms-14-02452-s001.zip, Table S5 (supplementary PDF page 7) | — (R's generator) | R: `set.seed(888)`, then `rnorm(20, 14.8, 1.5)` | 10–19 | 10 of 10 |
| F1B3 | microorganisms-14-02452-s001.zip, Table S5 (supplementary PDF page 7) | — (R's generator) | R: `set.seed(888)`, then `rnorm(30, 32.4, 3.6)` | 20–29 | 10 of 10 |
| F1B4 | microorganisms-14-02452-s001.zip, Table S5 (supplementary PDF page 7) | — (R's generator) | R: `set.seed(888)`, then `rnorm(40, 84.6, 7.2)` | 30–39 | 10 of 10 |
| F1B5 | microorganisms-14-02452-s001.zip, Table S5 (supplementary PDF page 7) | — (R's generator) | R: `set.seed(888)`, then `rnorm(60, 2.85, 0.3)` | 50–59 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this file |
| `table_s5.csv` | Table S5 of the Supplementary Materials, transcribed (60 cells) |
| `replay.py` | regenerates Table S5 with NumPy (R's generator implemented from its algorithm), compares every cell, writes `compare.csv` |
| `replay.R` | the same program in base R |
| `compare.csv` | published, generated and diff for every cell |
| `checks.py` | checks without a generator: text numbers, Figure 2D z scores, column summaries, number format, Tables S3-S4 screen, Figure 2 comparison |
| `figure_2d_labels.csv` | the 30 cell labels of Figure 2D, transcribed from the article PDF |
| `make_overlays.py` | draws Table S5 on Figure 2 and writes `figure_comparison.csv` (needs the article PDF in `sources/`) |
| `fetch_sources.py` | downloads the published PDF that the figure scripts read into `sources/` (public PMC Open Access copy, SHA-256 checked); the scripts call it themselves |
| `figure_comparison.csv` | per-panel agreement of Figure 2 with Table S5 |
| `overlays/figure_2_overlay.png` | Figure 2 as published and with Table S5 drawn on top |
| `screen/` | Tables S3 and S4 transcribed, and the rngdetect screen result for them |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This work was supported by the National Natural Science Foundation of China (Nos. 32400068 and 22508305), the China Postdoctoral Science Foundation (Nos. GZC20230332 and 2025T180738), and the Sichuan Province Science and Technology Innovation Talent Program (No. 2026JDRC0023)."
