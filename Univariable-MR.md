# Univariable MR-IVW

The univariable MR-IVW command allows testing for causal assocations between molecular traits of an omic layer (e.g. transcripts, proteins, DNA methylation sites) and an outcome trait (e.g. blood pressure, rheumatoid arthritis). The function requires quantitative trait loci (QTL), GWAS summary data and a reference panel (individual-level SNP genotype data; e.g. 1000 Genomes, UK10K reference panel) for linkage disequilibrium (LD) estimation. Unless filtering is applied, the analysis will screen every probe in the input QTL data and test its association to the outcome GWAS trait based on *cis*-located genetic instruments.

The analysis workflow is similar to the one of the [Multi-SNP-based SMR test](https://cnsgenomics.com/software/smr/#Multi-SNP-basedSMRtest) and several command options with corresponding documentation are reused here.

## Basic usage

```bash
smrivw --smr-ivw --bfile myrefdata --gwas-summary mygwas.ma --beqtl-summary myeqtl --out mysmr --ld-multi-snp 0.01 --thread-num 8
```

**--bfile** reads the LD reference panel (individual-level SNP genotype data) in PLINK binary format (i.e. .bed, .bim, .fam files)

**--gwas-summary** reads GWAS summary data in [GCTA-COJO format](https://cnsgenomics.com/software/gcta/#COJO) as follows:

| SNP   | A1  |  A2 | Freq | b       | se     | p    | N      |
| ----- | --- | --- | ---- | --------|------- | ---- | -------
| rs144 |  A  |  G  | 0.56 | 9.5e-05 | 0.0016 | 0.95 | 354825 |
| rs145 |  C  |  T  | 0.13 | 0.02    | 0.0016 | 7.5e-36 | 354825 |

**A1** needs to be the effect allele with **A2** being the other allele and **Freq** needs to be the frequency of **A1**. The frequency column **Freq** will be used to remove SNPs with discrepant allele frequencies between datasets. Please consider the section **Data standardization** on how to standardize effect sizes **b** and standard errors **se** and on how to deal with case/control studies.

**--beqtl-summary** reads summary level of QTL data in binary [BESD format](https://cnsgenomics.com/software/smr/#DataManagement) (i.e. .besd, .esi, .epi). Again consider the section **Data standardization** on how to standardize effect sizes and standard errors prior to generating the binary file.

**--out** saves the results from the MR-IVW analysis in .msmr file (tab-separated text file) as follows:

| ProbeID  | ProbeChr  |  ProbeName | Probe_bp | topSNP | A1 | A2 | topSNP_chr | topSNP_bp | b_top | se_top | p_top | b_ivw | se_ivw | p_ivw | n_iv | h2cis
| ----- | --- | --- | ---- | --------|------- | ---- | ---- | ---- | ---- | ------- | ------- | ------- | ------- | ------- | ------- | ------- |
| prb01 |  1 | Transcript1  |  3100  | rs120 | C| T| 1 | 3101 | -0.003 | 0.0062 | 0.63 | -0.002 | 0.005 | 0.69 | 6 | 0.05 |
| prb02 |  1| Transcript2  |  4200 | rs590 | G | C| 1 | 4250 | 0.10 | 0.021 | 1.9e-6| 0.13 | 0.02 | 8.0e-11| 21 | 0.15 |

**ProbeID**, **ProbeChr** (probe chromosome), **ProbeName** and **Probe_bp** (probe base pair position) are the identifiers and names of the tested probe with information as specified in the QTL .epi file. **topSNP**, **A1**, **A2**, **topSNP_chr**, **topSNP_bp** are the SNP name, effect allele, other allele, chromosome and position of the "top" SNP (SNP with strongest QTL effect on probe). **b_top**, **se_top** and **p_top** are the causal effect estimates, standard errors and p-values of the probe on the trait for this "top" genetic instrument estimated as follows:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=\hat{\beta}_{top} = \frac{\hat{\beta}_{G_{top}Y}}{\hat{\beta}_{G_{top}X}}">
</p>

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=se(\hat{\beta}_{top}) = \sqrt{\frac{var(\hat{\beta}_{G_{top}Y})}{\hat{\beta}_{G_{top}X}^2}}">
</p>

where $b_{GX}$ is the effect estimate of the instrument G on the exposure X (i.e. QTL effect) and $b_{GY}$ the effect on the outcome Y (i.e. GWAS effect).

**b_ivw**, **se_ivw** and **p_ivw** are the MR-IVW causal effect estimates estimated as follows:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=\hat{\beta}_{ivw} = \frac{\sum_i\hat{\beta}_{G_{i}X}\hat{\beta}_{G_{i}Y}}{\hat{\beta}_{G_{i}X}^2}">
</p>

where the summation is done over all instrumental variables (IVs; **n_iv**s in total).

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=se(\hat{\beta}_{ivw}) = \frac{1}{\sqrt{\frac{1}{\sum_i\epsilon^2_i/\hat{\beta}_{G_{i}X}^2}}}">
</p>

where $\epsilon^2_i$ is the maximum between of the regression variance $s^2$ and var($b_{G_{i}Y}$).

**h2cis** is the estimated *cis*-heritability of the exposure (ProbeID) calculated as follows:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=\hat{h}^2_{cis} = \sum_i\hat{\beta}_{G_{i}X}^2 - var(\hat{\beta}_{G_{i}X})">
</p>

**This metric is only meaningful if the IVs are independent of each other!**

**--ld-multi-snp** LD r-squared threshold to prune SNPs in order to obtain a set of independent IVs. If no LD-matrix is included in the MR-IVW estimation (see below for the analysis with correlated instruments by enabling the option **--ld-matrix**) an r-squared threshold of 0.01 (or below) is recommended. 

**--thread-num** specifies the number of OpenMP threads for parallel computing. The default value is 1.

## Analysis with correlated instruments

```bash
smrivw --smr-ivw --bfile myrefdata --gwas-summary mygwas.ma --beqtl-summary myeqtl --out mysmr --ld-multi-snp 0.05 --ld-matrix --Nref 3781 --thread-num 8
```

**--ld-matrix** includes the LD-matrix into the MR-IVW calculation. Now the **--ld-multi-snp** can be more lenient (e.g. 0.05) which results in the inclusion of more IVs. MR causal effect estimates are now calculated as follows:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=\hat{\beta}_{ivw} = (\hat{\beta}_{GX}^{\prime}\mathbf{C}^{-1}\hat{\beta}_{GX})^{-1}\hat{\beta}_{GX}^{\prime}\mathbf{C}^{-1}\hat{\beta}_{GY}">
</p>

where C is the LD-matrix with pairwise correlations between IVs estimated from the reference panel.

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=se(\hat{\beta}_{ivw}) = \sqrt{(\hat{\beta}_{GX}^{\prime}\mathbf{C}^{-1}\hat{\beta}_{GX})^{-1}\hat{\beta}_{GX}^{\prime}\mathbf{C}^{-1/2}\bm{\Sigma}\mathbf{C}^{-1/2}\hat{\beta}_{GX}(\hat{\beta}_{GX}^{\prime}\mathbf{C}^{-1}\hat{\beta}_{GX})^{-1}}">
</p>

where Sigma is a diagonal matrix with each diagonal element *i* equalling the maximum of the regression variance $s^2$ and var($b_{G_{i}Y}$).

Note that the raw LD-matrix ($C_{raw}$) is standardized as follows:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=\mathbf{C} = 1-\frac{2}{\sqrt{Nref}} \cdot \mathbf{C}_{raw} %2B \frac{2}{\sqrt{Nref}} \cdot \mathbf{I}">
</p>

where Nref is the sample size of the reference panel.

## Steiger filter

By default, Steiger filtering is turned on to remove instruments with significantly larger outcome than exposure effects as described in [Hemani et al., 2017](https://doi.org/10.1371/journal.pgen.1007081). More precisely, each IV is subjected to the following test statistic:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=t_{rev} < \frac{|\hat{\beta}_{G_{i}X}| - |\hat{\beta}_{G_{i}Y}|}{\sqrt{var(\hat{\beta}_{G_{i}X}) %2B var(\hat{\beta}_{G_{i}X})}}">
</p>

with $t_{rev}$ set by default at -2, equivalent to a one sided test P-value threshold of 0.023. 

**--trev** allows to change the $t_{rev}$ parameter to any other negative float threshold.

**To turn the Steiger filter off, set $t_{rev}$ to a large negative number (e.g. -20)**

## Data standardization

Prior to conducting the MR-analysis, all the summary statistics (exposure omics and GWAS outcome datasets) should be standardized to be on the same SD/SD scale. 

Standardization of the effect sizes **b** should be done as follows:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=b_{std} = \frac{Z}{\sqrt{N}} = \frac{b/se}{\sqrt{N}}">
</p>

with the corresponding standardized standard errors **se** being:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=se_{std} = \frac{1}{\sqrt{N}}">
</p>

where N is the sample size. If the GWAS is a case/control study, the effective sample size $N_{eff}$ should be used:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=N_{eff} = \frac{4 \cdot N_{cases} \cdot N_{controls}}{N_{cases} %2B N_{controls}}">
</p>

Note that in case/control studies, the log-ORs should be used for the **b** effect sizes.

**Notes**: 1) The estimated MR effects will be on the SD/SD scale. 2) Steiger filtering is only meaningful if data is standardized.

## Data filters

All the probe and SNP filters (e.g. **--extract-snp**, **--exclude-snp**, **--extract-probe**, **--exclude-probe**), _cis_-window range (**--cis-wind**) and tolerated allele frequency differences between datasets (**--diff-freq**, default equalling 0.2) as described in the [SMR software](https://cnsgenomics.com/software/smr/#SMR) can be applied.

**--peqtl-smr** specifies the exposure p-value threshold to select IVs. The default value is 5.0e-8 which is commonly used to correct for multiple testing in GWAS studies. Since only the _cis_-region is considered to selected exposure-associated instruments a more lenient threshold (e.g. 1e-6) can be used.

## Extract effect sizes

Exposure and outcome effect sizes and standard errors of the IVs used in each MR-analysis can optionally be extracted and will be saved in a separted datafile.

**--get-snp-effects** enables the command and effect sizes will be saved in .snps file (tab-separated text file) as follows:

|ProbeID | SNP   | A1  |  A2 | beta.exp | se.exp | beta.out | se.out |
| ----- | --- | --- | ---- | --------|------- | ---- | -------
| prb01 | rs144 |  A  |  G  | 0.014 | 0.0016 | 0.005 | 0.0018  |
| prb01 | rs145 |  C  |  T  | 0.02    | 0.0016 | 0.006 | 0.0018 |

**--min-snp** specifies the minimum number of IVs a probe should have for it to be saved in the .snps file. Default number is 3.