# Multivariable MR-IVW (Mediation analysis)

The multivariable MR-IVW (MVMR-IVW) workflow allows testing for causal associations between two successive omics layers (e.g. DNA methylation followed by transcript levels) and an outcome trait (e.g. asthma, C-reactive protein) of the scheme: omics trait 1 &rarr; omics trait 2 &rarr; outcome trait. The function requires QTL data of the two omics traits, GWAS summary data of the outcome trait and a reference panel for LD estimation. This analysis can be run in three different ways: 

1) "Mediation analysis - probe match": for each mediator probe (omics trait 2), a matching probe is retrieved in the exposure probe set (omics trait 1; if there is any) and univariable (omics trait 1 &rarr; outcome trait) and multivariable (omics trait 1 &rarr; omics trait 2 &rarr; outcome trait) effect estimates are calculated. This scheme is best suited for e.g. transcript &rarr; encoded protein &rarr; trait scenarios.

2) "Mediation analysis - _cis_": for each exposure probe, potential mediators are retrieved in _cis_ (e.g. 500 kB) and included as mediators if passing a defined exposure-to-mediator MR p-value. Univariable (omics trait 1 &rarr; outcome trait) and multivariable (once through the top meditor and once through all selected mediators; omics trait 1 &rarr; omics trait 2 (top/all) &rarr; outcome trait) effect estimates are calculated. This scheme is best suited for e.g. DNAm &rarr; transcripts in _cis_ &rarr; trait scenarios. 

3) "Mediation analysis - _trans_": for each exposure probe, first a matching mediator probe ("focal mediator") is retrievied (if there is any; analogous to the "probe match" analysis) and then additional mediators in _trans_ that pass a defined exposure-to-mediator MR p-value (up to a defined maximum number). Univariable (omics trait 1 &rarr; outcome trait) and multivariable (once through the matching meditor and once through all selected mediators; omics trait 1 &rarr; omics trait 2 (matching/all) &rarr; outcome trait) effect estimates are calculated. This scheme is suited for e.g. transcript &rarr; proteins (encoded and in _trans_) &rarr; trait scenarios. 

## Mediation analysis - probe match

The match finding between exposure and mediator probes works in the exact same way as in the **Omics-to-omics MR - probe match** analysis. 

### Basic usage

```bash
smrivw --mediation-probe-match --bfile myrefdata --beqtl-summary myexposureqtl --beqtl-summary mymediatorqtl --gwas-summary mygwas.ma --out mysmr --peqtl-smr 1e-06 --pmqtl-smr 1e-06 --ld-multi-snp 0.01 --thread-num 8
```

**--beqtl-summary** the first beqtl-summary is used as the exposure and the second one as the mediator QTL data

**--peqtl-smr** specifies the exposure p-value threshold to select exposure-associated IVs (default 5e-8)

**--pmqtl-smr** specifies the mediator p-value threshold to select mediator-associated IVs (default 5e-8)

**--out** saves the results from the MR-IVW analysis in .msmr file (tab-separated text file) as follows:

| Expo_ID   | Expo_Name   | Chr | Expo_bp | Med_ID | Med_Name | Med_bp | b_ivw_tot | se_ivw_tot | p_ivw_tot | 
| --------- | ----------- | --- | ------- | -------| -------- | ------ | -------- | ---------- | --------- |  
| expoprb01 | TranscriptA | 1   | 3100    | medprbA| ProteinA | 3100   | -0.08 | 0.01 | 1.2e-15 | 

| b_direct | se_direct| p_direct | b_xm | se_xm | p_xm | b_my | se_my | p_my | n_snps_tot |
| --------| -------- |-------- | ---- | ------| -----| ---- | ------| -----| ----------  |
| -0.04 | 0.02 | 0.046    | 0.4  | 0.02  | 5.5e-89 | -0.1 | 0.05| 0.046 | 10 |

| n_snps_med | n_snps_e | n_xm |
| ---------- | -------- | ---- |
| 15 | 10 | 10 |

**Expo_ID**, **Expo_Name**, **Chr** (chromosome of exposure and mediator probe), **Expo_bp** (exposure probe base pair position), **Med_ID**, **Med_Name** and **Med_bp** are the identifiers and names of the exposure and mediator probes with information as specified in the QTL .epi files.

**b_ivw_tot**, **se_ivw_tot** and **p_ivw_tot** are the MR-IVW total causal effect estimates from the univariable MR (see documentation on univariable MR). The number of IVs included in this calculation is specified by **n_snps_tot**.

**b_direct**, **se_direct** and **p_direct** are the direct MR causal effect estimates from the MVMR calculations where **b_direct** is estimated as the first element of $\mathbf{\hat{\theta}_D}$:

<p align="center">
<img src="https://render.githubusercontent.com/render/math?math=\mathbf{\hat{\theta}_D} = (\mathbf{B}^{\prime}\mathbf{C}^{-1}\mathbf{B})^{-1}\mathbf{B}^{\prime}\mathbf{C}^{-1}\beta_{GY}">
</p>

where $\mathbf{B}$ is a matrix with 2 columns containing the effect sizes of the IVs on the exposure in the first column and on the mediator in the second column.
The second element of $\mathbf{\hat{\theta}_D}$ is the direct effect of the mediator on the outcome and is given by **b_my** (with corresponding **se_my** and **p_my**). Standard errors are approximated by the Delta method as in [Porcu et al. 2019](https://doi.org/10.1038/s41467-019-10936-0). If **--ld-matrix** is not enabled (default: off), then the $\mathbf{C}$ matrix is set to the identity matrix. The number of IVs included in the MVMR calculation is specified by **n_snps_med**. Among these SNPs, the number of those associated to the exposure is given by **n_snps_e**. Thus, the difference of **n_snps_med** and **n_snps_e** is the number of SNPs only associated to the mediator. Note that differences between **n_snps_tot** and **n_snps_e** can arise due to Steiger filtering: i.e. an IV with significantly larger mediator than exposure effect (not passing the **--trev** threshold &rarr; see univariable MR) is filtered out. 

**b_xm**, **se_xm** and **p_xm** are univariable MR-IVW effect estimates of the exposure on the mediator calculated on **n_xm** number of IVs.

The **--get-snp-effects** outputs effect sizes in .snps file (tab-separated text file) as follows:

|Exposure | Mediator | SNP | A1  |  A2 | beta.exp | se.exp | beta.med | se.med | beta.out | se.out |
| ------- | -------- | --- | --- | ----|--------- | ------ | -------- | ------ | -------- | ------ |
| expoprb01 | medprbA | rs144 |  A  |  G  | 0.014 | 0.0016 | 0.01 | 0.002 |  0.005 | 0.0018  |
| expoprb01 | medprbA | rs145 |  C  |  T  | 0.02  | 0.0016 | 0.01 | 0.002 | 0.006 | 0.0018 |

**--smr-wind** is window around the exposure probe within which IVs are selected.

### Notes

1) At least 3 exposure-associated IVs (**n_snps_e**) are required in the MVMR calculation. 

2) Only SNPs for which effect sizes are available for the exposure and the mediator (with a significant effect size for at least one of them) will be included in the MVMR analysis. Therefore, it is advised that the exposure and mediator BESD data files include effect sizes on every probe in the whole _cis_-window (consider using the option **--make-besd-dense** when [generating the BESD file](https://cnsgenomics.com/software/smr/#MakeaBESDfile)).

## Mediation analysis - _cis_

This analysis workflow is an extension of the _probe match_ workflow by assessing every mediator in a defined _cis_-window as potential mediator candidate. As such, this MVMR analysis can include more than one mediator. 

### Basic usage

```bash
smrivw --mediation-cis --bfile myrefdata --beqtl-summary myexposureqtl --beqtl-summary mymediatorqtl --gwas-summary mygwas.ma --out mysmr --peqtl-smr 1e-06 --pmqtl-smr 1e-06 --ld-multi-snp 0.01 --smr-wind 500 --p-expo-med 0.01 --thread-num 8
```
**--p-expo-med** defines the mediator selection p-value threshold (default: 0.01). For each potential mediator _k_ in a _cis_-window of **--smr-wind** around the exposure, a univariable MR causal effect is calculated of the exposure on the mediator (providing MR effect estimates **b_xm**, **se_xm** and **p_xm**). Only mediators with **p_xm** < **--p-expo-med** are included in the MVMR calculation.

**--out** saves the results from the MR-IVW analysis in .msmr file (tab-separated text file) as follows:

| Expo_ID   | Expo_Name   | Chr | Expo_bp | Top_Med_ID | Top_Med_Name | b_ivw_tot | se_ivw_tot | p_ivw_tot | 
| --------- | ----------- | --- | ------- | -------| ------ | -------- | ---------- | --------- |  
| expoprb01 | DNAm_prb1 | 1   | 3100    | medprbA | TranscriptA  | -0.08 | 0.01 | 1.2e-15 | 

| b_direct_top | se_direct_top| p_direct_top | b_direct_cis | se_direct_cis | p_direct_cis | 
| --------| -------- |-------- | ---- | ------| -----|
| -0.04 | 0.02 | 0.046    | -0.03  | 0.02  | 0.13 | -0.1 |

| n_snps_tot | n_snps_top | n_snps_cis | n_snps_e | num_med_cis |
| ---------- | -----------| ---------- | -------- | ----------- |
| 10 | 13 | 15 | 10 | 2 |

**Expo_ID**, **Expo_Name**, **Chr** (chromosome of exposure and mediator probe), **Expo_bp** (exposure probe base pair position), **Top_Med_ID** and **Top_Med_Name** are the identifiers and names of the exposure and top mediator (mediator with the strongest exposure-to-mediator MR effect, i.e. lowest **p_xm** value) probes with information as specified in the QTL .epi files. 

**b_ivw_tot**, **se_ivw_tot** and **p_ivw_tot** are the MR-IVW total causal effect estimates from the univariable MR (see documentation on univariable MR). The number of IVs included in this calculation is specified by **n_snps_tot**.

**b_direct_top**, **se_direct_top** and **p_direct_top** are the direct MR causal effect estimates from the MVMR calculations using only the top mediator ($\mathbf{\hat{\theta}_D}$ estimates as defined above in the _probe match_ analysis). The number of IVs included in this calculation is specified by **n_snps_top**. Analogously, **b_direct_cis**, **se_direct_cis** and **p_direct_cis** are the direct MR causal effect estimates from the MVMR calculations using all the selected mediators. The number of IVs included in this calculation is specified by **n_snps_cis**, among which **n_snps_e** are exposure-associated. The number of selected mediators is given by **num_med_cis**. 

The .msmr file is accompanied by a .medProbes.info (tab-separated text file) which contains additional mediator information as follows:

| Expo_ID | Expo_Name | Chr | Expo_bp | Med_ID | Med_Name | Med_bp | b_xm | se_xm | p_xm | n_xm |
| ---- | ----- | ---- | ---- | ---- |-------- | ------ | ---- | ----- | ---- | --- | 
| expoprb01 | DNAm_prb1 | 1   | 3100 | medprbA | TranscriptA | 3500 | 0.2 | 0.02 | 1.5e-23 | 10 | 


 | b_my | se_my | p_my | n_my |
 | ----- | ---- | ---- | ---- |
 | -0.04  | 0.02 | 0.046 | 15 |

 Here the **b_xm**, **se_xm** and **p_xm** estimates come from a univariable MR calculation of the exposure on the mediator (estimated on **n_xm** IVs) and **b_my**, **se_my** and **p_my** are the direct effects of the mediator on the outcome from the MVMR calculation (estimated on **n_my** which is equivalent to **n_snps_cis** in the .msmr file).

 An additional file (.expoProbes.info) provides technical information about the mediation status of each input exposure probe. 

### Additional options

**--uncorr-med** defines the maximum correlation among mediators and enables to conduct MVMR analyses on independent mediators. If enabled (by default this option is disabled), selected mediators (those that passed **--p-expo-med**) are clumped at the specified **--uncorr-med** threshold (any value between 0 and 1 is allowed). Correlations among the mediators are calculated based on QTL effect sizes of independent exposure and mediators IVs and priority is given to the mediator with the lowest **p_xm** value. 

The **--get-snp-effects** outputs effect sizes in a separate file for each input exposure probe (filename: <Expo_ID>.snps; tab-separated text file).

Again other options such as **--ld-matrix**, allele frequency filters, exposure/mediator probe filtering, etc. can be used.

### Notes 

 1) At least 3 exposure-associated IVs (**n_snps_e**) are required in the MVMR calculation. 
 
 2) Only SNPs for which effect sizes are available for the exposure and the mediators (with a significant effect size for at least one of them) will be included in the MVMR analysis. Therefore, it is advised that the exposure and mediator BESD data files include effect sizes on every probe in the whole _cis_-window (consider using the option **--make-besd-dense** when [generating the BESD file](https://cnsgenomics.com/software/smr/#MakeaBESDfile)). If effect sizes are missing, they can be included in the BESD file with 0 effect estimate and a SE of 1/sqrt(N) where N is the sample size. 
 
 3) This analysis can take a long time if the BESD input files are too large. Therefore it is advised to perform pre-filtering on the exposure BESD file by only including exposures with a known significant total effect.

## Mediation analysis - _trans_

Before starting: this workflow requires the mediator BESD to be in [dense BESD format](https://cnsgenomics.com/software/smr/#DataManagement) with the SNP-Probe effect size matrix being complete which can be achieved using the command **--geno-uni** when generating the BESD file. Note that in this analysis, the BESD file will never be entirely read into memory, making this pipeline suitable for very large mediator BESD files. On the contrary, the exposure BESD file only requires (and only works with) QTL effect sizes in _cis_. 

### Basic usage

```bash
smrivw --mediation-trans --bfile myrefdata --beqtl-summary myexposureqtl --beqtl-summary mymediatorqtl --gwas-summary mygwas.ma --out mysmr --peqtl-smr 1e-06 --pmqtl-smr 1e-06 --ld-multi-snp 0.01 --p-expo-med 0.001 --core-mediators mycoremed.list --mediator-qtls mymedqtls.list --incomplete-expo --num-med 10 --p-shrinkage 1e-6 --thread-num 8
```

**--core-mediators** reads a list of mediator probe IDs that will constitute the candidate mediator set. For each exposure, this list is screened to look for causally-associated mediators. Ideally these mediators have significant QTLs.

**--mediator-qtls** reads a list of SNP IDs that should be significant QTLs for at least one mediator in the _core mediator_ set. These SNPs do not have to be independent, but will be clumped during the analysis.

**--incomplete-expo** this option allows the exposure to have incomplete effect sizes in the $\mathbf{B}$ design matrix. This means that for mediator-associated IVs which might be in _trans_ of the exposure, the effect sizes in the exposure column will be set to zero. Currently, the analysis only works with this option being enabled. 

**--num-med** defines the maximum number of mediators that will be included (including the focal mediator if there is one). 

**--p-shrinkage** defines the p-value threshold at which effect sizes of mediator-associated IVs that are not significant for a given mediator are shrunk to 0. This option can be disabled by setting the value to 1.

**--out** saves the results from the MR-IVW analysis in .msmr file (tab-separated text file) as follows:

| Expo_ID   | Expo_Name  | Foc_Med_ID | Foc_Med_Name | Chr | Expo_bp | b_ivw_tot | se_ivw_tot | p_ivw_tot | 
| --------- | ----------- | --- | ------- | -------| ------ | -------- | ---------- | --------- |  
| expoprb01 | TranscriptA | medprob01    | ProteinA | 1   | 3100 | -0.08 | 0.01 | 1.2e-15 | 

| b_direct_foc | se_direct_foc| p_direct_foc | b_direct_trans | se_direct_trans | p_direct_trans | 
| --------| -------- |-------- | ---- | ------| -----|
| -0.04 | 0.02 | 0.046    | -0.03  | 0.02  | 0.13 | -0.1 |

| n_snps_tot | n_snps_foc | n_snps_trans | n_snps_e | num_med_trans |
| ---------- | -----------| ---------- | -------- | ----------- |
| 10 | 13 | 30 | 10 | 8 |

**Expo_ID**, **Expo_Name**, **Foc_Med_ID** and **Foc_Med_Name** are the identifiers and names of the exposure and focal mediator (if there is any; mediator found through probe matching as in the _probe match_ analysis) probes with information as specified in the QTL .epi files together with **Chr** (chromosome of exposure and focal mediator probe) and **Expo_bp** (exposure probe base pair position) information.

**b_ivw_tot**, **se_ivw_tot** and **p_ivw_tot** are the MR-IVW total causal effect estimates from the univariable MR (see documentation on univariable MR). The number of IVs included in this calculation is specified by **n_snps_tot**.

**b_direct_foc**, **se_direct_foc** and **p_direct_foc** are the direct MR causal effect estimates from the MVMR calculations using only the focal mediator (same as the direct effects in the _probe match_ analysis). The number of IVs included in this calculation is specified by **n_snps_foc**. Analogously, **b_direct_trans**, **se_direct_trans** and **p_direct_trans** are the direct MR causal effect estimates from the MVMR calculations using all the selected mediators (passing the **--p-expo-med** threshold). The number of IVs included in this calculation is specified by **n_snps_trans**, among which **n_snps_e** are exposure-associated. The number of selected mediators is given by **num_med_trans**. 

As in the _cis_ analysis the .msmr is accompanied by a .medProbes.info and .expoProbes.info with additional information about the selected mediators and technical information about the assessed exposure probes, respectively.

Filter on exposure probes (--extract-exposure-probe)

### Options

As in the _cis_ mediation analysis, the **--get-snp-effects** outputs effect sizes in a separate file for each input exposure probe (filename: <Expo_ID>.snps; tab-separated text file).

Again other options such as **--ld-matrix**, allele frequency filters, exposure/mediator probe filtering, etc. can be used.

### Notes

1) At least 3 exposure-associated IVs (**n_snps_e**) are required in the MVMR calculation.

2) This analysis can take a long time if many exposure probes have to be evaluated. Therefore it is advised to focus only on the exposure probes with a known significant total effect by making use of **--extract-exposure-probe**.

3) The total and direct effects through the focal mediator might slightly differ to those estimated in the _probe match_ analysis. These minor deviations can arise due to different IVs being selected, for instance because in this analysis, effect sizes for mediator-associated SNPs do not have to be available in the exposure dataset.