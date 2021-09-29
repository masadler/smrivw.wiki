# Omics-to-omics univariable MR-IVW

The omics-to-omics univariable MR-IVW command allows to calculate causal effect estimates between two molecular traits (e.g. transcript and protein levels, DNA methylation and transcript levels). The function requires QTL data of the two omics traits and a reference panel for LD estimation. So far, this analysis only works in the _cis_-region and can be run in two different ways: 1) for each outcome probe a matching probe is retrieved in the exposure probe set (if there is any) and a single MR effect estimate is calculated ("Omics-to-omics MR - probe match"), 2) for each exposure probe, effect estimates are calculated on every outcome probe located within a defined _cis_-window (default 2 Mb; "Omics-to-omics MR - _cis_").

## Omics-to-omics MR - probe match

This analysis workflow is mainly designed for matching pairs in the exposure and outcome QTL datasets such as transcript-protein pairs (the pair has to be in the same _cis_-region). The match finding works by screening the exposure probe and gene IDs (2nd and 5th column in the .epi file) and comparing them to the probe and gene ID of the assessed outcome probe. As soon as a first match is found (expo_probe equals outcome_probe, expo_probe equals outcome_name, expo_gene equals outcome_probe or expo_name equals outcome_name), an MR estimate between the pair is calculated. 

### Basic usage

```bash
smrivw --beqtl-probe-match --bfile myrefdata --beqtl-summary myexposureqtl --beqtl-summary myoutcomeqtl --out mysmr --ld-multi-snp 0.01 --thread-num 8
```

**--beqtl-summary** the first beqtl-summary is used as the exposure and the second one as the outcome QTL data

**--out** saves the results from the MR-IVW analysis in .msmr file (tab-separated text file) as follows:

| Expo_ID  | Expo_Chr  |  Expo_Name | Expo_bp | Outcome_ID | Outcome_Chr | Outcome_Name | Outcome_bp | topSNP | A1 | A2 | topSNP_chr | topSNP_bp | b_top | se_top | p_top | b_ivw | se_ivw | p_ivw | n_iv | h2cis
| ----- | --- | --- | ---- | --------|------- | ---- | ---- | ---- | ---- | ------- | ------- | ------- | ------- | ------- | ------- | ------- | ---- | ----- | ----- | ---- |
| expoprb01 |  1 | Gene1  |  3100  | outcomeprbA | 1 | ProtA | 3100 | rs120 | C| T| 1 | 3101 | -0.003 | 0.0062 | 0.63 | -0.002 | 0.005 | 0.69 | 6 | 0.05 |
| expoprb02 |  1| Gene2  |  4200 | outcomeprbB | 1 | ProtB | 4200 | rs590 | G | C| 1 | 4250 | 0.10 | 0.021 | 1.9e-6| 0.13 | 0.02 | 8.0e-11| 21 | 0.15 |

## Omics-to-omics MR - _cis_

This analysis workflow is mainly designed to test for causal relationships between DNA methylation probes and transcript levels in the _cis_-region (around a window size **smr-wind** as defined below).

### Basic usage

```bash
smrivw --beqtl-cis --bfile myrefdata --beqtl-summary myexposureqtl --beqtl-summary myoutcomeqtl --out mysmr --ld-multi-snp 0.01 --smr-wind 500 --thread-num 8
```

**--out** saves the results from the MR-IVW analysis in .msmr file (tab-separated text file) as follows:

| Expo_ID  |  Expo_Name | Chr | Expo_bp | Outcome_ID | Outcome_Name | Outcome_bp | b_ivw | se_ivw | p_ivw | n_iv |
| ----- | --- | --- | ---- | --------|------- | ---- | ---- | ---- | ---- | ------- |
| expoprb01 | DNAm_prb1  | 1 | 3100  | outcomeprbA | TranscriptA | 3800 | -0.002 | 0.005 | 0.69 | 6 |
| expoprb02 | DNAm_prb2 | 1| 4200 | outcomeprbB | TranscriptB | 3800 | 0.13 | 0.02 | 8.0e-11| 21 |

**This analysis can take a very long time**, and it is recommended to run it by chromosome or even by chromosome chunks (making use of **--extract-exposure-probe**). If the harmonization step takes too long, also split the BESD files accordingly.

## Options

In both analyses the same options as in the univariable MR can be used (**--ld-matrix**: accounting for correlated instruments, **--peqtl-smr**: maximum exposure p-value, **trev**: Steiger filter threshold, allele frequency filters). 

**--smr-wind**: in the _probe match_ analysis this is the window around the exposure probe within which IVs are selected; in the _cis_ analysis outcome probes within this window size around the exposure probe are included and IVs are included within a window of twice this size 

**--get-snp-effects**: this option currently only works in the _probe match_ analysis. The effects are saved in .snps file (tab-separated text file) as in the univariable MR.

**Input filtering**: Exposure and outcome probes can be filtered as in the [SMR analysis of two molecular traits](https://cnsgenomics.com/software/smr/#SMRanalysisoftwomoleculartraits) with e.g. **--extract-exposure-probe**, **--extract-outcome-probe**, **--exclude-exposure-probe**, **--exclude-outcome-probe**.

**Note**: The effect sizes on the outcome omics layer do not have to be significant. Therefore, when generating the outcome BESD file, all available effect sizes on every probe in the _cis_-window should be included (consider using the option **--make-besd-dense** when [generating the BESD file](https://cnsgenomics.com/software/smr/#MakeaBESDfile)). 
