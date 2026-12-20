# Demont_Audrey_MSc_thesis_2026
Audrey Demont, supervised by Sergio Rasmann and Ivan Hiltpold (2025-2026, Agroscope and UniNE, master in Biogesociences). A Master’s thesis investigating the role of faba bean root-derived compounds in the modulation of winter oilseed rape defenses and their effects on specialist herbivores.

## Overview

#### Role of faba bean root-derived compounds in the modulation of winter oilseed rape defenses and their effects on specialist herbivores

This Master’s thesis investigated whether belowground compounds of faba bean modulate the defenses of winter oilseed rape (WOR, *Brassica napus*), and whether this affects a specialist herbivore. In greenhouse experiment, WOR was grown alone, intercropped with faba bean (FB, *Vicia faba*) or treated with FB root macerates (applied once (Mx1), twice (Mx2), or four times (Mx4)) or root exudates (Ex). Soil microbial functional activity (Biolog EcoPlate™), soil properties (pH, organic C, total N), plant volatile organic compounds (VOCs), leaf glucosinolates (GLS) and plant physiological traits were measured. Effect on the herbivore were tested through an oviposition choice test and a larval growth assay with Pieris brassicae. 

study organisms
- Winter oilseed rape (WOR, *Brassica napus* L.)
- Faba bean (FB + WOR, *Vicia faba* L., winter cultivar)
- Large white butterfly (*Pieris brassicae* L.)
- Soil microbial communities 

## Script information

The code is divided into eight scripts. Each script loads the required packages and data, prepares the data frame, runs the statistical analyses and produces the figures. Treatment are coded OSR (WOR alone), FB (FB + WOR), Mx1, Mx2, Mx4 (root macerate applied 1, 2 or 4 times) and Ex (root exudates). Control pots (soil only) are excluded from the models. The R scripts read the original Excel files (.xlsx). The data are also provided as .csv files in the folder data_csv. 

- R (v. 4.6.1). 

- main R package: lme4, nmle, lmerTest, glmmTMB, vegan, DHARMa, car, emmeans, Skillings.Mack

The code is divided in eight scripts: 
- GLS_AD.R: analyses of leaf glucosinolate (GLS) concentrations at S4 and S5. Each compound is analyzed with a linear mixed model, allowing stage-specific variances when supported by a likelihood-ratio; treatment effects are tested with joint tests (BH correction) and dunnett contrasts. GLS profiles are compared among treatments with PERMANOVA. Data: Gls_R.xlsx

- VOCs_AD.R: analyses of volatile organic compound (VOC) emissions. The script fits Tweedie generalized linear models for total VOCs and for individual compounds, tests the treatment effect with likelihood-ratio tests (FDR correction across compounds) and expresses the results as emission ratios relative to WOR. Difference in VOC composition among treatment were tested with a PERMANOVA followed by pairwise comparisons. Data: Vocs_R.xlsx

- MPM_AD.R: analyses of plant physiological indices (chlorophyll, flavonols, anthocyanins, NBI) and plant growth (diameter, length) at S5, using ANOVA with Dunnett contrasts or, when assumptions were non met, Kruskal-Wallis tests followed by Dunn’s post-hoc (Holm correction). Data: MPM-100_growth.xlsx

- Ecoplate_AD.R: analyses of soil microbial functional activity (Biolog EcoPlates™) at S3, S4 and S5. The script computes the average well colour development (AWCD), the area under the AWCD curve (AUC), Shannon diversity (H’), substrate richness (S), and the relative share of the six substrate guilds. These variables are analyzed with a linear mixed models (pot as random effect), followed by Dunnett contrasts against WOR and FB + WOR and Tukey’s HSD tests among stages. Guild profiles were compared among treatments with a PERMANOVA. Data: S3_Ecoplate.xlsx; S4_Ecoplate.xlsx; S5_Ecoplate.xlsx

- pH_AD.R: analysis of soil pH at S3, S4 and S5 with a linear mixed model (pot as random effect), followed by Dunnett contrasts against WOR and FB + WOR and Tukey’s HSD tests among stages. Data: pH_R.xlsx

- CHN_AD.R: analyses of soil organic carbon, total nitrogen and C:N ratio at S3, S4 and S5,  with a  linear mixed model (pot as random effect), followed by Dunnett contrasts against WOR and FB + WOR Tukey’s HSD tests among stages. Data: CHN_R.xlsx

- Pieris_AD.R: analyses of the *Pieris brassicae* experiments. For the oviposition choice test, the number of eggs, number of clutches and mean clutch size per plant are compared among treatments with Skillings-Mack tests (cage as block), including an analysis without cage 2 and paired Wilcoxon tests. For larval growth, the script computes the per-plant slope of log mass over time and compares it among treatments with the same tests. Data: pieris_brassicae_R.xlsx

- Linking_AD.R: Spearman rank correlation between soil properties, EcoPlate, plant chemistry (VOCs, GLS), plant physiology and growth (MPM-100 indices, length, diameter) and *Pieris brassicae* performance, computed separately for each sampling stage. Data: Gls_R.xlsx; Vocs_R.xlsx; MPM-100_growth.xlsx; S3_Ecoplate.xlsx; S4_Ecoplate.xlsx; S5_Ecoplate.xlsx; pH_R.xlsx; CHN_R.xlsx;  pieris_brassicae_R.xlsx

## Data frame informations:

 
All data were collected during a greenhouse experiment conducted at Agroscope (Nyon, Switzerland) between 2025 and 2026. Winter oilseed rape was grown alone (WOR), with faba bean (FB+WOR), or treated with faba bean root macerates (Mx1, Mx2, Mx4) or root exudates (Ex); control pots contained soil only. 

### GLS.xlsx:

Leaf glucosinolate (GLS) concentrations of WOR plants at S4 and S5. Treatment (OSR (=WOR), Fb (= FB+WOR), Ex, Mx1, Mx2, Mx4,).

1. name: sample ID, coded as treatment + pot, e.g. Ex3
2. mass: dry mass of the leaf samples analysed (mg). 
3. -14: concentration of individual GLS ([µmol g⁻¹ dry mass]):  Glucoraphanin, Progoitrin_isomer, Glucoalysin, Gluco_napoleiferin, Gluconapin, Butyl_GS, Gluco_brassicanapin, Gluco_brassicin, Gluco_nasturtiin, Methoxyglucobrassicin, Neogluco_brassicin, Hydroxygluco_brassicin, Hydroxygluco_brassicin

15. time: sampling stage (levels: S4, S5)

### Vocs.xlsx:

Headspace VOC emissions of WOR plants at S3, S4 and S5. Treatment (OSR (=WOR), Fb (= FB+WOR), Ex, Mx1, Mx2, Mx4,).

1.  sample : sample ID (treatment + pot number, e.g. Ex3)
2.  treatment: treatment sample ID, coded as treatment + pot number. Treatment levels: OSR, FB, Mx1, Mx2, Mx4, Ex
3. stage: sampling stage (levels: S3, S4, S5)
4. -13: emission of individual VOCs: 1,2-Butanediol, Tujene, alpha-pinene, beta-Terpinene, sabinene, 3-carene, D-Limonene, Piperidine, Undecane, Decanal, [1,1'-Bicyclopentyl]-2-one

### S3_Ecoplate.xlsx - S4_Ecoplate.xlsx - S5_Ecoplate.xlsx

Absorbance of Biolog EcoPlate inoculated with soil suspensions sampled at S3, S4 and S5 (one file per stage). Each file contains one sheet per treatment (Control, Exudat, Fb (= FB+WOR), Mx1, Mx2, Mx4, OSR (=WOR). Each pot occupied one set of 32 wells (rows A-H x columns 1-4: 31 carbon substrates and one water blank). 

1.  plate: treatment (levels: control, Exudat, FB, Mx1, Mx2, Mx4, OSR)
2.  replicate: pot number
3. run: reading time (levels: H0-H7= 0, 24, 48, …, 168h of incubation)
4.  row: well row on the plate (levels: A-H)
5. -8: col1-col4: absorbance at at [590] nm of the wells in column 1-4 

### pH_R.xlsx

Soil pH of all pots at each sampling stage. treatment: Treatment (Control, OSR (=WOR), Fb (= FB+WOR), Ex, Mx1, Mx2, Mx4).

1. SampleID_clean: sample ID (stage_treatment + pot number, e.g. S3_Ex3)
2. Treatment: treatment (levels: OSR, FB, Mx1, Mx2, Mx4, Ex, Control)
3. Replicate: pot number
4. stage: sampling stage (levels: S1-S5; S1 and S2 were not analysed)
5. Mass: mass of soil used for the measurement (g)
6. pH: soil pH measured in water (1:5 soil:water)
7. has_CHN_match: VRAI if the sample was also analysed for C and for N, FAUX otherwise

### CHN_R.xlsx

Soil organic carbon and nitrogen measured on decarbonated samples. Treatment (Control, OSR (=WOR), Fb (= FB+WOR), Ex, Mx1, Mx2, Mx4).

1. SampleID_clean: sample ID (stage_treatment + pot number, e.g. S3_Ex3)
2. SampleID_original: sample ID as exported by the CHN analyser, e.g. Ex3-S3-deca
3. Treatment: treatment (levels: OSR, FB, Mx1, Mx2, Mx4, Ex, Control)
4. Replicate: pot number
5. Stage: sampling stage (levels: S1-S5; S1 and S2 were not analysed)
6. Date_CHN: date of the CHN analysis (dd.mm.yyyy)
7. Azote_pct: total nitrogen (%)
8. Carbone_pct: organic carbon (%)
9. CH: C:N ratio

### MPM-100_growth.xlsx

Leaf optical indices (MPM-100) and growth of WOR plants at S5. 
Treatment (OSR (=WOR), Fb (= FB+WOR), Ex, Mx1, Mx2, Mx4).

1. Treatment: plant ID (treatment + pot number, e.g. Ex3)
2. Ch1M: chlorophyll index 
3. FlvM: flavonol index
4. AnthM: anthocyanin index
5. NFI: nitrogen balance index 
6. Longueur: plant length (cm)
7. Diamètre: stem diameter (cm)

### pieris_brassicae_R.xlsx

Oviposition choice test and larval growth assay with *Pieris brassicae.*

6 cages, 3 plants per cage: OSR (=WOR), FB (= FB + WOR), Ex).

Sheet “Ponte”:

1. cage: cage number (1-6)
2. plante: Plant ID (treatment + pot number, e.g. Ex3)
3. treatment: treatment (levels: OSR, FB, Ex)
4. date: date of clutch collection
5. ponte: clutch number on the plant
6. n_oeufs: number of eggs in the clutch
7. total_treatment: total number of eggs on the plant (given once per plant)
8. eclosion: hatching date of the clutch

Sheet “Larve” (one row per plant and weighing date):

1. cage: cage (levels: C1-C6)
2. plante: plant ID
3. treatment: treatment (levels: OSR, FB, Ex)
4. date: weighing date
5. 5, 7, 9: Mass_L1, Mass_L2, Mass_L3: mass of larvae 1-3 on the plant (mg)
6. 6, 8, 10: Stade_L1, Stade_L2, Stade_L3: larval status (levels: pesee= weighed, disparue= missing, immobile= immobile, nymphosee= pupated)
