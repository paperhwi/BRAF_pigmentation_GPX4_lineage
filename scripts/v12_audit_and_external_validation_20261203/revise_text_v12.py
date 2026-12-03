from pathlib import Path
import re
import sys

root=Path.cwd()
sys.path.insert(0,str(root/'reanalysis_20261110/.deps'))
import pandas as pd
from scipy.stats import mannwhitneyu

out=root/'manuscript_update_20261203_v12'
old=(root/'manuscript_update_20261201_v10/BRAF_Pigmentation_GPX4_Manuscript_20261201_v10.md').read_text(encoding='utf-8')
v11=(root/'manuscript_update_20261203_v11/BRAF_Pigmentation_GPX4_Manuscript_20261203_v11.md').read_text(encoding='utf-8').splitlines()
new=old

def line(prefix, content):
    global new
    matches=[x for x in new.splitlines() if x.startswith(prefix)]
    assert len(matches)==1,prefix
    new=new.replace(matches[0],content)

def old_line(prefix):
    return next(x for x in v11 if x.startswith(prefix))

new=new.replace('*NMC-G1*, −1.250', '*NMC-G1*, −1.632')
new=new.replace('0 other-*BRAF*, 53 sequenced no-call; *P* = 0.461, Hodges–Lehmann shift +0.335, exact 95% rank CI −0.411 to +1.808; donor-median *P* = 0.419 across 2 versus 51 donors; Fig. 1a','0 other-*BRAF*, 53 no-call. We show the two V600E observations descriptively in Fig. 1a')
new=new.replace(' (Group 1 *n* = 2 versus 47, *P* = 0.435;', ' (Group 1 *n* = 2 versus 47, descriptive only;')
new=new.replace('Group 1 + Group 2 *n* = 1 versus 66, *P* = 0.388','Group 1 + Group 2 *n* = 1 versus 66, descriptive only')
new=new.replace('exact pairwise range −0.651 to +0.527, exact *P* = 1.000','pairwise range −0.651 to +0.527, descriptive only')
new=new.replace('3 versus 1, −1.191 versus −0.981, exact *P* = 1.000','3 versus 1, −1.191 versus −0.981, descriptive only')
new=new.replace('Because normal-approximation 80%-power minimum detectable mean shifts were','Among the exploratory comparisons, the normal-approximation 80%-power minimum detectable mean shifts were')
new=new.replace(', these null allelic comparisons—particularly in sparse V600E and other-*BRAF* glioma—are imprecise and do not establish allelic equivalence.','. The sparse glioma allele comparisons have substantial uncertainty.')
new=new.replace('results were concordant in Group 1 + Group 2 combined','the Mann–Whitney test yielded no detected difference in Group 1 + Group 2 combined')
new=new.replace('Group contrasts used two-sided Mann–Whitney tests', 'Group contrasts used two-sided Mann–Whitney tests when each allelic stratum had at least three observations')
legend1=old_line('**Fig. 1 |').replace('WHO 2021 Molecular GBM','the WHO CNS5-informed molecular screening cohort').replace('Molecular GBM [WHO 2021 Group 1]', 'Group 1').replace('is excluded here not because of missing RNA-seq [which is present], but because DepMap 24Q4 lacks DNA somatic mutation profiling', 'has RNA-seq and was excluded here because DepMap 24Q4 lacks DNA somatic mutation profiling')
line('**Fig. 1 |',legend1)
line('**Fig. 4 |',old_line('**Fig. 4 |').replace('HGAG','glioma'))

pan='''## Pan-cancer associations and external perturbation and tumor datasets

We examined the contribution of recorded *BRAF* V600E and OncoTree lineage separately from the sparse Group 1 V600E comparison (Supplementary Figs. 7–8 and Supplementary Manifest `S10`). In 1,177 measured DepMap models after excluding *LN-464*, V600E alone explained 0.87% of the in-sample variance in *GPX4* Chronos and lineage explained 23.95%. Adding V600E to lineage changed *R*² from 0.239478 to 0.239479 (nominal *P* = .965). Adding V600E to lineage plus screen library gave Δ*R*² = 0.000050 (donor-clustered *P* = .743). Among the 74 V600E models, an OLS fit using lineage explained 32.5% of in-sample variance (nominal *F*-test *P* = .00341). The Kruskal–Wallis test used seven lineages with at least two models (*n* = 70, *P* = .00515). Nominal Thyroid versus Bowel and CNS/Brain versus Bowel Mann–Whitney *P* values were 4.58 × 10⁻⁴ and .0220, respectively. CTRPv2 lineage models explained 17.56–27.65% of AUC variance across four probes, compared with 0.29–0.88% for V600E alone. Adding V600E to lineage improved in-sample fit by 0.08–0.20 percentage points (donor-clustered *P* = .139–.403). Supplementary Fig. 8a shows the five DepMap 24Q4 CNS/Brain models with recorded V600E after excluding *LN-464*. Their pigmentation-core scores ranged from 0.360 to 0.825 on the DepMap TPM-derived scale. The three glioma treatment models had baseline scores ranging from 0.146 to 0.541 on their study-native CPM-derived scale.

In DEMETER2 Combined RNAi<sup>33</sup>, 711 mapped models remained after excluding *LN-464* and 704 entered the pan-cancer fit (51 V600E). Lineage explained 11.31% of *GPX4* RNAi variance and V600E alone explained 0.92% (added Δ*R*² = 0.00341, nominal donor-clustered *P* = .0337). In 32 expression-matched melanoma models, *GPX4* RNAi correlated with pigmentation core (*ρ* = +.429, nominal *P* = .0144) and *AXL* − *MITF* (*ρ* = −.503, *P* = .00338). Group 1 and melanoma medians were −.294 (*n* = 33) and −.101 (*n* = 44), with substantial uncertainty around the pooled contrast (Mann–Whitney *P* = .126; Hodges–Lehmann shift −.135, bootstrap 95% CI −.291 to +.041). Low-score melanoma had median −.401 (*n* = 12, *P* = .336 versus Group 1) and high-score melanoma had median −.064 (*n* = 20, nominal *P* = .0297 versus Group 1 and .0134 versus low-score melanoma). Group 1 showed stronger *SLC7A11* and *AIFM2* RNAi dependency (nominal *P* = .00308 and 6.94 × 10⁻⁵). These contrasts extend the melanoma state association across functional platforms. The pooled GPX4 lineage effect and the defense-gene profiles differed across CRISPR and RNAi (Supplementary Fig. 7c,d).'''

comp=pd.read_csv(out/'patient/03c_PatientCohort_Lineage_and_BRAF_Comparisons.csv')
window=comp.loc[comp.analysis.eq('MolGBM_Group1_StrictAdult vs SKCM_BRAF_V600E')].set_index('feature')
focus=['Pigmentation_Core5','FSP1_AIFM2_Single','Cys_GSH_Core','AXL_minus_MITF_Orig']
assert all(window.loc[focus,'n_a']==138) and all(window.loc[focus,'n_b']==156)
pmax=window.loc[focus,'MW_p'].max()
mantissa, exp=f'{pmax:.3e}'.split('e')
short=str(round(float(mantissa),2))+' × 10'+str(int(exp)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
clinical=f'''We used TCGA, CPTAC-GBM and GLASS tumor profiles for expression-level comparisons<sup>34–37</sup>. The molecular screening groups were assigned using cohort-specific annotations and genomic data. In TCGA diffuse glioma (1,099 patients), Group 1 contained 359 patients, of whom 179 had RNA scores and 138 had RNA scores and documented adult age. CPTAC-GBM contributed 99 patients (70 in Group 1). GLASS contributed 222 patients, of whom 43 had RNA scores. The TCGA comparison of 179 Group 1 gliomas with 156 V600E melanoma tumors showed different median scores for pigmentation core (1.80 versus 12.25, nominal *P* = 6.35 × 10⁻⁵³), *AIFM2* (7.64 versus 8.93, *P* = 1.30 × 10⁻⁴³), Cys/GSH core (10.04 versus 9.36, *P* = 1.44 × 10⁻³³) and *AXL* − *MITF* (6.46 versus −3.34, *P* = 3.87 × 10⁻⁴⁸). Restricting glioma to the 138 age-verified Group 1 patients with the same 156 melanoma comparators preserved direction for all four measures (maximum nominal *P* = {short}). Two RNA-profiled Group 1 gliomas had recorded V600E. Their pigmentation scores were 2.32 and 1.33, and the first lacked recorded age. The comparison reflects bulk expression and differing specimen composition. Among RNA-profiled tumors, 178/179 Group 1 gliomas were primary and 364/440 melanomas were metastatic.

In the 70 CPTAC-GBM Group 1 tumors, mRNA and MS protein scores correlated for lysosome core (*ρ* = +.810, nominal *P* = 2.22 × 10⁻¹⁷), CLEAR lysosome (+.716), and *AIFM2* (+.629), among other features. Individual *GPX4* mRNA and protein measures showed weaker concordance (*ρ* = +.227, *P* = .0584). Proteomic coverage was three of four lysosome-core proteins and 27 of 28 CLEAR proteins. In GLASS, 12 primary Group 1 specimens with RNA scores had higher *AXL* − *MITF* (median 3.12 versus 1.45, nominal *P* = 3.08 × 10⁻⁴) and CLEAR lysosome (5.42 versus 5.01, *P* = .0226) than 12 primary Group 3 specimens with recorded *IDH* mutation. These tumor data describe expression and protein abundance.'''.replace('tumor data describe expression and protein abundance.', 'tumor data describe expression and protein abundance. Functional evidence for *GPX4* dependency comes from the cell-line perturbation assays.')

methods='''## Pan-cancer models and external datasets

Pan-cancer OLS modeled *GPX4* Chronos, CTRPv2 AUC or DEMETER2 RNAi as a function of recorded V600E, OncoTree lineage, or both. Reported *R*² values are in-sample. The main DepMap fit also included a screen-library sensitivity. Donor clustering was used for the specified V600E coefficients and donor-median comparisons were reported separately. Within-V600E lineage OLS used all available lineages. The Kruskal–Wallis test required at least two observations per lineage and the pairwise allelic comparisons required at least three per stratum. DEMETER2 Combined RNAi<sup>33</sup> was mapped to DepMap ModelID and analyzed using the same cell-line Group 1 membership and exploratory pigmentation cutoffs as CRISPR.

Public tumor data were retrieved from cBioPortal<sup>34</sup> for `gbm_tcga_pan_can_atlas_2018`, `lgg_tcga_pan_can_atlas_2018`, `skcm_tcga_pan_can_atlas_2018`<sup>35</sup>, `gbm_cptac_2021`<sup>36</sup> and `difg_glass_2019`<sup>37</sup>. One sample per patient was retained. TCGA glioma and GLASS prioritized RNA availability and then primary status. TCGA-SKCM prioritized RNA availability and then primary status among recorded sample types, retaining specimens with known age ≥18 or unrecorded age. CPTAC used the first available sample per patient in the study table. The selected specimen IDs and annotations are in `S10`.

The tumor screening rule excluded recorded age <18, qualifying *IDH* or *H3* calls, or *1p/19q* codeletion (Group 3). Group 1 required sequencing or clinical *IDH* evidence and at least one available qualifying marker after exclusions. These were an annotated *TERT* promoter/5′ flank event, *EGFR* GISTIC +2 where available, or gains of both 7p and 7q with losses of both 10p and 10q. In CPTAC, the arm-level proxy used median chromosome 7 probe log₂ CNA >0.25 and chromosome 10 <−0.25. Unrecorded age was permitted in the primary tumor screening group. The strict-adult sensitivity required documented age ≥18. Remaining unconfirmed cases formed Group 2. This screening assignment used available cohort evidence, with variable sequencing coverage. Histology-inclusive results are presented separately in `S10`.

Expression scores averaged available genes from the fixed `S2` sets within each assay. TCGA RSEMv2 and CPTAC RNA used log₂(x + 1) for nonnegative expression. GLASS used log₂(x + 1) when the maximum retrieved expression exceeded 50. CPTAC used supplied MS abundance values. The pathology sensitivity excluded recorded review FAIL and downstream exclusion YES. Cross-platform concordance within CPTAC used Spearman correlations of RNA and protein scores across paired tumors, with assay-specific gene coverage reported. Cross-study analyses used separate scales outside the harmonized TCGA comparison. Reported external comparison *P* values are nominal unless indicated otherwise.'''

new=new.replace('\n# Methods\n','\n'+pan+'\n\n'+clinical+'\n\n# Methods\n')
new=new.replace('## Data and code availability',methods+'\n\n## Data and code availability')
new=new.replace('All datasets are publicly available under DepMap Public 24Q4', 'External inputs included DEMETER2 Combined RNAi (https://doi.org/10.6084/m9.figshare.6025238.v6) and the five cBioPortal studies above. The associated outputs are in Supplementary Manifest `S10`. Other datasets are publicly available under DepMap Public 24Q4')
new=new.replace('v10 revision scripts, and figure source data (`Supplementary Manifest S0–S9`)', 'external analysis tables and figure source data (`Supplementary Manifest S0–S10`)')
refs='\n'.join(re.sub(r'^\d+\.',f'{i}.',old_line(str(i-3)+'. ')) for i in range(33,38))
new=new.replace('# Figure legends',refs+'\n\n# Figure legends')
ext7=old_line('**Supplementary Fig. 7 |').replace('orthogonal DEMETER2 RNAi validation','DEMETER2 RNAi').replace('Thyroid versus Bowel *P*','nominal Thyroid versus Bowel *P*').replace('alongside stronger Group 1 Mol. GBM RNAi co-dependencies','alongside stronger Group 1 RNAi dependency')
ext7=ext7.replace('**b**, Strictly within the 74','**b**, Within the 74').replace('across lineages with *n* ≥ 2','with points shown for lineages with *n* ≥ 2').replace('where lineage accounts','where the OLS fit using all 74 models accounts')
ext8='''**Supplementary Fig. 8 | Baseline expression in BRAF V600E models and tumor cohorts.** **a**, Basal pigmentation core in five V600E DepMap CNS/Brain models after excluding *LN-464*, with non-V600E Group 1 and melanoma V600E reference medians on the same TPM-derived scale. The three treatment-model baselines are annotated separately in native CPM units. **b**, TCGA PanCan Atlas log₂(RSEM + 1) comparisons between the full Group 1 boxplot (*n* = 179, including two V600E tumors marked with diamonds) and V600E melanoma (*n* = 156). The displayed two-sided Mann–Whitney *P* values use these same 179 and 156 tumors. One highlighted glioma lacks recorded age. Specimen composition is described in Results. **c**, Spearman correlations between paired mRNA and mass-spectrometry protein scores in 70 CPTAC-GBM Group 1 tumors, using available genes for each assay. **d**, Study-specific WHO CNS5-informed screening groups among 1,099 TCGA diffuse glioma, 99 CPTAC-GBM and 222 GLASS patients. The GLASS RNA comparison used 12 primary Group 1 specimens and 12 primary *IDH*-mutant Group 3 specimens. The displayed GLASS *P* values are nominal.'''
new=new.replace('\n# Figures\n','\n'+ext7+'\n\n'+ext8+'\n\n# Figures\n')
new+='\n\n'+ '\n'.join(v11[270:]).replace('orthogonal DEMETER2 RNAi validation','DEMETER2 RNAi').replace('Complete human *BRAF* V600E glioma model census and external WHO 2021 CNS5 patient tumor validation across TCGA, CPTAC-GBM, and GLASS','Baseline expression in *BRAF* V600E models and tumor cohorts')+'\n'
assert new.count('![')==15
md=out/'BRAF_Pigmentation_GPX4_Manuscript_20261203_v12.md'
md.write_text(new,encoding='utf-8')
print('Wrote',md.name, 'strict adult maximum nominal P',pmax)
