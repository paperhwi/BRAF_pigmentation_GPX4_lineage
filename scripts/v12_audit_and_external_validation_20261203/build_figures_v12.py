from pathlib import Path
import json
import shutil
import sys
from zipfile import ZipFile

ROOT = Path.cwd()
sys.path.insert(0, str(ROOT / 'reanalysis_20261110/.deps'))
V12 = ROOT / 'manuscript_update_20261203_v12'
FIG = V12 / 'figures'
BASE = ROOT / 'manuscript_update_20261201_v10'
COMP = ROOT / 'manuscript_update_20261203_complement'
SUPP = V12 / 'supplement'
SUPP.mkdir(exist_ok=True)

with ZipFile(ROOT/'BRAF_Pigmentation_GPX4_Figures_v11_20261203.zip') as archive:
    for name in archive.namelist():
        path = FIG / name
        assert path.resolve().is_relative_to(FIG.resolve())
        if not name.endswith('/'):
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(archive.read(name))

manifest_path=FIG/'manifest.json'
manifest={e['id']:e for e in json.loads(manifest_path.read_text(encoding='utf-8'))}
baseline_manifest={e['id']:e for e in json.loads((BASE/'figures/manifest.json').read_text(encoding='utf-8'))}
for fig_id, folder in [('Fig7','main'), ('SuppFig5','supplementary')]:
    entry=baseline_manifest[fig_id]
    for p in (BASE/'figures'/folder).glob(fig_id+'_*.???'):
        shutil.copyfile(p,FIG/folder/p.name)
    for name in entry['source_data']:
        shutil.copyfile(BASE/'figures'/name,FIG/name)
    manifest[fig_id]=entry
shutil.copytree(BASE/'supplement',SUPP,dirs_exist_ok=True)

path=ROOT/'manuscript_update_20261203/code/01_build_v10_figures_and_zip.py'
code=path.read_text(encoding='utf-8').replace('V10 = ROOT / "manuscript_update_20261203"','V10 = ROOT / "manuscript_update_20261203_v12"')
code=code.replace('HGAG','glioma')
env={'__name__':'v12_figures','__file__':str(path)}
exec(compile(code,str(path),'exec'),env)
env['apply_f4p_physical_style']()
for func in ('build_fig2','build_fig4','build_supp3'):
    env[func]()
for e in env['MANIFEST']:
    manifest[e['id']]=e

analysis=V12/'analysis'
analysis.mkdir(exist_ok=True)
for p in sorted((V12/'replay').glob('0[12]*.csv')):
    shutil.copyfile(p,analysis/p.name)
for p in sorted((V12/'patient').glob('03*.csv')):
    shutil.copyfile(p,analysis/p.name)
import pandas as pd
for path in analysis.glob('0[12]*Within*Lineage*.csv'):
    df=pd.read_csv(path)
    pcol=next((c for c in ('MW_p','MW_p_V600E_vs_nonV600E') if c in df),None)
    if pcol and 'note' in df:
        df.loc[df[pcol].isna(),'note']='n<3 in at least one group; descriptive only'
        df.to_csv(path,index=False)

path=COMP/'code/04_build_complement_figures_and_workbook.py'
code=path.read_text(encoding='utf-8')
code=code.replace('AN_OUT = COMP_DIR / "analysis"','AN_OUT = ROOT / "manuscript_update_20261203_v12/analysis"')
code=code.replace('FIG_OUT = COMP_DIR / "figures"','FIG_OUT = ROOT / "manuscript_update_20261203_v12/figures/supplementary"')
code=code.replace('SRC_OUT = FIG_OUT / "source_data"','SRC_OUT = FIG_OUT.parent / "source_data"')
code=code.replace('XLSX_OUT = ROOT / "Supplementary_External_Validation_PanCancer_RNAi_TCGA_CPTAC_GLASS_20261203.xlsx"',
    'XLSX_OUT = ROOT / "manuscript_update_20261203_v12/supplement/S10_External_Validation_PanCancer_RNAi_TCGA_CPTAC_GLASS.xlsx"')
code=code.replace('va = g1_nv[col].dropna().to_numpy()','va = tcga_g1[col].dropna().to_numpy()')
code=code.replace('Within BRAF V600E only: lineage divergence (n = 74 total)', 'V600E models by lineage (74 total; 70 shown)')
code=code.replace('Pan-cancer GPX4 sensitivity: lineage vs BRAF V600E','Pan-cancer dependency and drug-response models')
code=code.replace('Thyroid vs Bowel P = 4.6e-4; CNS vs Bowel P = 0.022','Nominal P: Thyroid vs Bowel 4.6e-4; CNS vs Bowel .022')
code=code.replace('0.0001%–0.34%', '0.0001–0.34 percentage points')
code=code.replace('ax.text(0.03, 0.04, "Co-dependencies (Mol. GBM < Mel):','ax.text(0.54, 0.04, "Stronger RNAi dependency in Group 1:')
code=code.replace('a   All human DepMap & HGAG BRAF V600E glioma models','a   DepMap CNS/Brain models and reference cohorts')
code=code.replace('    cols_a = [GLI, GLI, GLI2, TEAL, GREY, SVIO, SVIO, SVIO, INK, MEL]', '''    selected = [0, 1, 2, 3, 4, 8, 9]
    treatment_text = "Separate treatment baselines (log2[CPM + 1])\u005cn" + "  ".join(
        f"{name.split(chr(10))[0]} {val:.2f}" for name, val in zip(labels_a[5:8], vals_a[5:8]))
    ax.text(0, -0.26, treatment_text, transform=ax.transAxes, fontsize=7, linespacing=1.4)
    labels_a = [labels_a[i] for i in selected]
    vals_a = [vals_a[i] for i in selected]
    cols_a = [GLI, GLI, GLI2, TEAL, GREY, INK, MEL]''')
code=code.replace('Pigmentation core (5) baseline (log2[TPM/CPM + 1])','Pigmentation core (5) baseline (log2[TPM + 1])')
code=code.replace('census_v6.to_csv(SRC_OUT / "SuppFig8a_V600E_glioma_census.csv", index=False)', '''census_v6.to_csv(SRC_OUT / "SuppFig8a_V600E_glioma_census.csv", index=False)
    treat_base.to_csv(SRC_OUT / "SuppFig8a_Treatment_Native_Baseline.csv", index=False)''')
code=code.replace('    g1_nv = tcga_g1[~tcga_g1["BRAF_V600E"]]\n','')
code=code.replace('    ax.set_title("d   WHO 2021 CNS5 3-group parity across patient cohorts"', '    ax.set_title("d   CNS5-informed screening groups by tumor cohort"')
code=code.replace('Group 2: IDH-wt/H3-wt unconfirmed','Group 2: Unconfirmed')
code=code.replace('Group 3: Non-GBM (IDH/H3-mut/ped)','Group 3: Exclusion criteria met')
code=code.replace('GLASS Mol. GBM vs Grp 3: AXL−MITF +1.49 (P = 3.1e-4); Lys. CLEAR P = 0.023','GLASS: AXL−MITF HL +1.49 (nominal P=.00031); CLEAR P=.023')
code=code.replace('Applied identically across DepMap, DEMETER2, TCGA, CPTAC-GBM, GLASS','Cell-line membership is reused in DEMETER2. Patient groups use study-specific screening evidence.')
code=code.replace('Excluded globally from all analyses','Excluded as an outcome observation; retained in fixed RNA reference')
code=code.replace('Enforced across all Pan-cancer OLS, DEMETER2, and patient cohorts','One specimen per patient in tumor comparisons; model-level screens and separately reported donor-clustered or donor-median estimates.')
code=code.replace('Enforced identically across all V600E glioma sub-analyses','Applied to pairwise model/tumor tests when either group had fewer than three observations.')
code=code.replace('("03e_CPTAC_mRNA_Prot_Conc", "03e_CPTAC_mRNA_vs_Proteomics_Concordance.csv"),','("03e_CPTAC_mRNA_Prot_Conc", "03e_CPTAC_mRNA_vs_Proteomics_Concordance.csv"),\n        ("03f_Selected_Specimens", "03f_Selected_Patient_Specimens.csv"),')
env={'__name__':'v12_comp','__file__':str(path)}
exec(compile(code,str(path),'exec'),env)
env['build_suppfig7']()
env['build_suppfig8']()
env['build_workbook']()
manifest['SuppFig8']['source_data'].append('source_data/SuppFig8a_Treatment_Native_Baseline.csv')
manifest_path.write_text(json.dumps(list(manifest.values()),indent=2),encoding='utf-8')
