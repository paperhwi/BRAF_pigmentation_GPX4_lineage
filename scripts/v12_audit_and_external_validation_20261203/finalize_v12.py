from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
from collections import Counter
import importlib.util,json,sys

root=Path.cwd()
sys.path.insert(0,str(root/'reanalysis_20261110/.deps'))
import pandas as pd
import openpyxl
from scipy.stats import mannwhitneyu
import numpy as np

v12=root/'manuscript_update_20261203_v12'
fig=v12/'figures'
supp=v12/'supplement'
docx=root/'BRAF_Pigmentation_GPX4_Manuscript_20261203_v12.docx'
packed=root/'BRAF_Pigmentation_GPX4_Figures_v12_20261203.zip'
repo=root/'manuscript_update_20261124/github_repo_init'
s7='S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv'

tables=list((v12/'replay').glob('*.csv'))
assert len(tables)==19
for p in tables:
    a=pd.read_csv(p)
    b=pd.read_csv(repo/'results/v11_external_validation_20261203'/p.name)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=1e-10,atol=1e-12)
pd.testing.assert_frame_equal(pd.read_csv(supp/s7),pd.read_csv(v12/'s7_replay'/s7))
data=pd.read_csv(fig/'source_data/SuppFig8b_TCGA_patient_tumors.csv')
res=pd.read_csv(v12/'analysis/03c_PatientCohort_Lineage_and_BRAF_Comparisons.csv')
res=res[res.analysis=='MolGBM_Group1 vs SKCM_BRAF_V600E'].set_index('feature')
for feature in ('Pigmentation_Core5','FSP1_AIFM2_Single','Cys_GSH_Core','AXL_minus_MITF_Orig'):
    x=data.loc[data.cohort=='TCGA_MolGBM_Group1',feature].dropna()
    y=data.loc[data.cohort=='TCGA_SKCM_V600E',feature].dropna()
    assert (len(x),len(y))==(179,156)
    np.testing.assert_allclose(mannwhitneyu(x,y).pvalue,res.loc[feature,'MW_p'],rtol=1e-10,atol=0)

s9=next(supp.glob('S9*.xlsx'))
wb=openpyxl.load_workbook(s9)
sh=wb['03a_Fig1a_Within_BRAF']
fields={c.value:c.column for c in sh[1]}
status=sh.max_column+1
sh.cell(1,status,'v12_Test_Status')
sh.column_dimensions[openpyxl.utils.get_column_letter(status)].width=27
for i in range(2,sh.max_row+1):
    if min(sh.cell(i,fields[c]).value for c in ('n_a','n_b'))<3:
        sh.cell(i,status,'Descriptive only')
        for c in ('MW_p','HL_boot_CI_low','HL_boot_CI_high','HL_exact_CI_low','HL_exact_CI_high','HL_exact_coverage'):
            sh.cell(i,fields[c]).value=None
    else:
        sh.cell(i,status,'Reported test')
sh.auto_filter.ref=sh.dimensions
wb.save(s9)
man=supp/'S0_Master_Reproducibility_Manifest.json'
obj=json.loads(man.read_text(encoding='utf-8'))
obj['Revision']='v12 (2026-12-03)'
obj['S10_external_datasets']='Pan-cancer model fits, DEMETER2 RNAi, cohort-specific tumor screening and paired-expression comparisons.'
files_key='Supplement_files_S0_to_S9'
obj.pop(files_key,None)
obj['Supplement_files_S0_to_S10']=sorted(p.name for p in supp.glob('S[0-9]*_*'))
man.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

path=root/'manuscript_update_20261203_v11/code/01_build_v11_md_docx_and_zip.py'
spec=importlib.util.spec_from_file_location('v11_doc_builder',path)
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
mod.V11=v12
mod.V11_FIGS=fig
mod.V11_MD=v12/'BRAF_Pigmentation_GPX4_Manuscript_20261203_v12.md'
mod.V11_DOCX=docx
mod.build_docx()
d=mod.docx.Document(docx)
assert len(d.inline_shapes)==15
for paragraph in d.paragraphs:
    if paragraph.text.startswith('Cohort and sensitivity model counts'):
        paragraph.paragraph_format.page_break_before=True
for table in d.tables:
    for cell in table.rows[0].cells:
        for paragraph in cell.paragraphs:
            paragraph.paragraph_format.keep_with_next=True
d.save(docx)

with ZipFile(packed,'w',compression=ZIP_DEFLATED,compresslevel=6) as zf:
    for base,prefix in [(fig,''),(supp,'supplement/'),(v12/'analysis','analysis/')]:
        for p in sorted(base.rglob('*')):
            if p.is_file() and 'qa' not in p.relative_to(base).parts:
                zf.write(p,prefix+p.relative_to(base).as_posix())
with ZipFile(docx) as zf:
    h=Counter(sha256(zf.read(f)).hexdigest() for f in zf.namelist() if f.startswith('word/media/') and f.endswith('.png'))
with ZipFile(packed) as zf:
    assert zf.testzip() is None
    assert h==Counter(sha256(zf.read(f)).hexdigest() for f in zf.namelist() if f.startswith(('main/','supplementary/')) and f.endswith('.png'))
    assert len(h)==15
assert len(json.loads((fig/'manifest.json').read_text(encoding='utf-8')))==15
print(f'Verified {len(tables)} GitHub analysis tables, {len(pd.read_csv(supp/s7))} S7 rows and {len(h)} exact figure embeds.')
