from pathlib import Path
import os,shutil,subprocess,re
P=Path('plot').resolve(); S=Path('src').resolve();R=Path('pipe').resolve()
P.mkdir(exist_ok=True)
if not (P/'inputs').exists():(P/'inputs').symlink_to(R/'inputs')
for name in ['outputs','figures','scripts','scripts/inherited','outputs/figures']:(P/name).mkdir(exist_ok=True)
for name in ['tables','v8_tables']:
 if not (P/name).exists():(P/name).symlink_to(P/'outputs')
for d in [S/'tables',R/'outputs',Path('audit/tables')]:
 for f in d.glob('*.csv'):shutil.copy(f,P/'outputs')
shutil.copy(S/"tables/sequencing_batch_map.csv",P/"outputs")
os.environ.update(KPY_PIPELINE=str(P),OPENBLAS_NUM_THREADS='1')
for f in [*(R/'scripts').glob('f*.py'),*(R/'scripts/inherited').glob('*.py'),S/'scripts/make_v87_fig3.py',S/'v8_scripts/replot_run_sensitivity.py']:
 if f.name.startswith('f03'):continue
 shutil.copy(f,P/'scripts'/('inherited' if f.parent.name=='inherited' else '')/f.name)
shutil.copy(R/'scripts/f90_inherited_figures.sh',P/'scripts')
shutil.copy('style.py',P/'style.py')
shutil.copy('style.py',P/'scripts/style.py')
def run(cmd):subprocess.run(cmd,cwd=P,check=True)
run(['bash','scripts/f90_inherited_figures.sh'])
for f in sorted((P/'scripts').glob('*.py')):
 if f.name.startswith(('f03','figstyle','style')):continue
 run(['python',str(f)]+(['--outdir','figures'] if f.name.startswith('make') else []))
O=P/'outputs/figures';I=P/'outputs/inherited_figures'
mapping = [("Figure_1.png", O / "Figure_1_three_questions.png", "pipeline"),
       ("Figure_2.png", I / "Figure_2.png", "inherited V6.9"),
       ("Figure_3.png", O / "Figure_robustness_forest_v76.png", "pipeline"),
       ("Figure_4.png", I / "V6_7_Figure_6.png", "inherited V6.7"),
       ("Figure_5.png", O / "Supplementary_Figure_null_calibration_v76.png", "pipeline"),
       ("Supplementary_Figure_S1.png", I / "Supplementary_Figure_S1.png", "inherited V6.9"),
       ("Supplementary_Figure_S2.png", I / "Supplementary_Figure_S2.png", "inherited V6.5"),
       ("Supplementary_Figure_S3.png", I / "Supplementary_Figure_S3.png", "inherited V6.9"),
       ("Supplementary_Figure_S4.png", O / "Supplementary_Figure_batch_diagnostics.png", "pipeline"),
       ("Supplementary_Figure_S5.png", O / "Supplementary_Figure_pathway_gap.png", "pipeline"),
       ("Supplementary_Figure_S6.png", I / "Figure_7.png", "inherited V6.9"),
       ("Supplementary_Figure_S7.png", I / "Figure_1.png", "inherited V6.9"),
       ("Supplementary_Figure_S8.png", I / "Figure_3.png", "inherited V6.9"),
       ("Supplementary_Figure_S9.png", O / "Supplementary_Figure_comparators.png", "pipeline"),
       ("Supplementary_Figure_S10.png", I / "Figure_5.png", "inherited V6.9"),
       ("Supplementary_Figure_S11.png", O / "Supplementary_Figure_normalization_reproducibility_v77.png", "pipeline")]
for name,f,_ in mapping:
 if name!='Figure_3.png':
  if name=="Figure_4.png":f=P/"outputs/inherited_root/Kpy_V6_7/Figure_6.png"
  for ext in ['.png','.pdf']:shutil.copy(f.with_suffix(ext),(P/'figures'/name).with_suffix(ext))
