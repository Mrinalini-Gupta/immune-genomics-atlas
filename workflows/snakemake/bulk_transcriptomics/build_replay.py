#!/usr/bin/env python3
"""Build (or execute a stage of) a local GSE89408 statistical replay DAG.
Run the downloaded file from the repository root using iga-snakemake Python.
The initial invocation performs a dry run only. No original results are replaced.
"""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

STAGES = {
    'audit': ('gse89408-cohort-v1/identity_repair_v2', 'cohort_matrix_audit_completed', ['audit_cohort_v2.py'], []),
    'eda': ('gse89408-cohort-eda-v1', 'cohort_exploratory_analysis_completed', ['cohort_eda.R'], ['audit']),
    'primary': ('gse89408-cohort-de.Zx5zna', 'primary_edger_analysis_passed', ['edger_primary.R'], ['eda']),
    'secondary': ('gse89408-secondary-de.aJzLEH', 'secondary_edger_analysis_passed', ['edger_secondary.R'], ['eda', 'primary']),
    'voom': ('gse89408-voom.988ESM', 'limma_voom_analysis_passed', ['limma_voom.R'], ['primary']),
    'deseq2': ('gse89408-deseq2.6hnxyk', 'deseq2_three_method_analysis_passed', ['deseq2_analysis.R'], ['primary', 'secondary', 'voom']),
    'annotation': ('gse89408-annotation.DT8rVK', 'provisional_annotation_audit_completed', ['audit_annotation.py'], ['deseq2', 'eda']),
    'historical': ('gse89408-historical-annotation.kO0NKd', 'historical_annotation_reconciliation_completed', ['reconcile_annotations.py'], ['annotation']),
    'ora': ('gse89408-pathway-ora.jZNYLH', 'functional_pathway_ora_passed', ['prepare_enrichment.py', 'enrichment.R'], ['historical', 'primary', 'secondary', 'deseq2']),
    'gsea': ('gse89408-gsea.hHNyJR', 'ranked_gene_set_enrichment_passed', ['run_gsea.R', 'validate_gsea.py'], ['historical', 'primary', 'voom', 'ora']),
    'integration': ('gse89408-integrated-pathways.KnwFEL', 'integrated_pathway_evidence_passed', ['integrate_pathways.py', 'publication_figures.R', 'publication_figures.original.R', 'validate_integration.py'], ['gsea', 'historical', 'primary', 'ora']),
}
REQUIRED = {
    'audit': ['sample_column_audit.tsv', 'matrix_audit.json', 'matrix_header.json', 'unmatched_columns.json'],
    'eda': ['results/cohort_eda.rds', 'results/library_qc.tsv', 'results/feature_identifier_inventory.tsv', 'results/pca_scores.tsv', 'results/candidate_design_summary.tsv'],
    'primary': ['results/primary_model_inputs.rds', 'results/primary_edger_fit.rds', 'results/model_summary.tsv', 'results/sensitivity_summary.tsv'] + [f'results/{n}_results.tsv' for n in ['M01_primary', 'M02_unadjusted', 'M03_no_extreme_composition', 'M04_common_age_range', 'M05_alternative_TMM']],
    'secondary': ['results/secondary_model_summary.tsv', 'results/integrated_secondary_evidence.tsv', 'results/integration_summary.tsv'],
    'voom': ['results/limma_voom_results.tsv', 'results/cross_method_comparison.tsv', 'results/cross_method_summary.tsv', 'results/limma_voom_fit.rds'],
    'deseq2': ['results/deseq2_results.tsv', 'results/three_method_comparison.tsv', 'results/three_method_summary.tsv', 'results/rounding_audit.tsv', 'results/deseq2_fit.rds'],
    'annotation': ['all_feature_annotation.tsv', 'annotated_three_method_evidence.tsv', 'annotation_coverage.tsv'],
    'historical': ['historical_reconciliation.tsv', 'reconciled_expression_atlas.tsv', 'annotation_coverage.tsv'],
    'ora': ['results/pathway_memberships.tsv', 'results/background_coverage.tsv', 'results/enrichment_test_inputs.tsv', 'results/all_enrichment_results.tsv', 'results/enrichment_summary.tsv', 'reference_provenance.json'],
    'gsea': ['rank_inputs.tsv', 'results/GSEA_summary.tsv'] + [f'results/{tier}_{db}_{method}_results.tsv' for tier, method in [('strict','edgeR'),('expanded','edgeR'),('strict','voom')] for db in ['GO_BP','Reactome']],
    'integration': ['results/pathway_integration_summary.tsv', 'results/all_pathway_evidence.tsv', 'results/robust_GSEA_pathways.tsv', 'results/ORA_GSEA_supported_pathways.tsv', 'results/leading_edge_expression_candidates.tsv', 'results/heatmap_selected_genes.tsv', 'results/selected_gene_logCPM.tsv', 'results/selected_gene_zscores.tsv', 'integration_counts.json'],
}
# Populated from the SHA256 records in the supplied source bundle.
SOURCE_HASHES = {'scratch/gse89408-annotation.DT8rVK/audit_annotation.py': 'dedf7375a948f601831b5d590e43f39aeea06f0103967794276e5edd85116267',
 'scratch/gse89408-cohort-de.Zx5zna/edger_primary.R': '9fd6cdd26c1a12f729c6af9c69802d933a539e02e1d8479bfd2b2e9884b97510',
 'scratch/gse89408-cohort-eda-v1/cohort_eda.R': '44dc3b221fdc9f969dc9f0499fe4cd37fbb8f727ac1ec6cb7b95dc8621f0c933',
 'scratch/gse89408-cohort-v1/audit_cohort.py': '228e0b68b52db136c75afad28271f063c06652a6c5a09c8d7ec2d6739ea05a96',
 'scratch/gse89408-cohort-v1/identity_repair_v2/audit_cohort_v2.py': '7106083ea693bf99ff5f7f47b168957140018a0eaab5947d9bc1cc974b0123ef',
 'scratch/gse89408-cohort-v1/verify_upstream.py': '26444f5edd98930837329cf9f720c2f435528b100dd746cd83432ddce90fe49b',
 'scratch/gse89408-deseq2.6hnxyk/deseq2_analysis.R': 'b193683e672eb01defbd8a789444368fc2157eef07d096a21a069ec8ed7007cb',
 'scratch/gse89408-deseq2.6hnxyk/deseq2_analysis.original.R': 'a6bad26b7caa023583ff571c681bf9b6951c0d0918cce783d46328fae5cdfea7',
 'scratch/gse89408-gsea.hHNyJR/run_gsea.R': '05832ad62c359cd2b0f79711ab04452418ff011d2c7c62c155117c012e57163e',
 'scratch/gse89408-gsea.hHNyJR/validate_gsea.py': '02740f2e172a88b6960222ecc09cabd3aa0dd1e8dc8d821c64d2b941759cca9e',
 'scratch/gse89408-historical-annotation.kO0NKd/reconcile_annotations.py': '8347567f86e7d3773b565f66b21f091484944e4268cbe8f3a2e10881e52bb6de',
 'scratch/gse89408-integrated-pathways.KnwFEL/integrate_pathways.py': '1a46607b6469a54eb41721a40376edabba5711d3619dc3b63e4682df023189b0',
 'scratch/gse89408-integrated-pathways.KnwFEL/publication_figures.R': '1da3ba79142f4dcc4766e4f4685904a83853f346b209fa9fe07beff599e10d69',
 'scratch/gse89408-integrated-pathways.KnwFEL/publication_figures.original.R': '79b10f6e72178d537c85f6fccc9ed5b2bdd4d820e352b9e07c4043b23eab18fa',
 'scratch/gse89408-integrated-pathways.KnwFEL/validate_integration.py': 'd84d13d5d255ca5981dabc58243d7965e7815318f2c377645aa04576f7816cbd',
 'scratch/gse89408-pathway-ora.jZNYLH/enrichment.R': '9087097e6cd0028643da6ef2da756835d6ace8aed1f45d5553befc7ee7779f00',
 'scratch/gse89408-pathway-ora.jZNYLH/prepare_enrichment.py': '3124330b02abf9d14724f53f08067ac4027ed5683427e3707271c2f05e3ec29e',
 'scratch/gse89408-secondary-de.aJzLEH/edger_secondary.R': 'c4e63e10fb1c91d281ea83a7366d917cb89b46e304c408d3c582e5cb570ee349',
 'scratch/gse89408-voom.988ESM/limma_voom.R': 'a5de3317b793414f0c649588d7a94aa4f9d76abc60829a96b9aa24193d04b50b',
 'scratch/gse89408-voom.988ESM/limma_voom.original.R': '6a1bebea5c061017d63c52f1ca5fac16b5629d5421fcd82adf17f081adb43c0d'}

def digest(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def load(p):
    return json.loads(Path(p).read_text())

def save(p, x):
    Path(p).write_text(json.dumps(x, indent=2, sort_keys=True) + '\n')

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def check(p, sha):
    require(Path(p).is_file(), f'Missing: {p}')
    require(digest(p) == sha, f'Checksum mismatch: {p}')

def report_path(d, stage):
    return d / ('matrix_audit.json' if stage == 'audit' else 'validation.json')

def verify_report(d, stage, replay=False):
    p = d / 'validation.json' if replay else report_path(d, stage)
    r = load(p)
    require(r['status'] == STAGES[stage][1], f'Unexpected checkpoint: {p}')
    if stage == 'audit':
        require(r.get('basic_matrix_audit_passed') is True, 'Matrix audit did not pass')
    hashes = r.get('output_sha256', {})
    require(bool(hashes) or (stage == 'audit' and not replay), f'No checksums: {p}')
    for name, sha in hashes.items():
        check(d / name, sha)
    if replay:
        require(r.get('replay_comparison_passed') is True, f'No replay gate: {p}')
    return r

def rows(p):
    with Path(p).open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def explicit_packages(text):
    return sorted(line.strip().split('#', 1)[0] for line in text.splitlines() if line.strip() and not line.startswith(('#', '@')))

def locate_reference(root, name, sha):
    # Limit discovery to reference data. No downloads or mutable remote lookups.
    matches = [p for p in (root / 'data/raw').rglob(name) if p.is_file() and digest(p) == sha]
    require(len(matches) == 1, f'Expected one checksum-matched reference {name}; found {matches}')
    return matches[0].resolve()

def bootstrap():
    root = Path.cwd().resolve()
    require((root/'scripts/validate_repository.py').is_file(), 'Run from immune-genomics-atlas root')
    require(sys.version_info >= (3,12), 'Use iga-snakemake Python 3.12')
    require(not subprocess.check_output(['git','status','--porcelain'],cwd=root).strip(), 'Repository must be clean')
    snake = shutil.which('snakemake')
    require(snake is not None, 'Snakemake not found in active environment')
    require(subprocess.check_output([snake,'--version'],text=True).strip() == '9.27.1', 'Unexpected Snakemake version')
    native_r = Path('/usr/local/bin/Rscript')
    require(native_r.is_file(), f'Native Rscript not found: {native_r}')
    require('4.6.0' in subprocess.check_output([str(native_r),'--version'],stderr=subprocess.STDOUT,text=True), 'Native R version mismatch')
    base = {s: root/'scratch'/v[0] for s,v in STAGES.items()}
    evidence = {}
    for stage,d in base.items():
        evidence[stage] = verify_report(d,stage)
        for rel in REQUIRED[stage]:
            require((d/rel).is_file(), f'Baseline output missing: {d/rel}')
        for name in STAGES[stage][2]:
            p = d/name
            check(p,SOURCE_HASHES[str(p.relative_to(root))])
        print('PASS:',stage,flush=True)
    raw = root/'data/raw/transcriptomics/GSE89408'
    meta = raw/'metadata.QCvtz9'
    ref = root/'data/raw/reference/gencode/v47'
    matrix = raw/'processed/GSE89408_GEO_count_matrix_rename.txt.gz'
    pinned = {
        matrix:'27d2e9aa92c48785e9e1562a139e91a280e098cd2ea2b39fd704576e44bdd950',
        meta/'joined_sample_run_manifest.tsv':'f19b1ca3d554268e5cc7278084fc37e706e80d35cdd3b20be896cb3f6867b1f7',
        meta/'GSE89408_family.soft.gz':'d864b6307e267f433a3c7f7466d5e3804dde72e1c0bfef6ca209e4e9c9ed1c4b',
        ref/'gencode.v47.annotation.gtf.gz':'df11938c66d2b39f8ebbdb5f1720919321f9cf9d58f02b019753f6a24ca3db24',
    }
    hist = evidence['historical']
    history = Path(hist['source_directory'])
    hgnc = history/'hgnc_complete_set.tsv'
    pinned[history/'ensembl75.gtf.gz'] = hist['annotation_sources']['ensembl75']['sha256']
    pinned[hgnc] = hist['annotation_sources']['hgnc_snapshot']['sha256']
    ora = load(base['ora']/'reference_provenance.json')
    go = locate_reference(root,'go-basic.obo',ora['source_sha256']['go-basic.obo'])
    data = go.parent
    for name in ['go-basic.obo','goa_human.gaf.gz','Ensembl2Reactome_All_Levels.txt']:
        pinned[data/name] = ora['source_sha256'][name]
    require(ora['source_sha256'][hgnc.name] == pinned[hgnc], 'HGNC snapshot differs between stages')
    version = data/'reactome_version_after.txt'
    require(version.read_text().strip() == ora['Reactome_release'], 'Reactome release mismatch')
    pinned[version] = digest(version)
    native_lock = root/'environments/r/renv.lock'
    require((root/'environments/r/renv/activate.R').is_file(), 'Missing renv activation')
    pinned[native_lock] = digest(native_lock)
    pinned[root/'environments/r/renv/activate.R'] = digest(root/'environments/r/renv/activate.R')
    fgsea_prefix = base['gsea']/'fgsea-env'
    fgsea_lock = base['gsea']/'fgsea-osx-arm64.lock.txt'
    require((fgsea_prefix/'bin/Rscript').is_file(), 'Missing existing fgsea environment')
    conda = os.environ.get('CONDA_EXE') or shutil.which('conda')
    require(bool(conda), 'Conda executable not found')
    installed = subprocess.check_output([conda,'list','--explicit','-p',str(fgsea_prefix)],text=True)
    require(explicit_packages(installed)==explicit_packages(fgsea_lock.read_text()),'fgsea installed package URLs differ from lock')
    pinned[fgsea_lock] = evidence['gsea']['output_sha256'][fgsea_lock.name]
    for p,h in pinned.items(): check(p,h)
    # Baseline matrix report did not include output hashes. Pin its matching file now.
    require(evidence['audit']['local_sha256'] == pinned[matrix], 'Matrix baseline digest differs')
    require(evidence['audit']['matched_sample_columns']==218 and evidence['audit']['feature_rows']==25049 and evidence['audit']['fractional_values']==614697, 'Cohort baseline dimension/count mismatch')
    pinned[base['audit']/'sample_column_audit.tsv'] = digest(base['audit']/'sample_column_audit.tsv')
    pinned[base['audit']/'matrix_audit.json'] = digest(base['audit']/'matrix_audit.json')
    for s,d in base.items(): pinned[report_path(d,s)] = digest(report_path(d,s))
    run = Path(tempfile.mkdtemp(prefix='gse89408-full-statistical-',dir=root/'scratch'))
    require(subprocess.run(['git','check-ignore','-q',str(run/'validation.json')],cwd=root).returncode==0, 'Replay output not gitignored')
    scripts = run/'scripts'; scripts.mkdir()
    (run/'logs').mkdir()
    for stage,d in base.items():
        target=scripts/stage; target.mkdir()
        for name in STAGES[stage][2]: shutil.copy2(d/name,target/name)
    runner=run/'runner.py'; shutil.copy2(Path(__file__).resolve(),runner)
    cfg = dict(root=str(root), run=str(run), raw=str(raw), meta=str(meta), ref=str(ref), history=str(history), hgnc=str(hgnc), data=str(data), baseline={s:str(d) for s,d in base.items()}, pinned={str(p):h for p,h in pinned.items()}, native_r=str(native_r), fgsea_prefix=str(fgsea_prefix), fgsea_lock=str(fgsea_lock), conda=conda, python=sys.executable, snake=snake, count_url=evidence['audit']['source_url'], ens_url=hist['annotation_sources']['ensembl75']['url'], hgnc_url=hist['annotation_sources']['hgnc_snapshot']['url'], go_base=ora['GO_ontology_url'].removesuffix('/ontology/go-basic.obo'), reactome_base=ora['Reactome_mapping_url'].removesuffix('/Ensembl2Reactome_All_Levels.txt'))
    save(run/'config.json',cfg)
    # Directory outputs intentionally preserve the native per-stage layout.
    # Every stage checks dependency reports before reading its files.
    def expr(paths): return ', '.join(repr(str(p)) for p in paths)
    def cmd(s): return shlex.join([sys.executable,str(runner),'--stage',s])
    lines=['rule all:',f'    input: {str(run/"validation.json")!r}', '']
    for stage,(_,_,names,deps) in STAGES.items():
        inputs=[runner,run/'config.json',report_path(base[stage],stage), *[scripts/stage/n for n in names], *[run/'stages'/dep for dep in deps]]
        # Original immutable source files and reference locks are explicit inputs.
        inputs += list(pinned.keys())
        lines += [f'rule {stage}:',f'    input: {expr(dict.fromkeys(inputs))}',f'    output: directory({str(run/"stages"/stage)!r})','    threads: 1','    resources: mem_mb=6000',f'    log: {str(run/"logs"/(stage+".log"))!r}',f'    shell: {(cmd(stage)+" 2>&1 | tee {log:q}")!r}','']
    lines += ['rule final_verify:', f'    input: {expr([runner,run/"config.json", *[run/"stages"/s for s in STAGES]])}',f'    output: {str(run/"validation.json")!r}', '    threads: 1',f'    shell: {cmd("final_verify")!r}', '']
    (run/'Snakefile').write_text('\n'.join(lines))
    argv=[snake,'--snakefile',str(run/'Snakefile'),'--directory',str(run),'--cores','1','--resources','mem_mb=6000']
    with (run/'dry_run.log').open('w') as f:
        result=subprocess.run(argv+['--dry-run','--printshellcmds'],stdout=f,stderr=subprocess.STDOUT,text=True)
    print((run/'dry_run.log').read_text()[-10000:])
    require(result.returncode==0,f'Dry-run failed. See {run}/dry_run.log')
    with (run/'dag.dot').open('w') as f:
        subprocess.run(argv+['--dag','dot'],stdout=f,check=True)
    save(run/'preparation.json',dict(status='full_statistical_workflow_dry_run_passed',analysis_stages=len(STAGES),validation_stage=1,models_refitted=False,full_workflow_replay_passed=False,original_results_modified=False))
    subprocess.run(['make','validate'],cwd=root,check=True)
    require(not subprocess.check_output(['git','status','--porcelain'],cwd=root).strip(),'Unexpected repository changes')
    print('\nFULL STATISTICAL WORKFLOW DRY-RUN PASSED')
    print('Evidence:',run)
    print('Replay command (not executed):',shlex.join(argv+['--printshellcmds','--rerun-incomplete']))

def same_table(a,b):
    # Comparison of complete tables, not just significant-feature counts.
    # Preserve row/column order and all nonnumeric values; compare numbers
    # with a declared relative tolerance (including very small p-values).
    if digest(a)==digest(b): return 'byte_identical'
    import itertools
    with a.open(newline='') as fa,b.open(newline='') as fb:
        ra=csv.reader(fa,delimiter='\t'); rb=csv.reader(fb,delimiter='\t')
        header=next(ra)
        require(header==next(rb),f'Header mismatch: {a}')
        for i,(x,y) in enumerate(itertools.zip_longest(ra,rb),2):
            require(x is not None and y is not None and len(x)==len(y),f'Row mismatch {a}:{i}')
            for j,(v,w) in enumerate(zip(x,y),1):
                if v==w: continue
                require(not (header[j-1].lower().endswith(('_id','_accession')) or header[j-1].lower() in {'sample','feature_id','gene_id','pathway','term_id'}),f'Identifier mismatch {a}:{i}:{j}')
                try: u,z=float(v),float(w)
                except ValueError: raise RuntimeError(f'Text mismatch {a}:{i}:{j}: {v!r} != {w!r}')
                require(math.isfinite(u) and math.isfinite(z) and math.isclose(u,z,rel_tol=1e-7,abs_tol=1e-300),f'Numeric mismatch {a}:{i}:{j}: {v} != {w}')
    return 'numeric_tolerance_passed'

def make_ranks(run, paths, original):
    atlas=rows(paths['historical']/'reconciled_expression_atlas.tsv')
    edge={r['feature_id']:r for r in rows(paths['primary']/'results/M01_primary_results.tsv')}
    voom={r['feature_id']:r for r in rows(paths['voom']/'results/limma_voom_results.tsv')}
    expected={r['ensembl_gene_id']:r for r in rows(original/'rank_inputs.tsv')}
    new=[]
    for r in atlas:
        if r['reconciled_unique_candidate'].lower()!='true': continue
        fid=r['feature_id']; e=edge[fid]; v=voom[fid]
        fc=float(e['logFC']); f=float(e['F']); t=float(v['t'])
        score=(1 if fc>0 else -1 if fc<0 else 0)*math.sqrt(f)
        gid=r['ensembl_gene_id']; strict=r['historically_supported_unique'].lower()=='true'
        new.append(dict(ensembl_gene_id=gid,strict=str(strict).upper(),edgeR_rank=score,voom_rank=t))
        old=expected[gid]
        require(old['strict'].lower()==str(strict).lower(),f'Rank tier mismatch: {gid}')
        for key,number in [('edgeR_rank',score),('voom_rank',t)]:
            require(math.isclose(number,float(old[key]),rel_tol=1e-7,abs_tol=1e-12),f'Rank mismatch {gid}: {key}')
    require(len(new)==len(expected)==15773 and len({r['ensembl_gene_id'] for r in new})==15773,'Rank universe mismatch')
    require(sum(r['strict']=='TRUE' for r in new)==15621,'Strict rank universe mismatch')
    with (run/'rank_inputs.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(new[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(new)
    print('PASS: Reconstructed all 15,773 ranks from newly fitted models')

def execute(stage):
    cfg=load(Path(__file__).resolve().parent/'config.json')
    root=Path(cfg['root']); run=Path(cfg['run']); paths={s:run/'stages'/s for s in STAGES}
    for p,h in cfg['pinned'].items(): check(Path(p),h)
    if stage=='final_verify':
        reports={s:verify_report(p,s,True) for s,p in paths.items()}
        for s,d in cfg['baseline'].items(): verify_report(Path(d),s)
        require(not subprocess.check_output(['git','status','--porcelain'],cwd=root).strip(),'Repository changed')
        save(run/'validation.json',dict(status='full_statistical_same_machine_replay_passed',stages=list(STAGES),validated_stage_reports={s:digest(p/'validation.json') for s,p in paths.items()},compared_tables=sum(len(r['table_comparison']) for r in reports.values()),original_results_modified=False,independent_biological_replication=False,cross_platform_restore_tested=False))
        print('PASS: Full same-machine statistical replay');return
    base=Path(cfg['baseline'][stage]); status=STAGES[stage][1]; names=STAGES[stage][2]
    verify_report(base,stage)
    for dep in STAGES[stage][3]: verify_report(paths[dep],dep,True)
    dest=paths[stage]; dest.mkdir(parents=True,exist_ok=False)
    (dest/'results').mkdir();(dest/'figures').mkdir()
    for name in names:
        original=root/'scratch'/STAGES[stage][0]/name
        expected=SOURCE_HASHES[str(original.relative_to(root))]
        check(original,expected)
        src=run/'scripts'/stage/name;check(src,expected);shutil.copy2(src,dest/name)
    env=os.environ.copy()
    env.update({k:str(v) for k,v in {
        'IGA_ROOT':root,'ROOT':root,'IGA_RAW':cfg['raw'],'IGA_META':cfg['meta'],'IGA_REF':cfg['ref'],'IGA_RUN':dest,'RUN':dest,
        'IGA_COUNT_URL':cfg['count_url'],'IGA_AUDIT':paths['audit'],'IGA_EDA':paths['eda'],'IGA_PRIMARY':paths['primary'],'PRIMARY':paths['primary'],
        'IGA_SECONDARY':paths['secondary'],'SECONDARY':paths['secondary'],'IGA_VOOM':paths['voom'],'IGA_DE':paths['deseq2'],'DE':paths['deseq2'],
        'IGA_PREV':paths['annotation'],'IGA_DATA':cfg['history'],'IGA_ENS_URL':cfg['ens_url'],'IGA_HGNC_URL':cfg['hgnc_url'],
        'ANN':paths['historical'],'DATA':cfg['data'],'HGNC':cfg['hgnc'],'GO_BASE':cfg['go_base'],'REACTOME_BASE':cfg['reactome_base'],
        'GSEA':paths['gsea'],'ORA':paths['ora'],'PREFIX':cfg['fgsea_prefix']}.items()})
    # Keep the same statistical scripts and native R environment; execute
    # serially at the workflow level. No package installation or network calls.
    def call(name,fgsea=False):
        script=dest/name
        cmd=[sys.executable,'-B',str(script)] if name.endswith('.py') else [cfg['native_r'],'--vanilla',str(script)]
        if fgsea: cmd=[cfg['conda'],'run','--no-capture-output','-p',cfg['fgsea_prefix'],str(Path(cfg['fgsea_prefix'])/'bin/Rscript'),'--vanilla',str(script)]
        print('Executing:',name,flush=True)
        subprocess.run(cmd,env=env,cwd=root,check=True)
    if stage=='gsea':
        installed=subprocess.check_output([cfg['conda'],'list','--explicit','-p',cfg['fgsea_prefix']],text=True)
        require(explicit_packages(installed)==explicit_packages(Path(cfg['fgsea_lock']).read_text()),'fgsea runtime drift')
        make_ranks(dest,paths,base)
        shutil.copy2(cfg['fgsea_lock'],dest/'fgsea-osx-arm64.lock.txt')
        (dest/'ora_directory.txt').write_text(str(paths['ora'])+'\n')
        upstream={str(paths[s]/'validation.json'):digest(paths[s]/'validation.json') for s in STAGES[stage][3]}
        for s in STAGES[stage][3]:
            for rel,h in load(paths[s]/'validation.json')['output_sha256'].items():
                upstream[str(paths[s]/rel)]=h
        save(dest/'upstream_checksums.json',upstream)
        call('run_gsea.R',True);call('validate_gsea.py')
    else:
        for name in names:
            if '.original.' not in name: call(name)
    for rel in REQUIRED[stage]: require((dest/rel).is_file(),f'Missing generated output: {dest/rel}')
    if stage=='audit':
        report=load(dest/'matrix_audit.json')
        require(report['basic_matrix_audit_passed'] and report['matched_sample_columns']==218 and report['feature_rows']==25049 and report['fractional_values']==614697 and report['local_sha256']==load(base/'matrix_audit.json')['local_sha256'],'Replayed cohort audit failed')
        require(load(dest/'unmatched_columns.json')==[], 'Unmatched sample columns')
        require(load(dest/'matrix_header.json')==load(base/'matrix_header.json'),'Matrix headers changed')
    elif (dest/'validation.json').exists():
        report=verify_report(dest,stage)
    else:
        report={'status':status}
    comparisons={}
    for file in sorted(dest.rglob('*.tsv')):
        rel=str(file.relative_to(dest))
        if stage=='gsea' and rel=='rank_inputs.tsv':
            comparisons[rel]='reconstructed_and_verified_by_gene_id';continue
        require((base/rel).is_file(),f'No reference table for {stage}/{rel}')
        comparisons[rel]=same_table(file,base/rel)
    require(bool(comparisons),f'No table comparisons: {stage}')
    # Every original checksummed scientific table must be reproduced.
    # Fail closed if a shell-generated table was not included in the bundle.
    missing_tables=[name for name in load(report_path(base,stage)).get('output_sha256',{}) if name.endswith('.tsv') and not (dest/name).is_file()]
    require(not missing_tables, f'Original checksummed tables not regenerated: {missing_tables}')
    report.update(replay_comparison_passed=True,table_comparison=comparisons,original_inline_validator_not_replayed=stage in {'eda','primary','secondary','voom','deseq2','ora'},baseline_tables_not_regenerated=missing_tables,baseline_report_sha256=digest(report_path(base,stage)),output_sha256={str(p.relative_to(dest)):digest(p) for p in sorted(dest.rglob('*')) if p.is_file() and p.name not in {'validation.json','.snakemake_timestamp'}})
    save(dest/'validation.json',report)
    verify_report(dest,stage,True)
    print('PASS:',stage,len(comparisons),'tables compared; missing original tables:',missing_tables,flush=True)

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--stage': execute(sys.argv[2])
    elif len(sys.argv)==1: bootstrap()
    else: raise SystemExit('Usage: code17b2b.py')
