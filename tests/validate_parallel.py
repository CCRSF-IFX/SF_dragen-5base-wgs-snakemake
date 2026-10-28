#!/usr/bin/env python3
"""Isolated setup/DAG validation. Never submits or invokes scientific tools."""
import ast
import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / 'production/currentsnake'
FIVE = SITE / 'dragen/new_pipes/wgs_wes/5-base'
PYTHON = '/mnt/nasapps/development/python/3.7.1/bin/python'
SNAKE = '/mnt/nasapps/development/python/3.7.1/bin/snakemake'

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def run(args, cwd, log):
    env = os.environ.copy()
    env['PATH'] = str(Path(PYTHON).parent) + ':' + env.get('PATH', '')
    result = subprocess.run(args, cwd=str(cwd), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    Path(str(log)+'.stdout').write_text(result.stdout)
    Path(str(log)+'.stderr').write_text(result.stderr)
    assert result.returncode == 0, (args, result.stdout[-2500:], result.stderr[-2500:])
    return result.stdout

def dag_counts(text):
    return {name: len(re.findall(r'label = "'+name+r'(?:\\n|\")', text)) for name in ['dragen_somatic','dragen_tumor_only','dragen_germ','dragen_pair_germ','dragen_joint']}

def make_case(work, name, pairs, tumors, normals, pool='poolv45'):
    # Existing sequencing run identifier only supplies read-only RunInfo metadata.
    run_name = '20260918_LH00584_0502_A23VV5LLT4'
    analysis = work / 'fixtures' / run_name / name
    unaligned = work / 'inputs' / run_name / 'Unaligned' / name
    analysis.mkdir(parents=True)
    all_samples = sorted(set([s for pair in pairs for s in pair] + tumors + normals))
    for sample in all_samples:
        folder = unaligned / ('Sample_'+sample)
        folder.mkdir(parents=True)
        for mate in (1,2):
            with gzip.open(str(folder / (sample+'_R'+str(mate)+'_001.fastq.gz')), 'wt') as handle:
                handle.write('@synthetic/'+str(mate)+'\n'+'A'*143+'\n+\n'+'I'*143+'\n')
    if pairs or tumors:
        with (analysis/'contrast.csv').open('w') as handle:
            for t,n in pairs: handle.write(t+','+n+',no\n')
            for t in tumors: handle.write(t+',,no\n')
            for n in normals: handle.write(','+n+',no\n')
    wrapper = load('wrapper_'+name, SITE/'dragen/run_snakemake_dragen.py')
    wrapper.PATHSCRIPTS = str(SITE)
    before = Path.cwd()
    os.chdir(str(analysis))
    try:
        wrapper.preflight_option8(str(unaligned),'hg38','2',pool,'staging01')
        wrapper.prepare_dragen_environment('8','hg38','2',pool,'staging01')
        wrapper.create_fastq_links(str(unaligned),'WGS')
        wrapper.create_config_file(str(unaligned),'8','hg38','2',pool,'staging01')
    finally:
        os.chdir(str(before))
    cluster = json.loads((analysis/'cluster.json').read_text())
    helper = load('helper_'+name,FIVE/'setup_5base.py')
    expected_route = 'dragen --exclusive --exclude=dn003,dn004' if pool == 'poolv45' else ('nci-dragen' if pool == 'dn100v45' else 'dragen')+' --exclusive --nodelist='+pool[:-3]
    assert all(cluster[r]['partition']==expected_route for r in helper.APPLIANCE_RULES)
    assert cluster['dragen_report']['partition']=='short'
    assert cluster['dragen_usage']['partition']=='norm'
    assert '--resources dragen_slots='+('4' if pool=='poolv45' else '1') in (analysis/'submit.sh').read_text()
    assert 'version="dragen-4.5.4"' in (analysis/'config.py').read_text()
    assert 'dragen_node="'+pool+'"' in (analysis/'config.py').read_text()
    dry = run([SNAKE,'-n','--printshellcmds','--nolock'],analysis,analysis/'dryrun')
    assert 'This was a dry-run' in dry
    dag = run([SNAKE,'--dag','--nolock'],analysis,analysis/'dag')
    counts = dag_counts(dag)
    expected = dict(dragen_somatic=len(pairs),dragen_tumor_only=len(tumors),dragen_germ=len(normals),dragen_pair_germ=len(set(n for t,n in pairs)),dragen_joint=int(bool(normals or pairs)))
    assert counts==expected,(name,counts,expected)
    # Direct DRAGEN predecessors must not be unrelated sample/pair stage barriers.
    labels = {int(i): label for i,label in re.findall(r'(\d+)\[label = "([^"]*)"',dag)}
    edges = [(int(a),int(b)) for a,b in re.findall(r'(\d+) -> (\d+)',dag)]
    for a,b in edges:
        child=labels[b].split('\\n')[0];parent=labels[a].split('\\n')[0]
        if child in ('dragen_somatic','dragen_tumor_only','dragen_germ'):
            assert not parent.startswith('dragen_'),(name,parent,child)
        if child=='dragen_pair_germ':assert parent=='chgnm',(name,parent,child)
    return analysis,counts,labels,edges

def main():
    work=Path(sys.argv[1]).resolve()
    work.mkdir(parents=True,exist_ok=False)
    cases=[('paired', [('T'+str(i),'N'+str(i)) for i in range(1,7)],[],[]),
           ('tumor_only',[],['TO1','TO2','TO3'],[]),
           ('germline',[],[],['G1','G2','G3']),
           ('mixed',[('MT1','MN1'),('MT2','MN2')],['MTO'],['MG']),
           ('shared_normal',[('ST1','SN'),('ST2','SN')],[],[])]
    results={}
    paired=None
    for name,pairs,tumors,normals in cases:
        analysis,counts,labels,edges=make_case(work,name,pairs,tumors,normals)
        results[name]=counts
        if name=='paired':paired=analysis
    for node in ('dn005v45','dn006v45','dn007v45','dn008v45','dn100v45'):
        _,counts,_,_=make_case(work,'single_'+node,[('S_T','S_N')],[],[],pool=node)
        results[node]=counts
    # Prove which pair target is selected after metrics-only partial output.
    metric=paired/'Pair_T1_vs_N1/T1_vs_N1.vc_metrics.csv'
    metric.parent.mkdir(exist_ok=True)
    metric.write_text('partial metrics\n')
    dag=run([SNAKE,'--dag','--nolock','Pair_T1_vs_N1/T1_vs_N1_complete.txt'],paired,paired/'partial_restart')
    assert dag_counts(dag)['dragen_somatic']==1
    # Five independent pairs with outputs newer than the common manifest must
    # not rerun when only T1/N1 is missing. Marker and metrics alone are insufficient.
    for i in range(2,7):
        stem='Pair_T{0}_vs_N{0}/T{0}_vs_N{0}'.format(i)
        for suffix in ['_complete.txt','.hard-filtered.vcf.gz','.hard-filtered.vcf.gz.tbi','.vc_metrics.csv','_tumor.bam','_tumor.bam.bai','.bam','.bam.bai']:
            p=paired/(stem+suffix);p.parent.mkdir(exist_ok=True);p.write_text('synthetic DAG completion\n')
    targets=['Pair_T{0}_vs_N{0}/T{0}_vs_N{0}_complete.txt'.format(i) for i in range(1,7)]
    dry=run([SNAKE,'-n','--nolock']+targets,paired,paired/'restart_remaining_pair')
    assert re.search(r'\b1\s+dragen_somatic\b',dry),dry[-2000:]
    # Check output validator and node guard independently using extracted AST.
    source=(FIVE/'Snakefile').read_text()
    start=source.index('def allowed_units(');end=source.index('rule dragen_somatic:')
    # Compile only functions; omit Snakemake-level global list construction.
    module=ast.parse(source[start:end])
    functions=ast.Module(body=[n for n in module.body if isinstance(n,ast.FunctionDef)])
    calls=[]
    namespace=dict(os=os,gzip=gzip,shlex=__import__('shlex'),socket=__import__('socket'),program=type('P',(),dict(samtools='samtools'))(),shell=lambda command:calls.append(command))
    exec(compile(functions,'parallel_helpers','exec'),namespace)
    try:namespace['validate_dragen_outputs']([str(work/'missing.vcf.gz')])
    except ValueError:pass
    else:raise AssertionError('Missing output accepted')
    marker=work/'unexpected_complete.txt'
    namespace['shell']=lambda command: (_ for _ in ()).throw(RuntimeError('simulated failed DRAGEN'))
    try:namespace['execute_dragen']('false',str(work/'failed_command.txt'),str(marker),[])
    except RuntimeError:pass
    else:raise AssertionError('Failed DRAGEN accepted')
    assert not marker.exists()
    (work/'RESULTS.json').write_text(json.dumps(dict(cases=results,partial_metrics_restart=True,only_missing_pair_reruns=True,failed_command_no_marker=True),indent=2)+'\n')
    print(json.dumps(results,indent=2))

if __name__=='__main__':main()
