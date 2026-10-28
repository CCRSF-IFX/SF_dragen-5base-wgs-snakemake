#!/usr/bin/env python3
"""Compare choices 1-7 to an explicit baseline; exercise prepare-only helper."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import re
import tempfile

ROOT=Path(__file__).resolve().parents[1]
SITE=ROOT/'production/currentsnake'
FIVE=SITE/'dragen/new_pipes/wgs_wes/5-base'

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,str(path))
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('baseline_wrapper',type=Path)
    parser.add_argument('fixture_root',type=Path)
    args=parser.parse_args()
    baseline=load('baseline',args.baseline_wrapper)
    candidate=load('candidate',SITE/'dragen/run_snakemake_dragen.py')
    with tempfile.TemporaryDirectory() as temp:
        temp=Path(temp);fake=temp/'site';fake.mkdir()
        resources=set(re.findall(r'PATHSCRIPTS\}(/[A-Za-z0-9_.\-/]+)',Path(args.baseline_wrapper).read_text()))
        for rel in sorted(resources):
            if any(other.startswith(rel+'/') for other in resources):continue
            p=fake/rel.lstrip('/');p.parent.mkdir(parents=True,exist_ok=True);p.write_text('# synthetic '+rel+'\n')
        (fake/'cluster.json').write_bytes((SITE/'cluster.json').read_bytes())
        (fake/'submit_dragen_slurm.sh').write_bytes((SITE/'submit_dragen_slurm.sh').read_bytes())
        before=Path.cwd()
        try:
            for choice in map(str,range(1,8)):
                outputs=[]
                for label,module in [('before',baseline),('after',candidate)]:
                    work=temp/(choice+'_'+label);work.mkdir();os.chdir(str(work))
                    module.PATHSCRIPTS=str(fake)
                    result=module.prepare_dragen_environment(choice,'hg38','2','dn008v45','staging01')
                    outputs.append((result,{p.name:p.read_bytes() for p in work.iterdir() if p.is_file()}))
                assert outputs[0]==outputs[1],choice
            # The pool is rejected before writing files for any other pipeline.
            work=temp/'reject';work.mkdir();os.chdir(str(work))
            try:candidate.prepare_dragen_environment('2','hg38','2','poolv45','staging01')
            except ValueError:pass
            else:raise AssertionError('Pool accepted by pipeline 2')
            assert not list(work.iterdir())
        finally:os.chdir(str(before))
    # Exercise the actual standalone prepare helper with candidate launcher paths.
    fixture=args.fixture_root.resolve()
    run_name='20260918_LH00584_0502_A23VV5LLT4'
    helper=load('prepare_helper',FIVE/'setup_5base.py')
    def staged_launcher():
        module=load('standalone_wrapper',SITE/'dragen/run_snakemake_dragen.py')
        module.PATHSCRIPTS=str(SITE)
        return module
    helper.load_launcher=staged_launcher
    for node in ['poolv45','dn005v45']:
        analysis=fixture/'fixtures'/run_name/('standalone_'+node)
        unaligned=fixture/'inputs'/run_name/'Unaligned'/'paired'
        contrast=fixture/'fixtures'/run_name/'paired'/'contrast.csv'
        helper.setup(argparse.Namespace(unaligned=unaligned,analysis=analysis,contrast=contrast,node=node))
        config=(analysis/'config.py').read_text()
        assert 'pipeline="8"' in config and 'dragen_node="'+node+'"' in config
        assert 'This was a dry-run' in (analysis/'dryrun_all_commands.txt').read_text()
    print('Options 1-7 match baseline; pool rejected for other pipelines; standalone pool and dn005 setup dry-runs pass')

if __name__=='__main__':main()
