#!/usr/bin/env python3
"""Check runtime guards without running DRAGEN or any workflow hooks."""
import ast
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import socket
import tempfile
import textwrap
import types
import unittest

ROOT=Path(__file__).resolve().parents[1]
SOURCE=(ROOT/'production/currentsnake/dragen/new_pipes/wgs_wes/5-base/Snakefile').read_text()

def functions():
    block=SOURCE[SOURCE.index('def allowed_units('):SOURCE.index('rule dragen_somatic:')]
    tree=ast.parse(block)
    module=ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef)])
    namespace=dict(os=os,gzip=gzip,shlex=shlex,socket=socket,re=re)
    exec(compile(module,'runtime_helpers','exec'),namespace)
    return namespace

def rule_body(name):
    block=SOURCE.split('rule '+name+':\n',1)[1].split('\nrule ',1)[0]
    lines=[]
    for line in block.split('    run:\n',1)[1].splitlines():
        if line.strip() and not line[0].isspace():break
        if not line.lstrip().startswith('#'):lines.append(line.expandtabs(8))
    return textwrap.dedent('\n'.join(lines))

class Resources:
    def __getattr__(self,name): return '/resource/'+name

class RuntimeTests(unittest.TestCase):
    def test_wrong_pool_host_fails_before_directory_creation(self):
        ns=functions()
        ns['config']=types.SimpleNamespace(dragen_node='poolv45')
        ns['socket']=types.SimpleNamespace(gethostname=lambda:'dn003')
        with tempfile.TemporaryDirectory() as temp:
            output=os.path.join(temp,'never-created')
            with self.assertRaises(ValueError):ns['prepare_appliance']('dragen_somatic','T_vs_N',output)
            self.assertFalse(os.path.exists(output))

    def test_distinct_intermediates(self):
        ns=functions();ns['config']=types.SimpleNamespace(staging='/staging/test');ns['project_name']='PROJECT'
        paths={ns['dragen_workdir'](rule,unit) for rule,unit in [('dragen_somatic','T1_vs_N1'),('dragen_somatic','T2_vs_N2'),('dragen_pair_germ','N1'),('dragen_joint','joint')]}
        self.assertEqual(len(paths),4)

    def test_metrics_cannot_replace_real_outputs(self):
        ns=functions()
        with tempfile.TemporaryDirectory() as temp:
            metric=Path(temp)/'prefix.vc_metrics.csv';metric.write_text('partial metrics')
            with self.assertRaises(ValueError):ns['validate_dragen_outputs']([str(metric),str(Path(temp)/'prefix.hard-filtered.vcf.gz')])

    def test_failed_command_and_invalid_vcf_do_not_make_marker(self):
        ns=functions()
        with tempfile.TemporaryDirectory() as temp:
            command=Path(temp)/'command.txt';marker=Path(temp)/'complete.txt'
            def fail(_):raise RuntimeError('simulated DRAGEN failure')
            ns['shell']=fail
            with self.assertRaises(RuntimeError):ns['execute_dragen']('false',str(command),str(marker),[])
            self.assertFalse(marker.exists())
            vcf=Path(temp)/'bad.vcf.gz'
            with gzip.open(str(vcf),'wt') as handle:handle.write('not a VCF\n')
            ns['shell']=lambda _:None
            with self.assertRaises(ValueError):ns['execute_dragen']('true',str(command),str(marker),[str(vcf)])
            self.assertFalse(marker.exists())

    def test_commands_preserve_analysis_flags(self):
        for name in ['dragen_somatic','dragen_tumor_only','dragen_germ','dragen_pair_germ']:
            captured=[]
            output=types.SimpleNamespace(complete='complete.txt')
            class Output:
                complete='complete.txt'
                def __iter__(self):return iter(['complete.txt','vcf'])
            ns=dict(config=types.SimpleNamespace(version='dragen-4.5.4',pipeline='8',ref='hg38',staging='/stage'),reference=Resources(),program=Resources(),analysis='/analysis',wildcards=types.SimpleNamespace(pair='T_vs_N',sample='N' if name=='dragen_pair_germ' else 'S'),input=types.SimpleNamespace(fastq_list='fastq_list.csv'),output=Output(),sampleName2FFPE={'T':types.SimpleNamespace(attribute2value={'FFPE':'true'})},select_dragen_version=lambda _: '/opt/dragen/4.5.4/bin/dragen ',prepare_appliance=lambda *args:None,dragen_workdir=lambda rule,unit:'/stage/'+rule+'/'+unit,execute_dragen=lambda command,*args:captured.append(command))
            exec(compile(rule_body(name),name,'exec'),ns)
            self.assertEqual(len(captured),1)
            command=captured[0]
            for option in ['--methylation-conversion illumina','--enable-variant-caller true','--enable-sv true','--enable-cnv true','--enable-watchdog false']:
                self.assertIn(option,command)
            self.assertIn('--intermediate-results-dir /stage/'+name+'/',command)
            if name!='dragen_pair_germ':
                self.assertIn('--trim-r1-5prime 10 --trim-r1-3prime 10 --trim-r2-5prime 10 --trim-r2-3prime 10',command)
            else:self.assertIn('--enable-map-align false',command)
            if name=='dragen_somatic':self.assertIn('--vc-enable-unequal-ntd-errors true',command)

    def test_link_restart_and_conflicting_destination(self):
        with tempfile.TemporaryDirectory() as temp:
            base=Path(temp);source=base/'source.bam';dest=base/'target.bam'
            for suffix in ['', '.bai','.md5sum']:(base/('source.bam'+suffix)).write_text('synthetic')
            output=types.SimpleNamespace(bam=str(dest),bai=str(dest)+'.bai',md5=str(dest)+'.md5sum',complete=str(base/'complete'))
            ns=dict(os=os,params=types.SimpleNamespace(drgn_bam=str(source)),output=output)
            exec(compile(rule_body('chgnm'),'link','exec'),ns)
            os.unlink(output.complete)
            exec(compile(rule_body('chgnm'),'link','exec'),ns)
            self.assertTrue(os.path.samefile(str(source),str(dest)))
            os.unlink(output.complete);os.unlink(str(dest));dest.write_text('unrelated')
            with self.assertRaises(ValueError):exec(compile(rule_body('chgnm'),'link','exec'),ns)
            self.assertEqual(dest.read_text(),'unrelated')

if __name__=='__main__':unittest.main()
