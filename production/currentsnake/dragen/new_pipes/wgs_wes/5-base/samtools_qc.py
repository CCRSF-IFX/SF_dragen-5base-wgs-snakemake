#!/usr/bin/env python3
import argparse,os,subprocess,json,pathlib,socket,time,hashlib,shutil,sys
SAM="/mnt/nasapps/production/samtools/1.22.1/bin/samtools"
def guard():
 if not os.environ.get("SLURM_JOB_ID") or not os.environ.get("SLURMD_NODENAME"):raise RuntimeError("Scheduler compute allocation required")
 if subprocess.check_output(["whoami"]).strip()!=b"ccrsfifx":raise RuntimeError("Wrong FRCE identity")
def atomic_json(path,data):
 path=pathlib.Path(path);tmp=path.with_name(path.name+".partial."+str(os.getpid()));tmp.write_text(json.dumps(data,indent=2)+"\n");os.replace(str(tmp),str(path))
def base():
 return {"job_id":os.environ["SLURM_JOB_ID"],"node":os.environ["SLURMD_NODENAME"],"hostname":socket.gethostname(),"samtools":subprocess.check_output([SAM,"--version"]).decode().splitlines()[0],"unix_time":time.time()}
def sample(a):
 guard();src=pathlib.Path(a.input);dst=pathlib.Path(a.output)
 if dst.exists() or pathlib.Path(a.complete).exists():raise RuntimeError("Refusing to overwrite an existing sampled output or completion marker")
 workers=max(0,a.threads-1);total=int(subprocess.check_output([SAM,"view","-@",str(workers),"-c",str(src)]))
 if total<=0:raise RuntimeError("Source BAM has no alignment records")
 frac=min(1.0,a.target/float(total))
 tmp=dst.with_name(dst.name+".partial."+os.environ["SLURM_JOB_ID"]+"."+str(os.getpid()))
 if total<=a.target:shutil.copyfile(str(src),str(tmp));command=["copyfile",str(src),str(tmp)]
 else:
  command=[SAM,"view","-@",str(workers),"--subsample-seed",str(a.seed),"--subsample",format(frac,".17g"),"-b","-o",str(tmp),str(src)]
  subprocess.run(command,check=True)
 subprocess.run([SAM,"quickcheck","-v",str(tmp)],check=True)
 observed=int(subprocess.check_output([SAM,"view","-@",str(workers),"-c",str(tmp)]))
 if observed<=0:raise RuntimeError("Subsampling produced no records")
 info=base();info.update(input=str(src),input_size=src.stat().st_size,total_alignment_records=total,target_alignment_records=a.target,seed=a.seed,fraction=frac,observed_alignment_records=observed,approximate_target=True,filter_policy="No alignment-flag, mapping, proper-pair, duplicate or QC filters; QNAME-consistent samtools subsampling. Unmapped/secondary/supplementary records included in total and sampling.",command=command,quickcheck="PASS")
 os.replace(str(tmp),str(dst));atomic_json(a.metadata,info)
 done=pathlib.Path(a.complete);temporary=done.with_name(done.name+".partial."+str(os.getpid()));temporary.write_text("samtools sampling validated successfully; see "+str(a.metadata)+"\n");os.replace(str(temporary),str(done))
 print(json.dumps(info),flush=True)
def validate_fastq_pair(f1,f2):
 pairs=0;digest=hashlib.sha256()
 with open(f1,"rb") as x,open(f2,"rb") as y:
  while True:
   h1=x.readline();h2=y.readline()
   if not h1 and not h2:break
   if not h1 or not h2:raise RuntimeError("FASTQ mates have unequal record counts")
   a=[h1,x.readline(),x.readline(),x.readline()];b=[h2,y.readline(),y.readline(),y.readline()]
   if any(not z for z in a+b):raise RuntimeError("Truncated FASTQ record")
   if not a[0].startswith(b"@") or not b[0].startswith(b"@") or not a[2].startswith(b"+") or not b[2].startswith(b"+"):raise RuntimeError("Malformed FASTQ record")
   n1=a[0][1:].split()[0];n2=b[0][1:].split()[0]
   if n1!=n2:raise RuntimeError("FASTQ QNAME mismatch")
   if len(a[1].rstrip(b"\r\n"))!=len(a[3].rstrip(b"\r\n")) or len(b[1].rstrip(b"\r\n"))!=len(b[3].rstrip(b"\r\n")):raise RuntimeError("FASTQ sequence/quality length mismatch")
   digest.update(n1+b"\n");pairs+=1
 if pairs==0:raise RuntimeError("No complete FASTQ pairs produced")
 return pairs,digest.hexdigest()
def fastq(a):
 guard();f1=pathlib.Path(a.r1);f2=pathlib.Path(a.r2)
 if f1.exists() or f2.exists():raise RuntimeError("Refusing to overwrite existing FASTQ output")
 suffix=".partial."+os.environ["SLURM_JOB_ID"]+"."+str(os.getpid());t1=f1.with_name(f1.name+suffix);t2=f2.with_name(f2.name+suffix)
 # Two concurrent processes: each main+one extra worker fits a4CPU allocation.
 workers=max(0,a.threads//2-1)
 prefix=f1.parent/(".samtools_collate."+os.environ["SLURM_JOB_ID"]+"."+str(os.getpid()))
 collate=[SAM,"collate","-u","-O","-@",str(workers),"-T",str(prefix),str(a.input)]
 convert=[SAM,"fastq","-@",str(workers),"-n","-F","0x900","-1",str(t1),"-2",str(t2),"-0","/dev/null","-s","/dev/null","-"]
 with open(a.log,"ab") as log:
  p1=subprocess.Popen(collate,stdout=subprocess.PIPE,stderr=log)
  try:
   p2=subprocess.Popen(convert,stdin=p1.stdout,stderr=log);p1.stdout.close();r2=p2.wait();r1=p1.wait()
  except BaseException:p1.terminate();p1.wait();raise
 if r1 or r2:raise RuntimeError("collate/fastq failed: %s,%s"%(r1,r2))
 pairs,digest=validate_fastq_pair(t1,t2)
 info=base();info.update(input=str(a.input),pairs=pairs,reads=2*pairs,paired_names="PASS",fastq_records="PASS",paired_names_sha256=digest,collate=collate,fastq=convert,filter_policy="Standard collate (not -f), fastq -F0x900 excludes secondary/supplementary only. No extra mapped/proper-pair/duplicate/QC filtering. Category0 and singletons discarded as in the existing pipeline.",r1_bytes=t1.stat().st_size,r2_bytes=t2.stat().st_size)
 os.replace(str(t1),str(f1));os.replace(str(t2),str(f2));atomic_json(a.metadata,info);print(json.dumps(info),flush=True)
def main():
 parser=argparse.ArgumentParser();sub=parser.add_subparsers(dest="mode");s=sub.add_parser("sample")
 for key in ["input","output","metadata","complete"]:s.add_argument("--"+key,required=True)
 s.add_argument("--threads",type=int,default=4);s.add_argument("--target",type=int,default=5000000);s.add_argument("--seed",type=int,default=0)
 f=sub.add_parser("fastq")
 for key in ["input","r1","r2","metadata","log"]:f.add_argument("--"+key,required=True)
 f.add_argument("--threads",type=int,default=4)
 a=parser.parse_args()
 if a.mode=="sample":sample(a)
 elif a.mode=="fastq":fastq(a)
 else:parser.error("Select sample or fastq")
if __name__=="__main__":main()
