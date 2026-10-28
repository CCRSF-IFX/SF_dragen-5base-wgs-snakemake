#!/usr/bin/env python

## 2019-11-06: chenv3 edited to eliminate chance of error due to improper squeue call

import subprocess
import sys

jobid = sys.argv[-1]

output = str(subprocess.check_output("sacct -j %s --format State --noheader | head -1 | awk '{print $1}'" % jobid, shell=True).strip())
#cmd = "squeue -j " + jobid + " --format='%i %R' --noheader"
#job2node = str(subprocess.check_output(cmd, shell=True).strip())
cmd = "sacct -j " + jobid + " --format='JobID,node' --noheader"
job2node = ' '.join(str(subprocess.check_output(cmd, shell=True).strip()).split('\\n')[0].split())

JOB2NODE = open("job2node.txt", "a")

#running_status=["PENDING", "CONFIGURING", "COMPLETING", "RUNNING", "SUSPENDED", "SUBMITTED"]
running_status=["PENDING", "CONFIGURING", "COMPLETING", "SUSPENDED", "SUBMITTED"]
if "COMPLETED" in output:
  print("success")
elif "RUNNING" in output:
  print("running")
  flag = 0
  with open("job2node.txt", "r") as IN:
    for line in IN:
      if jobid in line:
        flag = 1
  if flag == 0:
    JOB2NODE.write(job2node + "\n")
    
elif any(r in output for r in running_status):
  print("running")
else:
  print("failed")

JOB2NODE.close()
