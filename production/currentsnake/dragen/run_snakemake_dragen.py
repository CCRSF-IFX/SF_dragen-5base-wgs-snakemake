#!/usr/bin/env python
"""
Python port of run_snakemake_dragen_slurm.sh script

This script manages the execution of Snakemake pipelines for DRAGEN with SLURM job scheduling.
It handles various pipeline options for genomic data processing including:
- Exome and gDNA analysis (germline or somatic based on contrast.csv)
- PDX Exome and gDNA analysis
- Targeted and gDNA Bisulfite Sequencing
- gDNA EMSeq

Usage: python run_snakemake_dragen.py [full/path/to/unaligned/project_dir] [pipeline_to_run] [genome_version] [paired_or_single_end] [dragen_version/node] [staging]
"""

import os
import sys
import subprocess
import glob
import re
import shutil
import json
import importlib.util
from pathlib import Path

# Set environment variables
os.environ["PATH"] = "/mnt/nasapps/development/python/3.7.1/bin:" + os.environ.get("PATH", "")
PATHSCRIPTS = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake"


def print_usage():
    """Print usage information for the script"""
    print("USAGE: python run_snakemake_dragen.py full/path/to/unaligned/project_dir pipeline_to_run genome_version paired_or_single_end dragen_version/node staging")
    print("EXAMPLE: python run_snakemake_dragen.py /path/to/Unaligned/PROJECT 8 hg38 2 dn008v45 staging01")
    print("Option 8 also accepts a quoted comma-separated list of flowcell project directories.")
    print("pipeline choices:")
    print("              1: Exome (if contrast.csv not provided, then will run as germline analysis)")
    print("              2: gDNA (if contrast.csv not provided, then will run as germline analysis)")
    print("              3: PDX Exome (if contrast.csv not provided, then will run as germline analysis)")
    print("              4: PDX gDNA (if contrast.csv not provided, then will run as germline analysis)")
    print("              5: Targeted Bisulfite Sequencing")
    print("              6: gDNA Bisulfite Sequencing")
    print("              7: gDNA EMSeq")
    print("              8: 5-base gDNA (if contrast.csv not provided, then will run as germline analysis)")
    print("              poolv45: 5-base only, up to four jobs on dn005-dn008 (4.5.4)")
    print("genome version:")
    print("              mm10")
    print("              hg19")
    print("              hg38")
    print("paired option: ")
    print("              1: single")
    print("              2: paired")
    print("dragen node option: ")
    print("              dn003v42 (4.2.4)")
    print("              dn004v43 (4.3.13)")
    print("              dn004v44 (4.4.7)")
    print("              dn005v43 (4.3.13)")
    print("              dn005v44 (4.4.7)")
    print("              dn005v45 (4.5.4)")
    print("              dn100v43 (4.3.13)")
    print("              dn100v44 (4.4.7)")
    print("              dn100v45 (4.5.4)")
    print("              dn006v43 (4.3.13)")
    print("              dn006v44 (4.4.7)")
    print("              dn006v45 (4.5.4)")
    print("              dn007v43 (4.3.13)")
    print("              dn007v44 (4.4.7)")
    print("              dn007v45 (4.5.4)")
    print("              dn008v43 (4.3.13)")
    print("              dn008v44 (4.4.7)")
    print("              dn008v45 (4.5.4)")
    print("staging path for intermediate files: ")
    print("              staging01: /staging/test")
    print("              staging02: analysis folder")
    print("convenience functions:")
    print("python run_snakemake_dragen.py -n: dry run")
    print("python run_snakemake_dragen.py --dryrun: dry run")
    print("python run_snakemake_dragen.py --rerun: dry run then prompt for submitting jobs that need to be rerun")
    print("python run_snakemake_dragen.py --unlock: unlock working directory")


def run_snakemake(command):
    """Run a snakemake command"""
    subprocess.run(command, shell=True, check=True)


def unlock_snakemake():
    """Unlock the snakemake working directory"""
    run_snakemake("snakemake --unlock")


def dry_run():
    """Perform a dry run of snakemake"""
    unlock_snakemake()
    run_snakemake("snakemake -n --printshellcmds")


def handle_single_arg(arg):
    """Handle single argument cases"""
    if arg in ("-h", "--help"):
        print_usage()
        sys.exit(1)
    elif arg in ("-n", "--dryrun"):
        print_usage()
        dry_run()
        sys.exit(1)
    elif arg == "--rerun":
        unlock_snakemake()
        run_snakemake("snakemake -n --printshellcmds --quiet")
        
        # DEBUG: First run the command without redirection to see any errors
        print("Running snakemake dry run to generate commands...")
        try:
            result = subprocess.run("snakemake -n --printshellcmds", 
                                   shell=True, 
                                   capture_output=True, 
                                   text=True, 
                                   check=False)  # Don't raise exception on non-zero exit
            
            if result.returncode != 0:
                print("ERROR: Snakemake dry run failed!")
                print("STDOUT:", result.stdout)
                print("STDERR:", result.stderr)
                print("Return code:", result.returncode)
                sys.exit(1)
            else:
                # Success - save output to file
                with open("dryrun_all_commands_rerun.txt", "w") as f:
                    f.write(result.stdout)
                print("Dry run commands saved to dryrun_all_commands_rerun.txt")
        
        except Exception as e:
            print(f"Error running snakemake: {e}")
            sys.exit(1)
            
        print("Please check config.py before submitting:")
        print("CONFIG FILE:")
        try:
            with open("config.py", "r") as f:
                print(f.read())
        except FileNotFoundError:
            print("ERROR: config.py file not found!")
            print("Make sure you're running this in a directory with a proper snakemake setup.")
            sys.exit(1)
        print("\n")
        
        while True:
            user_input = input("Submit now? (y/n) ")
            if user_input.lower() in ("y", "yes"):
                dir1 = os.getcwd()
                os.chdir(dir1)
                subprocess.run("sbatch submit.sh", shell=True, check=True)
                print(f"Submitted snakemake rerun in {dir1}")
                break
            elif user_input.lower() in ("n", "no"):
                sys.exit(1)
            else:
                print("Please answer yes or no.")
        sys.exit(1)
    elif arg == "--unlock":
        run_snakemake("snakemake -n --unlock")
        sys.exit(1)
    else:
        print_usage()
        sys.exit(1)


def prepare_dragen_environment(pipeline_num, genome, paired, dragen_version, staging):
    """Prepare the environment for DRAGEN pipeline execution"""
    dir1 = os.getcwd()
    if dragen_version == "poolv45" and pipeline_num != "8":
        raise ValueError("poolv45 is supported only for pipeline 8")

    # Copy necessary files
    if pipeline_num == "8":
        template_dir = f"{PATHSCRIPTS}/dragen/new_pipes/wgs_wes/5-base"
        shutil.copy(f"{template_dir}/reference.py", "reference.py")
        shutil.copy(f"{template_dir}/program.py", "program.py")
    else:
        shutil.copy(f"{PATHSCRIPTS}/dragen/new_pipes/reference.py", "reference.py")
        shutil.copy(f"{PATHSCRIPTS}/dragen/new_pipes/program.py", "program.py")
    
    # Prepare cluster.json based on DRAGEN version/node
    # Map node versions to actual node names and partitions
    node_configs = {
        "poolv45": {"nodelist": "poolv45", "partition": "dragen"},
        "dn003v42": {"nodelist": "dn003", "partition": "dragen"},
        "dn004v43": {"nodelist": "dn004", "partition": "dragen"},
        "dn004v44": {"nodelist": "dn004", "partition": "dragen"},
        "dn005v42": {"nodelist": "dn005", "partition": "dragen"},
        # DRAGEN 4.5.4 route required by the dedicated 5-base pipeline.
        "dn005v45": {"nodelist": "dn005", "partition": "dragen"},
        "dn100v43": {"nodelist": "dn100", "partition": "nci-dragen"},
        "dn100v44": {"nodelist": "dn100", "partition": "nci-dragen"},
        "dn100v45": {"nodelist": "dn100", "partition": "nci-dragen"},
        "dn006v43": {"nodelist": "dn006", "partition": "dragen"},
        "dn006v44": {"nodelist": "dn006", "partition": "dragen"},
        "dn006v45": {"nodelist": "dn006", "partition": "dragen"},
        "dn007v43": {"nodelist": "dn007", "partition": "dragen"},
        "dn007v44": {"nodelist": "dn007", "partition": "dragen"},
        "dn007v45": {"nodelist": "dn007", "partition": "dragen"},
        "dn008v43": {"nodelist": "dn008", "partition": "dragen"},
        "dn008v44": {"nodelist": "dn008", "partition": "dragen"},
        "dn008v45": {"nodelist": "dn008", "partition": "dragen"}
    }
    
    if dragen_version in node_configs:
        node_info = node_configs[dragen_version]
        partition = node_info["partition"]
        nodelist = node_info["nodelist"]
        sed_cmd = f"sed 's,\"partition\": \"dragen\",\"partition\": \"{partition} --exclusive --nodelist={nodelist}\",' "
    else:
        print(f"Invalid dragen server name: {dragen_version}")
        print("Please use one of the following: dn003v42, dn004v43, dn004v44, dn005v43, dn005v44, dn100v43, dn100v44")
        print_usage()
        sys.exit(1)
    
    with open("cluster.json", "w") as f:
        cluster_json = subprocess.run(
            f"{sed_cmd} {PATHSCRIPTS}/cluster.json",
            shell=True,
            stdout=subprocess.PIPE,
            text=True,
            check=True
        ).stdout
        f.write(cluster_json)

    if pipeline_num == "8":
        helper = load_5base_helper()
        node, partition = helper.validate_node(dragen_version)
        helper.patch_cluster(Path("cluster.json"), node, partition)

    # Copy submit script
    shutil.copy(f"{PATHSCRIPTS}/submit_dragen_slurm.sh", "submit.sh")
    if pipeline_num == "8":
        helper.configure_submit(Path("submit.sh"), dragen_version)
    
    # Handle CS number in path
    current_dir = os.getcwd()
    cs_match = re.search(r'(CS\d+)', current_dir)
    if cs_match:
        csas = cs_match.group(1)
        subprocess.run(f"sed -i 's/submit.sh/{csas}/' submit.sh", shell=True, check=True)
        cs = re.sub(r'^CS0*', '', csas)
        subprocess.run(f"sed -i \"s/jobname 's/jobname '{cs}/\" submit.sh", shell=True, check=True)
    
    # Copy appropriate Snakefile based on pipeline
    if pipeline_num == "1":
        shutil.copy(f"{PATHSCRIPTS}/dragen/new_pipes/wgs_wes/Snakefile_combined_v2", "Snakefile")
        rglb = "WES"
    elif pipeline_num == "2":
        shutil.copy(f"{PATHSCRIPTS}/dragen/new_pipes/wgs_wes/Snakefile_combined_v2", "Snakefile")        
        rglb = "WGS"
    elif pipeline_num == "3":
        # Combine the main Snakefile with PDX-specific rules
        base_snakefile = f"{PATHSCRIPTS}/dragen/new_pipes/wgs_wes/Snakefile_combined_v2"
        pdx_snakefile = f"{PATHSCRIPTS}/dragen/new_pipes/PDX/pdx_snakefile"
        
        # Read both files
        with open(base_snakefile, 'r') as f:
            base_content = f.read()
        
        with open(pdx_snakefile, 'r') as f:
            pdx_content = f.read()
        
        # Combine the files
        combined_content = base_content + "\n\n# PDX-specific rules\n" + pdx_content
        
        # Write the combined Snakefile
        with open("Snakefile", 'w') as f:
            f.write(combined_content)

        rglb = "WES"
    elif pipeline_num == "4":
        # Combine the main Snakefile with PDX-specific rules  
        base_snakefile = f"{PATHSCRIPTS}/dragen/new_pipes/wgs_wes/Snakefile_combined_v2"
        pdx_snakefile = f"{PATHSCRIPTS}/dragen/new_pipes/PDX/pdx_snakefile"
        
        # Read both files
        with open(base_snakefile, 'r') as f:
            base_content = f.read()
        
        with open(pdx_snakefile, 'r') as f:
            pdx_content = f.read()
        
        # Combine the files
        combined_content = base_content + "\n\n# PDX-specific rules\n" + pdx_content
        
        # Write the combined Snakefile
        with open("Snakefile", 'w') as f:
            f.write(combined_content)
        
        rglb = "WGS"
    elif pipeline_num == "5":
        shutil.copy(f"{PATHSCRIPTS}/dragen/dragen_methylation/SnakefileTargeted", "Snakefile")
        rglb = "WES"
    elif pipeline_num == "6":
        shutil.copy(f"{PATHSCRIPTS}/dragen/dragen_methylation/Snakefile", "Snakefile")
        rglb = "WGS"
    elif pipeline_num == "7":
        shutil.copy(f"{PATHSCRIPTS}/dragen/dragen_methylation/EMSeq/Snakefile", "Snakefile")
        rglb = "WGS"
    elif pipeline_num == "8":
        shutil.copy(f"{PATHSCRIPTS}/dragen/new_pipes/wgs_wes/5-base/Snakefile", "Snakefile")
        rglb = "WGS"
    
    return rglb


def create_fastq_links(unaligned_path, rglb):
    """Create links to fastq files and generate fastq_list.csv"""
    dir1 = os.getcwd()
    final_dir = os.path.join(dir1, "fastq")
    os.makedirs(final_dir, exist_ok=True)
    
    # Create fastq_list.csv header
    with open(os.path.join(dir1, "fastq_list.csv"), "w") as fastq_list:
        fastq_list.write("RGID,RGSM,RGLB,RGPL,Lane,Read1File,Read2File\n")
    
    abs_paths = []
    for path in unaligned_path.split(","):
        abs_path = os.path.abspath(path)
        print(f"Absolute path: {abs_path}")
        abs_paths.append(abs_path)
        
        # Process Sample_* directories
        # Group R1 and R2 files by sample name
        sample_files = {}
        
        for file in glob.glob(f"{abs_path}/Sample_*/*_R?_001.fastq.gz"):
            sample_match = re.search(r'Sample_(.*?)/', file)
            if sample_match:
                sample_name = sample_match.group(1)
                
                if sample_name not in sample_files:
                    sample_files[sample_name] = {}
                
                if "_R1_001.fastq.gz" in file:
                    sample_files[sample_name]['R1'] = file
                elif "_R2_001.fastq.gz" in file:
                    sample_files[sample_name]['R2'] = file
        
        # Process each sample's file pair
        for sample_name, files in sample_files.items():
            if 'R1' in files and 'R2' in files:
                # Create symlinks
                target_r1 = os.path.join(final_dir, f"{sample_name}_R1_001.fastq.gz")
                target_r2 = os.path.join(final_dir, f"{sample_name}_R2_001.fastq.gz")
                
                if os.path.exists(target_r1):
                    os.unlink(target_r1)
                if os.path.exists(target_r2):
                    os.unlink(target_r2)
                    
                os.symlink(files['R1'], target_r1)
                os.symlink(files['R2'], target_r2)
                
                # Write to CSV with matching R1 and R2 files
                csv_line = f"{sample_name},{sample_name},{rglb},Illumina,1,{files['R1']},{files['R2']}\n"
                with open(os.path.join(dir1, "fastq_list.csv"), "a") as fastq_list:
                    fastq_list.write(csv_line)
                print(sample_name)
            else:
                print(f"Warning: Incomplete pair for sample {sample_name}")
                if 'R1' in files:
                    print(f"  Found R1: {files['R1']}")
                if 'R2' in files:
                    print(f"  Found R2: {files['R2']}")
        
        # Process root directory files
        root_files = {}
        
        for file in glob.glob(f"{abs_path}/*_R?_001.fastq.gz"):
            file_name = os.path.basename(file)
            sample_name = re.sub(r'_R[12]_001.fastq.gz$', '', file_name)
            
            if sample_name not in root_files:
                root_files[sample_name] = {}
            
            if "_R1_001.fastq.gz" in file:
                root_files[sample_name]['R1'] = file
            elif "_R2_001.fastq.gz" in file:
                root_files[sample_name]['R2'] = file
        
        # Process each root sample's file pair
        for sample_name, files in root_files.items():
            if 'R1' in files and 'R2' in files:
                # Create symlinks
                target_r1 = os.path.join(final_dir, f"{sample_name}_R1_001.fastq.gz")
                target_r2 = os.path.join(final_dir, f"{sample_name}_R2_001.fastq.gz")
                
                if os.path.exists(target_r1):
                    os.unlink(target_r1)
                if os.path.exists(target_r2):
                    os.unlink(target_r2)
                    
                os.symlink(files['R1'], target_r1)
                os.symlink(files['R2'], target_r2)
                
                # Write to CSV with matching R1 and R2 files
                csv_line = f"{sample_name},{sample_name},{rglb},Illumina,1,{files['R1']},{files['R2']}\n"
                with open(os.path.join(dir1, "fastq_list.csv"), "a") as fastq_list:
                    fastq_list.write(csv_line)
                print(sample_name)
            else:
                print(f"Warning: Incomplete pair for sample {sample_name}")
                if 'R1' in files:
                    print(f"  Found R1: {files['R1']}")
                if 'R2' in files:
                    print(f"  Found R2: {files['R2']}")
    
    # Check if fastq files were found
    with open(os.path.join(dir1, "fastq_list.csv"), "r") as fastq_list:
        num_fastq_files = fastq_list.read().count("fastq.gz")
    
    if num_fastq_files == 0:
        print("No fastq files were listed in fastq_list.csv. Please check if there are fastq files with the naming convention as,")
        print("SampleName_R1_001.fastq.gz,")
        print("SampleName_R2_001.fastq.gz,")
        for path in unaligned_path.split(","):
            print(f"in {path}/Sample_SampleName or")
        print(f"in {unaligned_path}")
        sys.exit(1)
    
    return ",".join(abs_paths)


def create_config_file(abs_paths, pipeline_num, genome, paired, dragen_version, staging):
    """Create the config.py file"""
    dir1 = os.getcwd()
    config_path = os.path.join(dir1, "config.py")
    
    if not os.path.exists(config_path):
        with open(config_path, "w") as config_file:
            config_file.write(f'unaligned="{abs_paths}"\n')
            config_file.write(f'analysis="{dir1}"\n')
            config_file.write(f'pipeline="{pipeline_num}"\n')
            config_file.write(f'ref="{genome}"\n')
            config_file.write(f'paired="{paired}"\n')
            
            # Set DRAGEN version based on node version
            version_map = {
                "dn003v42": "dragen-4.2.4",
                "dn004v43": "dragen-4.3.13",
                "dn004v44": "dragen-4.4.7",
                "dn005v43": "dragen-4.3.13",
                "dn005v44": "dragen-4.4.7",
                "dn005v45": "dragen-4.5.4",
                "poolv45": "dragen-4.5.4",
                "dn100v43": "dragen-4.3.13",
                "dn100v44": "dragen-4.4.7",
                "dn100v45": "dragen-4.5.4",
                "dn006v43": "dragen-4.3.13",
                "dn006v44": "dragen-4.4.7",
                "dn006v45": "dragen-4.5.4",
                "dn007v43": "dragen-4.3.13",
                "dn007v44": "dragen-4.4.7",
                "dn007v45": "dragen-4.5.4",
                "dn008v43": "dragen-4.3.13",
                "dn008v44": "dragen-4.4.7",
                "dn008v45": "dragen-4.5.4"
            }
            
            if dragen_version in version_map:
                config_file.write(f'version="{version_map[dragen_version]}"\n')
            else:
                config_file.write('version="unassigned"\n')
            
            # Set staging
            if staging == "staging01":
                config_file.write('staging="/staging/test"\n')
            elif staging == "staging02":
                config_file.write(f'staging="{dir1}"\n')
            else:
                config_file.write('staging="/staging/test"\n')
            
            if pipeline_num == "8":
                config_file.write(f'dragen_node="{dragen_version}"\n')
                config_file.write(f'max_dragen_jobs={4 if dragen_version == "poolv45" else 1}\n')

            # Set superfreq for certain pipelines
            #if pipeline_num in ("1", "2"):
            #    config_file.write('superfreq=False\n')


def load_5base_helper():
    helper_path = Path(PATHSCRIPTS) / "dragen/new_pipes/wgs_wes/5-base/setup_5base.py"
    spec = importlib.util.spec_from_file_location("dragen_5base_preflight", str(helper_path))
    if spec is None or spec.loader is None:
        raise ValueError("cannot load the 5-base validation helper")
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    return helper


def preflight_option8(unaligned_path, genome, paired, dragen_version, staging):
    """Validate the pinned 5-base route completely before creating any files."""
    if genome != "hg38" or paired != "2":
        raise ValueError("option 8 requires hg38 paired-end input (paired=2)")
    if dragen_version not in ("dn005v45", "dn006v45", "dn007v45", "dn008v45", "dn100v45", "poolv45"):
        raise ValueError("option 8 requires a supported DRAGEN 4.5.4 node key")
    if staging not in ("staging01", "staging02"):
        raise ValueError("option 8 staging must be staging01 or staging02")
    helper = load_5base_helper()
    unaligned = helper.parse_input_paths(unaligned_path)
    analysis = Path.cwd().resolve()
    helper.check_analysis_target(analysis, unaligned)
    overrides = helper.read_reference_overrides(analysis / "reference_overrides.csv")
    plan = helper.discover_input_plan(unaligned, overrides)
    contrast = analysis / "contrast.csv"
    helper.validate_contrast(contrast if contrast.exists() else None, plan["samples"])
    helper.validate_node(dragen_version)
    return plan


def submit_job():
    """Submit the job with SLURM"""
    dir1 = os.getcwd()
    
    # Run snakemake unlock and dry run
    unlock_snakemake()
    run_snakemake("snakemake -n --printshellcmds --quiet")
    
    # Print config file and save all commands
    print("CONFIG FILE:")
    with open("config.py", "r") as config_file:
        print(config_file.read())
    
    unlock_snakemake()
    run_snakemake("snakemake -n --printshellcmds > dryrun_all_commands.txt")
    
    # Ask for confirmation and submit
    while True:
        user_input = input("Submit now? (y/n) ")
        if user_input.lower() in ("y", "yes"):
            os.chdir(dir1)
            subprocess.run("sbatch submit.sh", shell=True, check=True)
            print(f"Submitted snakemake run in {dir1}")
            break
        elif user_input.lower() in ("n", "no"):
            sys.exit(0)
        else:
            print("Please answer yes or no.")


def main():
    """Main function to process the arguments and run the script"""
    dir1 = os.getcwd()
    
    # Handle single argument cases
    if len(sys.argv) == 2:
        handle_single_arg(sys.argv[1])
    
    # Check number of arguments
    if len(sys.argv) != 7:
        print("Illegal number of parameters")
        print_usage()
        sys.exit(1)
    
    unaligned_path = sys.argv[1]
    pipeline_num = sys.argv[2]
    genome = sys.argv[3]
    paired = sys.argv[4]
    dragen_version = sys.argv[5]
    staging = sys.argv[6]

    if pipeline_num == "8":
        try:
            option8_plan = preflight_option8(unaligned_path, genome, paired, dragen_version, staging)
        except (ValueError, RuntimeError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            sys.exit(1)
    
    # Prepare environment for DRAGEN
    rglb = prepare_dragen_environment(pipeline_num, genome, paired, dragen_version, staging)
    
    # Create fastq links and generate fastq_list.csv
    if pipeline_num == "8":
        load_5base_helper().write_input_plan(option8_plan, Path.cwd())
        abs_paths = ",".join(option8_plan["inputs"])
    else:
        abs_paths = create_fastq_links(unaligned_path, rglb)
    
    # Create config.py file
    create_config_file(abs_paths, pipeline_num, genome, paired, dragen_version, staging)
    
    # Submit job
    submit_job()


if __name__ == "__main__":
    main()
