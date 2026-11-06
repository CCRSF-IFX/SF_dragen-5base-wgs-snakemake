#!/usr/bin/env python
#2020/01/29 shent2: 1. archive bam files to another folder of Analysis instead of Flowcell_ID
#                   2. exclude the Word report from the archive list
#                   3. separate the workflow to optionally archive either fastq files or analysis files (or both) in one run
#2020/08/17 shent2: use soft links for files in PI_Lab_PIName
#2021/03/26 shent2: read the flowcell ID from RunParameter.xml in the assigned run name
#2021/03/31 shent2: retrieve the reference from projectName/config.py. If projectName/config.py does not exist, the reference will be retrieved from LabQC metadata.
#2021/04/12 shent2: separate csafe_projectName.log/err files for fastq (archvied in the Flowcell_flowcellID collection) and analysis files (archived in the Analysis_flowcellID collection)
#2021/04/21 shent2: added attributes of data_curator and data_owner in createPILabJson
#2021/06/16 shent2: modified the path to access case-incensitive [rR]unParameters.xml and [rR]unInfo.xml using glob.glob
#2021/10/06 shent2: 1. set the project name as the last level in --analysisFolder
#                   2. modified to retrieve the NAS ID from the project name rather than the LIMS Metadata.txt
#                   3. retrieved the read lengths from {analysisFolder}/fastq if RunParameters/RunInfo.xml don't exist 
#2021/11/25 chenx3: Added "--skipDME" parameter just like regular meta2json.
#2022/02/23 shent2: added the regular expression to parse the format of the PI name as "LastName, FirstName"
#2022/03/13 shent2: added "meta2json_md5.py -p 4 -l fastqFileList.txt/analysisFileList.txt --rewrite" to generate the checksum and add to metadata.json for uploading

import re,os,sys,warnings,argparse,subprocess,glob,gzip,datetime
from xml.dom import minidom
from methylation_5base import plan_methylation_archive
# Add the shared scripts directory containing the 'lib' package to the Python path
lib_dir = '/mnt/ccrsf-ifx/Software/scripts'
sys.path.insert(0, lib_dir)
from lib.class_sample import classSample
from lib.sanity_chk_file_list import verify_fastq_files_sanity  
import logging

parser = argparse.ArgumentParser(description="""Read metadata and gnerate json files
                                                for collections and objects.""")
parser.add_argument("-m", "--metadata", metavar="metadata.txt", dest="fmetadata",
                    action="store", type=str, required=True,
                    help="input metadata.txt (required)")
parser.add_argument("-af", "--analysis", metavar="analysis_folder",
                    dest="analysisFolder", action="store", type=str,
                    required=False, help="analysis folder (optional)")
parser.add_argument("-r", "--runName", metavar="run_name", dest="runName",
                    action="store", type=str, required=True,
                    help="run name (required), e.g., 180405_J00170_0093_AHV2CKBBXX")
parser.add_argument("-uf", "--unaligned", metavar="unaligned_folder", dest="unaligned",
                    action="store", type=str, required=False,
                    help="unaligned folder only (optional), e.g., Unaligned")
parser.add_argument("-bn", "--bashName", metavar="bash_file_name", dest="bashName",
                    action="store", type=str, required=False, default="dm_register_directory.sh",
                    help="bash file name to submit using sbatch, e.g., dm_register_directory_analysisFileList.sh")
parser.add_argument("-c", "--contrast", metavar="contrast_file", dest="contrast",
                    action="store", type=str, required=False, default="")
parser.add_argument("--skipDME", action="store_true", help="Skip uploading to DME only creating PI folder structure")
parser.add_argument("--debug", action="store_true", help="Print messages for debugging")
args = parser.parse_args()

def retrieveReadLength(fileName):
    header = ""
    readSeq = ""
    with gzip.open(fileName, 'rb') as IN:
        lineNum = 1
        for line in IN:
            if lineNum == 1:
                header = line[0:-1]
            elif lineNum == 2:
                readSeq = line[0:-1]
            else:
                break
            lineNum += 1
    return(len(readSeq))

def parseXml(xmlRunParametersPath, xmlRunInfoPath, instrument, readLengths, indexLengths):
    RTAVersion = "Unknown"
    flowcell = "Unknown"
    workFlowTypeValue = "Unknown"
    flowcellModeValue = "Unknown"
    chemistryValue = "Unknown"
    chemistryVersionValue = "Unknown"
    xmldoc = minidom.parse(xmlRunParametersPath)
    tagRTA = ""
    if instrument == "NovaSeq 6000" or instrument == "NextSeq 2000" or instrument == "iSeq":
        tagRTA = "RtaVersion"
    elif instrument == "HiSeq" or  instrument == "NextSeq 550" or instrument == "MiSeq":
        tagRTA = "RTAVersion"
    elif instrument == "NovaSeq Xplus":
        RTAVersion = "RTA4"
    if tagRTA:
        cyc = xmldoc.getElementsByTagName(tagRTA)
    else:
        cyc = []
    if len(cyc) > 0:
        RTAVersion = cyc[0].childNodes[0].nodeValue
    workFlowType = xmldoc.getElementsByTagName('WorkflowType')
    if len(workFlowType) > 0:
        workFlowTypeValue = workFlowType[0].childNodes[0].nodeValue
    flowcellMode = xmldoc.getElementsByTagName('FlowCellMode')
    if len(flowcellMode) > 0:
        flowcellModeValue = flowcellMode[0].childNodes[0].nodeValue
    chemistry = xmldoc.getElementsByTagName('Chemistry')
    if len(chemistry) > 0:
        chemistryValue = chemistry[0].childNodes[0].nodeValue
    chemistryVersion = xmldoc.getElementsByTagName('ChemistryVersion')
    if len(chemistryVersion) > 0:
        chemistryVersionValue = chemistryVersion[0].childNodes[0].nodeValue
    application = xmldoc.getElementsByTagName('Application')
    if len(application) > 0:
        applicaitonValue = application[0].childNodes[0].nodeValue
    consumableInfo = xmldoc.getElementsByTagName('ConsumableInfo')
    if len(consumableInfo) > 0:
        for consumableInfoIndex in range(len(consumableInfo)):
            if consumableInfo[consumableInfoIndex].getElementsByTagName('Type')[0].childNodes[0].nodeValue == 'FlowCell':
                if len(consumableInfo[consumableInfoIndex].getElementsByTagName('Name')) > 0:
                    flowcellModeValue = consumableInfo[consumableInfoIndex].getElementsByTagName('Name')[0].childNodes[0].nodeValue
                else:
                    flowcellModeValue = consumableInfo[consumableInfoIndex].getElementsByTagName('Mode')[0].childNodes[0].nodeValue
            else:
                continue

    xmldoc = minidom.parse(xmlRunInfoPath)
    runInfoReads = xmldoc.getElementsByTagName('Read')
    if len(runInfoReads) > 0:
        for runInfoRead in runInfoReads:
            if runInfoRead.getAttribute("IsIndexedRead") == "N":
                readLengths.append(runInfoRead.getAttribute("NumCycles"))
            elif runInfoRead.getAttribute("IsIndexedRead") == "Y":
                indexLengths.append(runInfoRead.getAttribute("NumCycles"))
    runInfoFlowcell = xmldoc.getElementsByTagName('Flowcell')
    if len(runInfoFlowcell) > 0:
        flowcell = runInfoFlowcell[0].childNodes[0].nodeValue
    return (RTAVersion, flowcell, workFlowTypeValue, flowcellModeValue, chemistryValue, chemistryVersionValue)

def genome2annotation(sampleName, **samples):
    if "hg19" in samples[sampleName].attribute2value["ReferenceGenome"]:
        return("GENCODE_19")
    elif "hg38" in samples[sampleName].attribute2value["ReferenceGenome"]:
        return("GENCODE_30")
    elif "mm9" in samples[sampleName].attribute2value["ReferenceGenome"]:
        return("GENCODE_M1")
    elif "mm10" in samples[sampleName].attribute2value["ReferenceGenome"]:
        return("GENCODE_M21")
    else:
        return("Unknown")

def runCommand(command):
    try:
        retcode = subprocess.call(command, shell=True)
        if retcode < 0:
            sys.stderr.write(command + " was terminated by signal " + -retcode + "\n")
        #else:
        #    print >>sys.stderr, command + " returned", retcode
    except OSError as e:
        sys.stderr.write("Execution failed: " + e +"\n")

def createPILabJson(PIPath, PIName):
    OUT = open(PIPath + ".metadata.json", "w")
    OUT.write("{\"metadataEntries\":[\n" +
              "    {\"attribute\":\"collection_type\",\"value\":\"PI_Lab\"},\n" +
              #"    {\"attribute\":\"pi_name\",\"value\":\"" + PIName + "\"},\n" +
              "    {\"attribute\":\"data_owner_designee\",\"value\":\"" + PIName + "\"},\n" +
              "    {\"attribute\":\"data_generator\",\"value\":\"Zhao, Yongmei\"},\n" +
              "    {\"attribute\":\"data_owner\",\"value\":\"" + PIName + "\"}\n" +
              "    ]\n}"
    )
    OUT.close()

def createProjectJson(projectPath, sampleName, **samples):
    OUT = open(projectPath + ".metadata.json", "w")
    OUT.write("{\"metadataEntries\":[\n" +
              "    {\"attribute\":\"collection_type\",\"value\":\"Project\"},\n" +
              "    {\"attribute\":\"project_id_CSAS_NAS\",\"value\":\"" + samples[sampleName].attribute2value["CSAS_NAS"] + "\"},\n" +
              "    {\"attribute\":\"project_name\",\"value\":\"" + samples[sampleName].attribute2value["ProjectName"] + "\"},\n" +
              "    {\"attribute\":\"contact_name\",\"value\":\"" + samples[sampleName].attribute2value["LabContact"] + "\"},\n" +
              "    {\"attribute\":\"bioinformatics_contact\",\"value\":\"" + samples[sampleName].attribute2value["BioinformaticsContact"] + "\"},\n" +
              "    {\"attribute\":\"project_start_date\",\"value\":\"" + samples[sampleName].attribute2value["ProjectOpenDate"] + "\"},\n" +
              "    {\"attribute\":\"project_completed_date\",\"value\":\"" + datetime.date.today().isoformat() + "\"},\n" +
              "    {\"attribute\":\"grant_funding_agent\",\"value\":\"NIH\"}\n" +
              "    ]\n}"
    )
    OUT.close()

def createFlowcellJson(flowcellPath, flowcellID, runName, sampleName, instrument, **samples):
    runDate = ""
    oRunDate = re.compile("(\d{6,})_(.+)")
    sRunDate = oRunDate.search(runName)
    if sRunDate:
        if instrument == "NovaSeq Xplus":
            year = int(sRunDate.group(1)[0:4])
            month = sRunDate.group(1)[4:6]
            day = sRunDate.group(1)[6:8]
        else:
            year = 2000 + int(sRunDate.group(1)[0:2])
            month = sRunDate.group(1)[2:4]
            day = sRunDate.group(1)[4:6]
        runDate = str(year) + "-" + month + "-" + day
    else:
        sys.stderr.write(
            f'Could not identify the run date from the convention' +
            f' of the run name, {runName}\n'
        )
        sys.exit(1)

    OUT = open(flowcellPath + ".metadata.json", "w")
    OUT.write("{\"metadataEntries\":[\n" +
              "    {\"attribute\":\"collection_type\",\"value\":\"Flowcell\"},\n" +
              "    {\"attribute\":\"flowcell_id\",\"value\":\"" + flowcellID + "\"},\n" +
              "    {\"attribute\":\"run_name\",\"value\":\"" + runName + "\"},\n" +
              "    {\"attribute\":\"run_date\",\"value\":\"" + runDate + "\"},\n" +
              "    {\"attribute\":\"sequencing_platform\",\"value\":\"" + samples[sampleName].attribute2value["MachineType"] + "\"},\n" +
              "    {\"attribute\":\"sequencing_application_type\",\"value\":\"" + samples[sampleName].attribute2value["Application"] + "\"},\n" +
              "    {\"attribute\":\"read_length\",\"value\":\"" + samples[sampleName].attribute2value["ReadLength"] + "\"},\n" +
              "    {\"attribute\":\"pooling\",\"value\":\"" + samples[sampleName].attribute2value["Pooling"] + "\"}\n" +
              "    ]\n}"
    )
    OUT.close()

def createSampleJson(samplePath, sampleName, **samples):
    try:
        ref = samples[sampleName].attribute2value["ReferenceGenome"]
    except KeyError:
        ref = "Unspecified"
        oSampleName = re.compile('Sample_(.+)')
        sSampleName = oSampleName.search(samplePath)
        if sSampleName:
            sampleName = sSampleName.group(1)
        else:
            sys.stdout.write(f'Could not identify the sample name in {samplePath}')
        attributes = ['ref', 'SampleID', 'SampleName', 'SubmittedSampleConc', 'SubmittedSampleVolumeUL', 'LibraryConc', 'ConsensusLibrarySize']
        values = ['Unspecified', 'Unspecified', sampleName, 'Unspecified', 'Unspecified', 'Unspecified', 'Unspecified']
        samples[sampleName] = classSample(attributes, values)

    OUT = open(samplePath + ".metadata.json", "w")
    OUT.write("{\"metadataEntries\":[\n" +
              "    {\"attribute\":\"collection_type\",\"value\":\"Sample\"},\n" +
              "    {\"attribute\":\"sample_id\",\"value\":\"" + samples[sampleName].attribute2value["SampleID"]  + "\"},\n" +
              "    {\"attribute\":\"sample_name\",\"value\":\"" + samples[sampleName].attribute2value["SampleName"]  + "\"},\n" +
              "    {\"attribute\":\"initial_sample_concentration_ngul\",\"value\":\"" + samples[sampleName].attribute2value["SubmittedSampleConc"]  + "\"},\n" +
              "    {\"attribute\":\"initial_sample_volume_ul\",\"value\":\"" + samples[sampleName].attribute2value["SubmittedSampleVolumeUL"]  + "\"},\n" +
              "    {\"attribute\":\"library_id\",\"value\":\"Unspecified\"},\n" +
              "    {\"attribute\":\"library_lot\",\"value\":\"Unspecified\"},\n" +
              "    {\"attribute\":\"sfqc_library_concentration_nM\",\"value\":\"" + samples[sampleName].attribute2value["LibraryConc"]  + "\"},\n" +
              "    {\"attribute\":\"sfqc_library_size\",\"value\":\"" + samples[sampleName].attribute2value["ConsensusLibrarySize"]  + "\"},\n" +
              "    {\"attribute\":\"source_id\",\"value\":\"Unspecified\"},\n" +
              "    {\"attribute\":\"source_name\",\"value\":\"Unspecified\"},\n" +
              "    {\"attribute\":\"source_organism\",\"value\":\"" + ref + "\"},\n" +
              "    {\"attribute\":\"source_provider\",\"value\":\"Unspecified\"}\n    ]\n}"
    )
    OUT.close()

def createObjectJson(samplePath, fileName, refAnnotation, sampleName, **samples):
    fileType = "Unspecified"
    dataCompressionStatus = "Not Compressed"
    try:
        software = samples[sampleName].attribute2value["Software"]
    except KeyError:
        software = "Dragen"
    if fileName[-3:] == "bam":
        fileType = "BAM"
        dataCompressionStatus = "Compressed"
    elif fileName[-3:] == "bai":
        fileType = "INDEX"
        dataCompressionStatus = "Not Compressed"
    elif fileName[-3:] == "tab":
        fileType = "TAB"
        dataCompressionStatus = "Not Compressed"
    elif fileName[-3:] == "csv":
        fileType = "CSV"
        dataCompressionStatus = "Not Compressed"
    elif fileName[-3:] == "txt":
        fileType = "TXT"
        dataCompressionStatus = "Not Compressed"
    elif fileName[-3:] == "log":
        fileType = "LOG"
        dataCompressionStatus = "Not Compressed"
    elif fileName[-3:] == "tbi":
        fileType = "TBI"
        dataCompressionStatus = "Not Compressed"
    elif "vcf.gz" in fileName:
        fileType = "VCF"
        dataCompressionStatus = "Compressed"
    elif "fastq.gz" in fileName:
        fileType = "FASTQ"
        dataCompressionStatus = "Compressed"
        software = "bcl2fastq"
    try:
        ref = samples[sampleName].attribute2value["ReferenceGenome"]
    except KeyError:
        ref = "Unspecified"

    OUT = open(samplePath + "/" + fileName + ".metadata.json", "w")
    OUT.write("{\"metadataEntries\":[\n" +
              "    {\"attribute\":\"object_name\",\"value\":\"" + fileName + "\"},\n" +
              "    {\"attribute\":\"file_type\",\"value\":\"" + fileType + "\"},\n" +
              "    {\"attribute\":\"reference_genome\",\"value\":\"" + ref + "\"},\n" +
              "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
              "    {\"attribute\":\"software_tool\",\"value\":\"" + software + "\"},\n" +
              "    {\"attribute\":\"data_compression_status\",\"value\":\"" + dataCompressionStatus + "\"}\n    ]\n}"
    )
    OUT.close()

def configUnalignedDirectory(path, flowcellID, runName, sampleName, instrument, **samples):
    path += "/Flowcell_" + flowcellID
    if not os.path.exists(path):
        os.mkdir(path)
    createFlowcellJson(path, flowcellID, runName, sampleName, instrument, **samples)

    OUT = open(f'{samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList.txt', "w")

    laneBarcodeFile = (
        f"{args.unaligned}/Reports/html/{flowcellID}"
        f"/{samples[sampleName].attribute2value['ProjectName']}"
        f"/all/all/laneBarcode.html"
    )
    refAnnotation = genome2annotation(sampleName, **samples)
    if os.path.isfile(laneBarcodeFile):
        laneBarcodeFileOut = path + "/laneBarcode.html"
        if not os.path.exists(laneBarcodeFileOut):
            cmd = f"ln -s {laneBarcodeFile} {laneBarcodeFileOut}"
            runCommand(cmd)
        else:
            sys.stdout.write(f"{laneBarcodeFileOut} already exists. The script will update only the metadata.json file.\n")
        HTMLJSON = open(laneBarcodeFileOut + ".metadata.json", "w")
        HTMLJSON.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"laneBarcode.html\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"HTML\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"bcl2fastq\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Not Compressed\"}\n    ]\n}"
        )
        HTMLJSON.close()
        OUT.write(laneBarcodeFileOut + "\n")
    else:
        sys.stdout.write("No laneBarcode.html for archiving!\n")

    ofolderName = re.compile("^Sample_(.+)")
    unalignedPath = (args.unaligned + "/" +
                     samples[sampleName].attribute2value["ProjectName"])
    for folderName in os.listdir(unalignedPath):
        sfolderName = ofolderName.search(folderName)
        if sfolderName:
            if "__" in folderName:
                modifiedFolderName = folderName.replace("__", "_")
                modifiedSampleName = sfolderName.group(1).replace("__", "_")
            else:
                modifiedFolderName = folderName
                modifiedSampleName = sfolderName.group(1)
            samplePath = path + "/" + modifiedFolderName
            createSampleJson(f"{samplePath}", modifiedSampleName, **samples)
            if not os.path.exists(samplePath):
                os.mkdir(samplePath)
            for fileName in os.listdir(unalignedPath + "/" + folderName):
                if "__" in fileName:
                    modifiedFileName = fileName.replace("__", "_")
                else:
                    modifiedFileName = fileName
                fileOut = f"{samplePath}/{modifiedFileName}"
                if not os.path.exists(fileOut):
                    cmd = (f"ln -s {unalignedPath}/{folderName}/{fileName} {fileOut}")
                    runCommand(cmd)
                else:
                    sys.stdout.write(f"{fileOut} already exists. The script will update only the metadata.json file.\n")
                createObjectJson(samplePath, modifiedFileName, refAnnotation, modifiedSampleName, **samples)
                OUT.write(f"{fileOut}\n")
    OUT.close()

def configAnalysisDirectory(path, flowcellID, runName, sampleName, instrument, **samples):
    normalSamples = set()
    tumorSamples = set()
    if os.path.isfile(args.contrast): #args.contrast!= None:
        f = open(args.contrast, 'r')
        for line in f:
            line = line.strip().split(',')
            normalSamples.add(line[1])
            tumorSamples.add(line[0])
        normalSamples = normalSamples - set([''])
        tumorSamples = tumorSamples - set([''])
    analysisPath = f'{path}/Analysis_{flowcellID}'
    if not os.path.exists(analysisPath):
        os.mkdir(analysisPath)
    createFlowcellJson(analysisPath, flowcellID, runName, sampleName, instrument, **samples)

    #OUT = open("analysisFileList.txt", "w")
    OUT = open(samples[sampleName].attribute2value["ProjectName"] + "_analysisFileList.txt", "w")

    refAnnotation = genome2annotation(sampleName, **samples)
    if os.path.isdir(samples[sampleName].attribute2value["ProjectName"] + "/RSEM"):
        RSEMFile = analysisPath + "/RSEM.tar"
        cmd = ("tar -cvhf " + RSEMFile + " " + samples[sampleName].attribute2value["ProjectName"] +
               "/RSEM" +" --transform='s," + args.analysisFolder.lstrip('/') + "/,,'")
        sys.stdout.write(cmd + "\n")
        runCommand(cmd)
        RSEMJSON = open(RSEMFile + ".metadata.json", "w")
        RSEMJSON.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"RSEM.tar\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"TAR\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"RSEM\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Compressed\"}\n    ]\n}"
        )
        RSEMJSON.close()
        OUT.write(RSEMFile + "\n")
    else:
        sys.stdout.write("No RSEM for archiving. Please ignore this if it is not a RNA-Seq project...\n")

    #currentWorkingPath = os.getcwd()
    xlsxfile = f"{samples[sampleName].attribute2value['ProjectName']}_{flowcellID}_dragen"
    # MethylMetrics is now inside the canonical final report. Keep legacy fallback.
    if os.path.isfile(f'{xlsxfile}.xlsx'):
        xlsxfile += '.xlsx'
    elif os.path.isfile(f'{xlsxfile}_methylMetrics.xlsx'):
        xlsxfile += '_methylMetrics.xlsx'
    else:
        xlsxfile += '.xlsx'
    if os.path.isfile(xlsxfile):
        xlsxfileout = analysisPath + "/" + xlsxfile
        if not os.path.exists(xlsxfileout):
            cmd = ('ln -s ' + os.path.abspath(xlsxfile) + ' ' + xlsxfileout)
            runCommand(cmd)
        else:
            sys.stdout.write(f"{xlsxfileout} already exists. The script will update only the metadata.json file.\n")
        FJSON = open(xlsxfileout + ".metadata.json", "w")
        FJSON.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"" + xlsxfile + "\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"XLSX\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"excel\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Not Compressed\"}\n    ]\n}"
        )
        FJSON.close()
        OUT.write(xlsxfileout + "\n")
    else:
        sys.stdout.write("No excel report file for archiving!\n")

    #cravatXlsxFile = f"{args.analysisFolder}/cravat/{samples[sampleName].attribute2value['ProjectName']}_{flowcellID}_cravat.xlsx"
    cravatXlsxFiles = glob.glob(f'{args.analysisFolder}/*cravat/{samples[sampleName].attribute2value["ProjectName"]}_{flowcellID}_*cravat.xlsx')
    if len(cravatXlsxFiles) != 0:
        for cravatXlsxFile in cravatXlsxFiles:
            #cravatXlsxFileOut = f"{analysisPath}/{samples[sampleName].attribute2value['ProjectName']}_{flowcellID}_cravat.xlsx"
            cravatXlsxFileOut = f'{analysisPath}/{cravatXlsxFile.split("/")[-1]}'
            if not os.path.exists(cravatXlsxFileOut):
                cmd = ('ln -s ' + os.path.abspath(cravatXlsxFile) + ' ' + cravatXlsxFileOut)
                runCommand(cmd)
            else:
                sys.stdout.write(f"{cravatXlsxFileOut} already exists. The script will update only the metadata.json file.\n")
            FJSON = open(cravatXlsxFileOut + ".metadata.json", "w")
            FJSON.write("{\"metadataEntries\":[\n" +
                           "    {\"attribute\":\"object_name\",\"value\":\"" + cravatXlsxFile.split("/")[-1] + "\"},\n" +
                           "    {\"attribute\":\"file_type\",\"value\":\"XLSX\"},\n" +
                           "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                           "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                           "    {\"attribute\":\"software_tool\",\"value\":\"excel\"},\n" +
                           "    {\"attribute\":\"data_compression_status\",\"value\":\"Not Compressed\"}\n    ]\n}"
            )
            FJSON.close()
            OUT.write(cravatXlsxFileOut + "\n")
    else:
        sys.stdout.write("No cravat excel file for archiving!\n")

    #files = glob.glob(samples[sampleName].attribute2value["ProjectName"] + '/*multiqc.html')
    multiqcfile = f"{args.analysisFolder}/{samples[sampleName].attribute2value['ProjectName']}_{flowcellID}_multiqc.html"
    if os.path.isfile(multiqcfile):
        multiqcfileout = f'{analysisPath}/{samples[sampleName].attribute2value["ProjectName"]}_{flowcellID}_multiqc.html'
        if not os.path.exists(multiqcfileout):
            cmd = ('ln -s ' + os.path.abspath(multiqcfile) + ' ' + multiqcfileout)
            runCommand(cmd)
        else:
            sys.stdout.write(f"{multiqcfileout} already exists. The script will update only the metadata.json file.\n")
        FJSON = open(multiqcfileout + ".metadata.json", "w")
        FJSON.write("{\"metadataEntries\":[\n" +
                   "    {\"attribute\":\"object_name\",\"value\":\"" + samples[sampleName].attribute2value["ProjectName"] + "_" + flowcellID + "_multiqc.html" + "\"},\n" +
                   "    {\"attribute\":\"file_type\",\"value\":\"HTML\"},\n" +
                   "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                   "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                   "    {\"attribute\":\"software_tool\",\"value\":\"MultiQC\"},\n" +
                   "    {\"attribute\":\"data_compression_status\",\"value\":\"Not Compressed\"}\n    ]\n}"
        )
        FJSON.close()
        OUT.write(multiqcfileout + "\n")
    else:
        sys.stdout.write ("No multiqc_report.html file for archiving!\n")

    oSampleFolderName = re.compile("^Sample_(.+)")
    oPairFolderName = re.compile("^Pair_(.+)")
    oJointResultsName = re.compile("joint.")
    jointResults = ""
    copyNumberVariantResults = ""
    copyNumberVariantSoftware = ""
    somaticVariantResults = set()
    tumorOnlyVariantResults = ""
    bamResults = ""

    #print(normalSamples, tumorSamples)
    germlineMafFiles = ""
    tumorOnlyMafFiles = ""
    somaticMafFiles = ""
    if glob.glob(f'{args.analysisFolder}/germline_blackListGenesRemovedCombined.maf.gz'):
        germlineMafFiles = ' ' + ' '.join(glob.glob(f'{args.analysisFolder}/germline_blackListGenesRemovedCombined.maf.gz') + glob.glob(f'{args.analysisFolder}/germline_combined.maf.gz'))
    if glob.glob(f'{args.analysisFolder}/tumor-only_blackListGenesRemovedCombined.maf.gz'):
        tumorOnlyMafFiles = ' ' + ' '.join(glob.glob(f'{args.analysisFolder}/tumor-only_blackListGenesRemovedCombined.maf.gz') + glob.glob(f'{args.analysisFolder}/tumor-only_combined.maf.gz'))
    if glob.glob(f'{args.analysisFolder}/somatic_blackListGenesRemovedCombined.maf.gz'):
        somaticMafFiles = ' ' + ' '.join(glob.glob(f'{args.analysisFolder}/somatic_blackListGenesRemovedCombined.maf.gz') + glob.glob(f'{args.analysisFolder}/somatic_combined.maf.gz'))

    for folderName in os.listdir(args.analysisFolder):
        sSampleFolderName = oSampleFolderName.search(folderName)
        sPairFolderName = oPairFolderName.search(folderName)
        sJointResultsName = oJointResultsName.search(folderName)
        dragenCnvResults = ['cnv.gff3', 'cnv_metrics.csv', 'cnv.purity.coverage.models.tsv', 'cnv.vcf.gz', 'cnv.vcf.gz.tbi']
        if sSampleFolderName:
            if "__" in folderName:
                modifiedFolderName = folderName.replace("__", "_")
                modifiedSampleName = sSampleFolderName.group(1).replace("__", "_")
            else:
                modifiedFolderName = folderName
                modifiedSampleName = sSampleFolderName.group(1)
            createSampleJson(f"{analysisPath}/{modifiedFolderName}", modifiedSampleName, **samples)
            if not os.path.exists(f"{analysisPath}/{modifiedFolderName}"):
                os.mkdir(f"{analysisPath}/{modifiedFolderName}")
            for fileName in os.scandir(args.analysisFolder + "/" + folderName):
                fileSource = f'{args.analysisFolder}/{folderName}/{fileName.name}'
                if fileName.name == f'{sSampleFolderName.group(1)}.bam.bai':
                    modifiedFileName = f'{modifiedSampleName}.bam.bai'
                    modifiedBamFileName = f'{modifiedSampleName}.bam'
                    fileOut = f"{analysisPath}/{modifiedFolderName}/{modifiedFileName}"
                    if not os.path.exists(fileOut):
                        cmd = (f"ln -s {os.path.abspath(fileSource)} {fileOut}")
                        runCommand(cmd)
                    else:
                        sys.stdout.write(f"{fileOut} already exists. The script will update only the metadata.json file.\n")
                    createObjectJson(f"{analysisPath}/{modifiedFolderName}", modifiedFileName, refAnnotation, modifiedSampleName, **samples)
                    OUT.write(f"{fileOut}\n")

                    fileSource = f'{args.analysisFolder}/{folderName}/{sSampleFolderName.group(1)}.bam'
                    fileOut = f"{analysisPath}/{modifiedFolderName}/{modifiedBamFileName}"
                    if not os.path.exists(fileOut):
                        cmd = (f"ln -s {os.path.abspath(fileSource)} {fileOut}")
                        runCommand(cmd)
                    else:
                        sys.stdout.write(f"{fileOut} already exists. The script will update only the metadata.json file.\n")
                    createObjectJson(f"{analysisPath}/{modifiedFolderName}", modifiedBamFileName, refAnnotation, modifiedSampleName, **samples)
                    OUT.write(f"{fileOut}\n")
                elif fileName.name == f'{sSampleFolderName.group(1)}.CX_report.txt':
                    modifiedFileName = f'{modifiedSampleName}.CX_report.txt'
                    fileOut = f"{analysisPath}/{modifiedFolderName}/{modifiedFileName}"
                    if not os.path.exists(fileOut):
                        cmd = (f"ln -s {os.path.abspath(fileSource)} {fileOut}")
                        runCommand(cmd)
                    else:
                        sys.stdout.write(f"{fileOut} already exists. The script will update only the metadata.json file.\n")
                    createObjectJson(f"{analysisPath}/{modifiedFolderName}", modifiedFileName, refAnnotation, modifiedSampleName, **samples)
                    OUT.write(f"{fileOut}\n")
                elif fileName.name == f'{sSampleFolderName.group(1)}.CX_report.txt.gz':
                    modifiedFileName = f'{modifiedSampleName}.CX_report.txt.gz'
                    fileOut = f"{analysisPath}/{modifiedFolderName}/{modifiedFileName}"
                    if not os.path.exists(fileOut):
                        cmd = (f"ln -s {os.path.abspath(fileSource)} {fileOut}")
                        runCommand(cmd)
                    else:
                        sys.stdout.write(f"{fileOut} already exists. The script will update only the metadata.json file.\n")
                    createObjectJson(f"{analysisPath}/{modifiedFolderName}", modifiedFileName, refAnnotation, modifiedSampleName, **samples)
                    OUT.write(f"{fileOut}\n")
                elif fileName.name == f'{sSampleFolderName.group(1)}.M-bias.txt':
                    modifiedFileName = f'{modifiedSampleName}.M-bias.txt'
                    fileOut = f"{analysisPath}/{modifiedFolderName}/{modifiedFileName}"
                    if not os.path.exists(fileOut):
                        cmd = (f"ln -s {os.path.abspath(fileSource)} {fileOut}")
                        runCommand(cmd)
                    else:
                        sys.stdout.write(f"{fileOut} already exists. The script will update only the metadata.json file.\n")
                    createObjectJson(f"{analysisPath}/{modifiedFolderName}", modifiedFileName, refAnnotation, modifiedSampleName, **samples)
                    OUT.write(f"{fileOut}\n")
                elif fileName.name == sSampleFolderName.group(1) + ".sv.vcf.gz":
                    if folderName.strip("Sample_") in normalSamples:
                        jointResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    elif folderName.strip("Sample_") in tumorSamples:
                        tumorOnlyVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    else:
                        tumorOnlyVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                elif fileName.name == sSampleFolderName.group(1) + ".sv.vcf.gz.tbi":
                    if folderName.strip("Sample_") in normalSamples:
                        jointResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    elif folderName.strip("Sample_") in tumorSamples:
                        tumorOnlyVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    else:
                        tumorOnlyVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                elif "hard-filtered.vcf.gz" in fileName.name:
                    tumorOnlyVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                elif "hard-filtered.vep.vcf.gz" in fileName.name:
                    tumorOnlyVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                elif "hard-filtered.vep.maf" in fileName.name:
                    if folderName.strip("Sample_") in normalSamples:
                        germlineMafFiles += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    elif folderName.strip("Sample_") in tumorSamples:
                        tumorOnlyMafFiles += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    else:
                        tumorOnlyMafFiles += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                elif "purple" in fileName.name and fileName.is_dir():
                    copyNumberVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    copyNumberVariantSoftware = fileName.name
                elif any(element in fileName.name for element in dragenCnvResults):
                    copyNumberVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    copyNumberVariantSoftware = f'Dragen'
        elif sJointResultsName:
            if "joint.hard-filtered.vcf.gz" in folderName:
                jointResults += f" {args.analysisFolder}/{folderName}"
            elif "joint.vqsr.vcf.gz" in folderName:
                jointResults += f" {args.analysisFolder}/{folderName}"
            elif "joint.sv.vcf.gz" in folderName:
                jointResults += f" {args.analysisFolder}/{folderName}"
            elif "joint.hard-filtered.vep.vcf.gz" in folderName:
                jointResults += f" {args.analysisFolder}/{folderName}"
            elif folderName == "joint.hard-filtered.cravat":
                jointResults += f" {args.analysisFolder}/{folderName}"
        elif sPairFolderName:
            pair = sPairFolderName.group(1)
            for pairSampleName in pair.split("_vs_"):
                if "__" in pairSampleName:
                    modifiedPairSampleName = pairSampleName.replace("__", "_")
                    modifiedPairSampleBamFileName = pairSampleName.replace("__", "_") + ".bam"
                else:
                    modifiedPairSampleName = pairSampleName
                    modifiedPairSampleBamFileName = pairSampleName + ".bam"
                sys.stdout.write(f'{folderName}\t{pair}\t{modifiedPairSampleName}\n')
                createSampleJson(f'{analysisPath}/Sample_{modifiedPairSampleName}', modifiedPairSampleName, **samples)
                if not os.path.exists(f'{analysisPath}/Sample_{modifiedPairSampleName}'):
                    os.mkdir(f'{analysisPath}/Sample_{modifiedPairSampleName}')
                createSampleJson(f'{analysisPath}/Sample_{modifiedPairSampleName}', modifiedPairSampleName, **samples)
                if not os.path.exists(f'{analysisPath}/Sample_{modifiedPairSampleName}'):
                    os.mkdir(f'{analysisPath}/Sample_{modifiedPairSampleName}')
                if os.path.exists(f'{args.analysisFolder}/{folderName}/{pairSampleName}.bam'):
                    bamResults += f' {args.analysisFolder}/{folderName}/{pairSampleName}.bam'
                    bamResults += f' {args.analysisFolder}/{folderName}/{pairSampleName}.bam.bai'
            for fileName in os.scandir(args.analysisFolder + "/" + folderName):
                if "hard-filtered.vcf.gz" in fileName.name:
                    somaticVariantResults.add(f"{args.analysisFolder}/{folderName}/{fileName.name}")
                elif "hard-filtered.vep.vcf.gz" in fileName.name:
                    somaticVariantResults.add(f"{args.analysisFolder}/{folderName}/{fileName.name}")
                elif "sv.vcf.gz" in fileName.name:
                    somaticVariantResults.add(f"{args.analysisFolder}/{folderName}/{fileName.name}")
                elif "hard-filtered.vep.maf" in fileName.name:
                    somaticMafFiles += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                #elif fileName.name == f'{pairSampleName}.bam':
                #    bamResults += f' {args.analysisFolder}/{folderName}/{fileName.name}'
                #    bamResults += f' {args.analysisFolder}/{folderName}/{fileName.name}.bai'
                elif "purple" in fileName.name and fileName.is_dir():
                    copyNumberVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    copyNumberVariantSoftware = fileName.name
                elif any(element in fileName.name for element in dragenCnvResults):
                    copyNumberVariantResults += f" {args.analysisFolder}/{folderName}/{fileName.name}"
                    copyNumberVariantSoftware = f'Dragen'
    if bamResults != "":
        for bamResult in bamResults[1:].split(" "):
            fileName = bamResult.split("/")[-1]
            bamSampleName = fileName.split('.bam')[0]
            if "__" in bamSampleName:
                modifiedFileName = fileName.replace("__", "_")
                modifiedBamSampleName = bamSampleName.replace("__", "_")
            else:
                modifiedFileName = fileName
                modifiedBamSampleName = bamSampleName
            fileOut = f'{analysisPath}/Sample_{modifiedBamSampleName}/{modifiedFileName}'
            if not os.path.exists(fileOut):
                cmd = (f'ln -s {os.path.abspath(bamResult)} {fileOut}')
                runCommand(cmd)
                createObjectJson(f'{analysisPath}/Sample_{modifiedBamSampleName}', modifiedFileName, refAnnotation, modifiedBamSampleName, **samples)
                OUT.write(f"{fileOut}\n")
            else:
                sys.stdout.write(f"{fileOut} already exists as the normal {bamSampleName} may be used in multiple pairs.\n")

    tarCmd = ""
    if jointResults != "":
        jointTarFile = analysisPath + "/germline_joint_genotyping.tar"
        #tarCmd += (f"tar -cvhf {jointTarFile}{jointResults}{germlineMafFiles} --transform=\'s,{samples[sampleName].attribute2value['ProjectName']}/,,\'\n")
        tarCmd += (f"tar -cvhf {jointTarFile}{jointResults}{germlineMafFiles} --transform=\'s,{args.analysisFolder.lstrip('/')}/,,\'\n")
        jointTarFileJson = open(jointTarFile + ".metadata.json", "w")
        jointTarFileJson.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"germline_joint_genotyping.tar\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"TAR\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"Dragen\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Compressed\"}\n    ]\n}"
        )
        jointTarFileJson.close()
        OUT.write(jointTarFile + "\n")
    else:
        sys.stdout.write("No germline joint genotyping results for archiving...\n")

    if len(somaticVariantResults) > 0:
        somaticVariantTarFile = analysisPath + "/somatic_variant_calling.tar"
        temp = list(somaticVariantResults)
        temp.sort()
        somaticVariantResults = " ".join(temp)
        #tarCmd += (f"tar -cvhf {somaticVariantTarFile} {somaticVariantResults}{somaticMafFiles} --transform=\'s,{samples[sampleName].attribute2value['ProjectName']}/,,\'\n")
        tarCmd += (f"tar -cvhf {somaticVariantTarFile} {somaticVariantResults}{somaticMafFiles} --transform=\'s,{args.analysisFolder.lstrip('/')}/,,\'\n")
        somaticVariantTarFileJson = open(somaticVariantTarFile + ".metadata.json", "w")
        somaticVariantTarFileJson.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"somatic_variant_calling.tar\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"TAR\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"Dragen\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Compressed\"}\n    ]\n}"
        )
        somaticVariantTarFileJson.close()
        OUT.write(somaticVariantTarFile + "\n")
    else:
        sys.stdout.write("No somatic variant results for archiving...\n")

    if tumorOnlyVariantResults != "":
        tumorOnlyVariantTarFile = analysisPath + "/tumor_only_variant_calling.tar"
        #tarCmd += (f"tar -cvhf {tumorOnlyVariantTarFile}{tumorOnlyVariantResults}{tumorOnlyMafFiles} --transform=\'s,{samples[sampleName].attribute2value['ProjectName']}/,,\'\n")
        tarCmd += (f"tar -cvhf {tumorOnlyVariantTarFile}{tumorOnlyVariantResults}{tumorOnlyMafFiles} --transform=\'s,{args.analysisFolder.lstrip('/')}/,,\'\n")
        tumorOnlyVariantTarFileJson = open(tumorOnlyVariantTarFile + ".metadata.json", "w")
        tumorOnlyVariantTarFileJson.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"tumor_only_variant_calling.tar\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"TAR\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"Dragen\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Compressed\"}\n    ]\n}"
        )
        tumorOnlyVariantTarFileJson.close()
        OUT.write(tumorOnlyVariantTarFile + "\n")
    else:
        sys.stdout.write("No tumor-only variant results for archiving...\n")

    if copyNumberVariantResults != "":
        copyNumberVariantTarFile = analysisPath + "/copy_number_variant_calling.tar"
        #tarCmd += (f"tar -cvhf {copyNumberVariantTarFile}{copyNumberVariantResults} --transform=\'s,{samples[sampleName].attribute2value['ProjectName']}/,,\'\n")
        tarCmd += (f"tar -cvhf {copyNumberVariantTarFile}{copyNumberVariantResults} --transform=\'s,{args.analysisFolder.lstrip('/')}/,,\'\n")
        copyNumberVariantTarFileJson = open(copyNumberVariantTarFile + ".metadata.json", "w")
        copyNumberVariantTarFileJson.write("{\"metadataEntries\":[\n" +
                       "    {\"attribute\":\"object_name\",\"value\":\"copy_number_variant_calling.tar\"},\n" +
                       "    {\"attribute\":\"file_type\",\"value\":\"TAR\"},\n" +
                       "    {\"attribute\":\"reference_genome\",\"value\":\"" + samples[sampleName].attribute2value["ReferenceGenome"]  + "\"},\n" +
                       "    {\"attribute\":\"reference_annotation\",\"value\":\"" + refAnnotation + "\"},\n" +
                       "    {\"attribute\":\"software_tool\",\"value\":\"" + copyNumberVariantSoftware + "\"},\n" +
                       "    {\"attribute\":\"data_compression_status\",\"value\":\"Compressed\"}\n    ]\n}"
        )
        copyNumberVariantTarFileJson.close()
        OUT.write(copyNumberVariantTarFile + "\n")
    else:
        sys.stdout.write("No tumor-only variant results for archiving...\n")

    methylationTar, methylationCmd, methylationMembers = plan_methylation_archive(
        args.analysisFolder, analysisPath,
        samples[sampleName].attribute2value["ReferenceGenome"], refAnnotation)
    tarCmd += methylationCmd
    OUT.write(methylationTar + "\n")
    sys.stdout.write("Methylation archive planned: {} files in {}\n".format(len(methylationMembers), methylationTar))

    OUT.close()
    return(tarCmd)

def configWorkingDirectory(flowcellID, runName, sampleName, instrument, **samples):
    #pathHPCDMECLU='/is2/projects/CCR-SF/active/Software/tools/HPC_DME_APIs'
    #pathPythonScripts='/is2/projects/CCR-SF/active/Software/scripts/bin'
    pathHPCDMECLU='/mnt/ccrsf-ifx/Software/tools/HPC_DME_APIs'
    pathPythonScripts='/mnt/ccrsf-ifx/Software/scripts/bin'
    PIName = samples[sampleName].attribute2value["PrincipalInvestigator"]
    PINamePath = ''
    oPIName = re.compile('(.+)(\s{1})([A-Za-z\-]+)')
    if PIName == 'CCRSF':
        PINamePath = PIName
    elif "," not in PIName:
        sPIName = oPIName.search(PIName)
        if sPIName:
            firstName = re.sub("\s", "", sPIName.group(1))
            PIName = f'{sPIName.group(3)}, {firstName}'
            PINamePath = firstName + "_" + sPIName.group(3)
        else:
            sys.stderr.write("The PI name, " + samples[sampleName].attribute2value["PrincipalInvestigator"] +
                             ", in metadata.txt is not correct.\n")
            sys.exit(1)
    else:
        oListedPIName = re.compile('^([A-Za-z\-\s]+), ([A-Za-z\-\s\.]+)$')
        sListedPIName = oListedPIName.search(PIName)
        if sListedPIName:
            PIName = sListedPIName.group(0)
            PINamePath = f'{re.sub(" ", "", sListedPIName.group(2))}_{re.sub(" ", "", sListedPIName.group(1))}'
        else:
            sys.stdout.write(f"There are mulitple PI names in metadata.txt. The first one is used in the archive path.\n")
            names = PIName.split(',')
            sPIName = oPIName.search(names[0])
            if sPIName:
                firstName = re.sub("\s", "", sPIName.group(1))
                PIName = f'{sPIName.group(3)}, {firstName}'
                PINamePath = firstName + "_" + sPIName.group(3)
            else:
                sys.stderr.write("The PI name, " + samples[sampleName].attribute2value["PrincipalInvestigator"] +
                                 ", in metadata.txt is not correct.\n")
                sys.exit(1)
    path = "PI_Lab_" + PINamePath
    if not os.path.exists(path):
        os.mkdir(path)
    createPILabJson(path, PIName)

    path += "/Project_" + samples[sampleName].attribute2value["ProjectName"]
    if not os.path.exists(path):
        os.mkdir(path)
    createProjectJson(path, sampleName, **samples)

    #OUT = open("dm_register_directory.sh", "w")
    OUT = open(args.bashName, "w")
    OUT.write("#!/bin/bash\n")
    OUT.write("#SBATCH --partition=norm\n")
    OUT.write("#SBATCH --job-name=dm_register_directory\n")
    OUT.write("#SBATCH --nodes=1\n")
    OUT.write("#SBATCH --ntasks=4\n")
    OUT.write("#SBATCH --mem-per-cpu=32g\n")
    OUT.write("#SBATCH --time=100:00:00\n")
    OUT.write("#SBATCH --mail-type=END\n")
    OUT.write("#SBATCH --no-requeue\n")
    computeGuard = 'test -n "${SLURM_JOB_ID:-}" || { echo "Run archive/checksum/upload on an allocated compute node (sbatch this script)." >&2; exit 1; }\n'
    OUT.write(computeGuard)
    OUT.write(
        f"module load java/21\n"
        f"export HPC_DM_UTILS={pathHPCDMECLU}/utils"
        f" && source $HPC_DM_UTILS/functions\n"
    )
    cmdUpload = computeGuard + (
        f"module load java/21\n"
        f"export HPC_DM_UTILS={pathHPCDMECLU}/utils"
        f" && source $HPC_DM_UTILS/functions\n"
    )
    registerPath = f"PI_Lab_{PINamePath}"
    OUT.write(
        f"dm_register_collection {registerPath}.metadata.json"
        f" /FNL_SF_Archive/{registerPath}\n"
    )
    cmdUpload += (
        f"dm_register_collection {registerPath}.metadata.json"
        f" /FNL_SF_Archive/{registerPath}\n"
    )
    registerPath += f"/Project_{samples[sampleName].attribute2value['ProjectName']}"
    OUT.write(
        f"dm_register_collection {registerPath}.metadata.json"
        f" /FNL_SF_Archive/{registerPath}\n"
    )
    cmdUpload += (
        f"dm_register_collection {registerPath}.metadata.json"
        f" /FNL_SF_Archive/{registerPath}\n"
    )

    if args.unaligned:
        configUnalignedDirectory(path, flowcellID, runName, sampleName, instrument, **samples)
        registerFlowcellPath = f"{registerPath}/Flowcell_{flowcellID}"
        OUT.write(
            f"dm_register_collection {registerFlowcellPath}.metadata.json"
            f" /FNL_SF_Archive/{registerFlowcellPath}\n"
        )
        OUT.write(
            f'python {pathPythonScripts}/meta2json_md5.py -p 4 -l {samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList.txt --rewrite\n'
            f"dm_register_directory -s -l {samples[sampleName].attribute2value['ProjectName']}_{runName}_fastqFileList.txt . /FNL_SF_Archive"
            f" 1>>csafe_{samples[sampleName].attribute2value['ProjectName']}_{runName}_fastqFileList.log 2>>csafe_{samples[sampleName].attribute2value['ProjectName']}_{runName}_fastqFileList.err\n"
            f'python /mnt/ccrsf-ifx/Software/scripts/bin/dme_check.py {samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList.txt 1> {samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList_dme_check.txt\n'
        )
        cmdUpload += (
            f"dm_register_collection {registerFlowcellPath}.metadata.json"
            f" /FNL_SF_Archive/{registerFlowcellPath}\n"
            f'python {pathPythonScripts}/meta2json_md5.py -p 4 -l {samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList.txt --rewrite\n'
            f"dm_register_directory -s -l {samples[sampleName].attribute2value['ProjectName']}_{runName}_fastqFileList.txt . /FNL_SF_Archive"
            f" 1>>csafe_{samples[sampleName].attribute2value['ProjectName']}_{runName}_fastqFileList.log 2>>csafe_{samples[sampleName].attribute2value['ProjectName']}_{runName}_fastqFileList.err\n"
            f'python /mnt/ccrsf-ifx/Software/scripts/bin/dme_check.py {samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList.txt 1> {samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList_dme_check.txt\n'
        )
        unalignedPaths = [os.path.join(unalignedPath, f'{samples[sampleName].attribute2value["ProjectName"]}') for unalignedPath in args.unaligned.split(',')]
        verify_fastq_files_sanity(unalignedPaths, f'{samples[sampleName].attribute2value["ProjectName"]}_{runName}_fastqFileList.txt')
    else:
        sys.stdout.write(f"The Unaligned folder is not defined, so no fastq files will be archived.\n")
    tarCmd = ""
    if args.analysisFolder:
        tarCmd = configAnalysisDirectory(path, flowcellID, runName, sampleName, instrument, **samples)
        registerAnalysisPath = f"{registerPath}/Analysis_{flowcellID}"
        OUT.write(
            f"dm_register_collection {registerAnalysisPath}.metadata.json"
            f" /FNL_SF_Archive/{registerAnalysisPath}\n"
        )
        OUT.write(
            f"{tarCmd}"
            f'python {pathPythonScripts}/meta2json_md5.py -p 4 -l {samples[sampleName].attribute2value["ProjectName"]}_analysisFileList.txt --rewrite\n'
            f"dm_register_directory -s -l {samples[sampleName].attribute2value['ProjectName']}_analysisFileList.txt . /FNL_SF_Archive"
            f" 1>>csafe_{samples[sampleName].attribute2value['ProjectName']}_analysisFileList.log 2>>csafe_{samples[sampleName].attribute2value['ProjectName']}_analysisFileList.err\n"
            f'python /mnt/ccrsf-ifx/Software/scripts/bin/dme_check.py {samples[sampleName].attribute2value["ProjectName"]}_analysisFileList.txt 1> {samples[sampleName].attribute2value["ProjectName"]}_analysisFileList_dme_check.txt\n'
        )
        cmdUpload += (
            f"dm_register_collection {registerAnalysisPath}.metadata.json"
            f" /FNL_SF_Archive/{registerAnalysisPath}\n"
            f"{tarCmd}"
            f'python {pathPythonScripts}/meta2json_md5.py -p 4 -l {samples[sampleName].attribute2value["ProjectName"]}_analysisFileList.txt --rewrite\n'
            f"dm_register_directory -s -l {samples[sampleName].attribute2value['ProjectName']}_analysisFileList.txt . /FNL_SF_Archive"
            f" 1>>csafe_{samples[sampleName].attribute2value['ProjectName']}_analysisFileList.log 2>>csafe_{samples[sampleName].attribute2value['ProjectName']}_analysisFileList.err\n"
            f'python /mnt/ccrsf-ifx/Software/scripts/bin/dme_check.py {samples[sampleName].attribute2value["ProjectName"]}_analysisFileList.txt 1> {samples[sampleName].attribute2value["ProjectName"]}_analysisFileList_dme_check.txt\n'
        )
    else:
        sys.stdout.write(f"The Analysis folder is not defined, so no bam files and other analysis reports will be archived.\n")

    #OUT.close()
    #os.system(cmdUpload)
    #sys.stdout.write(cmdUpload)
    if not args.skipDME:
        os.system(cmdUpload)
    sys.stdout.write(f"sbatch {args.bashName} to submit job for uploading if --skipDME is added\n")

def getRunPath(sRunName):
    instrument = ''
    runPath = ''
    rawDataPathIslon2 = "/is2/projects/CCR-SF/scratch/illumina"
    rawDataPathQumulo = "/mnt/ccrsf-raw/illumina"
    if sRunName.group(2)[0] == "A":
        instrument = "NovaSeq 6000"
        if os.path.isdir(os.path.join(rawDataPathIslon2, "RawData", sRunName.group(0))):
            runPath = os.path.join(rawDataPathIslon2, "RawData")
        elif os.path.isdir(os.path.join(rawDataPathQumulo, "RawData_NovaSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathQumulo, "RawData_NovaSeq")
        else:
            runPath = os.path.join(rawDataPathQumulo, "RawData_NovaSeq")
    elif sRunName.group(2)[0] == "L":
        instrument = "NovaSeq Xplus"
        if os.path.isdir(os.path.join('/is2/projects/CCR-SF/scratch/illumina', "RawData", sRunName.group(0))):
            runPath = os.path.join('/is2/projects/CCR-SF/scratch/illumina', "RawData")
        elif os.path.isdir(os.path.join('/mnt/ccrsf-raw/illumina', "RawData_Xplus", sRunName.group(0))):
            runPath = os.path.join('/mnt/ccrsf-raw/illumina', "RawData_Xplus")
        else:
            runPath = os.path.join('/mnt/ccrsf-raw/illumina', "RawData_Xplus")
    elif sRunName.group(2)[0] == "J" or sRunName.group(2)[0] == "D":
        instrument = "HiSeq"
        if os.path.isdir(os.path.join(rawDataPathIslon2, "RawData", sRunName.group(0))):
            runPath = os.path.join(rawDataPathIslon2, "RawData")
        elif os.path.isdir(os.path.join(rawDataPathQumulo, "RawData_HiSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathQumulo, "RawData_HiSeq")
        else:
            runPath = os.path.join(rawDataPathQumulo, "RawData_HiSeq")
    elif sRunName.group(2)[0] == "N":
        instrument = "NextSeq 550"
        if os.path.isdir(os.path.join(rawDataPathIslon2, "RawData_NextSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathIslon2, "RawData_NextSeq")
        elif os.path.isdir(os.path.join(rawDataPathQumulo, "RawData_NextSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathQumulo, "RawData_NextSeq")
        else:
            runPath = os.path.join(rawDataPathQumulo, "RawData_NextSeq")
    elif sRunName.group(2)[0] == "V":
        instrument = "NextSeq 2000"
        if os.path.isdir(os.path.join(rawDataPathIslon2, "RawData_NextSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathIslon2, "RawData_NextSeq")
        elif os.path.isdir(os.path.join(rawDataPathQumulo, "RawData_NextSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathQumulo, "RawData_NextSeq")
        else:
            runPath = os.path.join(rawDataPathQumulo, "RawData_NextSeq")
    elif sRunName.group(2)[0] == "M":
        instrument = "MiSeq"
        if os.path.isdir(os.path.join(rawDataPathIslon2, "RawData_MiSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathIslon2, "RawData_MiSeq")
        elif os.path.isdir(os.path.join(rawDataPathQumulo, "RawData_MiSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathQumulo, "RawData_MiSeq")
        else:
            runPath = os.path.join(rawDataPathQumulo, "RawData_MiSeq")
    elif sRunName.group(2)[0] == "F":
        instrument = "iSeq"
        if os.path.isdir(os.path.join(rawDataPathIslon2, "RawData_iSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathIslon2, "RawData_iSeq")
        elif os.path.isdir(os.path.join(rawDataPathQumulo, "RawData_iSeq", sRunName.group(0))):
            runPath = os.path.join(rawDataPathQumulo, "RawData_iSeq")
        else:
            runPath = os.path.join(rawDataPathQumulo, "RawData_iSeq")
    return(instrument, runPath)

def main(argv):
    samples = dict()
    IN = open(args.fmetadata, "r")
    line = IN.readline()
    headers = line[0:-1].split("\t")
    lastSampleName = ""
    for line in IN:
        columns = line[0:-1].split("\t")
        samples[columns[6]] = classSample(headers, columns)
    lastSampleName = columns[6] #the last sample name in metadata.txt

    projectName = ""
    configAttr2Value = {}
    if args.analysisFolder and os.path.exists(f'{args.analysisFolder}/config.py'):
        args.analysisFolder = args.analysisFolder.rstrip('/')
        with open(f'{args.analysisFolder}/config.py', 'r') as CONFIG:
            line = CONFIG.readline()
            for line in CONFIG:
                columns = line[0:-1].split("=")
                configAttr2Value[columns[0]] = columns[1].replace('"', '')
            for sampleName in samples:
                samples[sampleName].attribute2value["ReferenceGenome"] = configAttr2Value['ref']
        projectName = args.analysisFolder.split('/')[-1]
        sys.stdout.write(f'The last level in {args.analysisFolder} is {projectName}, which is used for uploadeding.\n')
    else:
        sys.stdout.write(f'The analysis folder is not assigned\n')
        sys.stdout.write(f'The reference genome of the last sample ({lastSampleName}) in metadata is {samples[lastSampleName].attribute2value["ReferenceGenome"]}, which is used for uploading.\n')
        configAttr2Value['ref'] = samples[lastSampleName].attribute2value["ReferenceGenome"]
        sys.stdout.write(f'The project name of the last sample ({lastSampleName}) in metadata is {samples[lastSampleName].attribute2value["ProjectName"]}, which is used for uploading.\n')
        projectName = samples[lastSampleName].attribute2value["ProjectName"]

    NAS = samples[lastSampleName].attribute2value["CSAS_NAS"]
    oProjectName = re.compile("([-a-zA-Z]+)_([CS0-9]+)_(\w+)_(\d+)")
    sProjectName = oProjectName.search(projectName)
    if sProjectName:
        if NAS != sProjectName.group(2):
            sys.stdout.write(f'The NAS of the last sample ({lastSampleName}) in metadata is {samples[lastSampleName].attribute2value["CSAS_NAS"]},'
                             f' which is inconsistent with the NAS in the project name, {projectName}.\n'
                             f'The current NAS is set as {sProjectName.group(2)} from the project name.\n'
            )
            NAS = sProjectName.group(2)
            for sampleName in samples:
                samples[sampleName].attribute2value["CSAS_NAS"] = NAS
    else:
        sys.stdout.write(f'Cannot recognize the NAS from the project name, ({projectName})\n{NAS} is retrieved from LIMS Metadata.txt.\n'
                         f'The current NAS is set as {NAS} from metadata.\n'
        )

    path = os.getcwd()
    paths = path.split("/")
    if args.runName is None:
        runName = paths[-1]
    else:
        runName = args.runName
    if args.debug:
        logging.basicConfig(level=logging.DEBUG)
    instrument = "Unknown"
    runPath = ''
    xmlRunParametersPath = ""
    xmlRunInfoPath = ""
    readLengths = []
    indexLengths = []
    flowcell = "Unknown"
    workFlowType = "Unknown"
    flowcellMode = "Unknown"
    chemistry = "Unknown"
    chemistryVersion = "Unknown"
    oRunName = re.compile("(\d{6,})_([A-Z0-9]+)_(\d+)_([-A-Z0-9]+)")
    sRunName = oRunName.search(runName)

    if sRunName:
        #flowcell = sRunName.group(4)[-9:]
        (instrument, runPath) = getRunPath(sRunName)
        if os.path.isdir(os.path.join(runPath, runName)):
            xmlRunParametersPath = glob.glob(os.path.join(runPath, runName, "[rR]unParameters.xml" ))[0]
            xmlRunInfoPath = glob.glob(os.path.join(runPath, runName, "[rR]unInfo.xml" ))[0]
            (RTAVersion, flowcell, workFlowType, flowcellMode, chemistry, chemistryVersion) = parseXml(xmlRunParametersPath, xmlRunInfoPath, instrument, readLengths, indexLengths)
            if flowcellMode == 'NextSeq 2000 P3 Flow Cell Cartridge':
                flowcellMode = 'P3'
            elif flowcellMode == 'NextSeq 1000/2000 P2 Flow Cell Cartridge':
                flowcellMode = 'P2'
        else:
            sys.stdout.write(f'Path {runPath}/{runName} does not exist to access RunParameters/RunInfo.xml.\nRetriving read lengths from fastq.gz...\n')
            sys.stdout.write(f'Path {runPath}/{runName} does not exist to access RunParameters/RunInfo.xml.\nThe flowcell ID is parsed from {runName}...\n')
            flowcell = sRunName.group(4)[-9:]
            if args.analysisFolder:
                fastqPath = f'{args.analysisFolder}/fastq'
            else:
                fastqPath = f'{projectName}/fastq'
            flagR1 = 0
            flagR2 = 0
            if os.path.isdir(fastqPath):
                oFileNameR1 = re.compile('(.+)_R1_001.fastq.gz')
                oFileNameR2 = re.compile('(.+)_R2_001.fastq.gz')
                fileNameR1 = ''
                fileNameR2 = ''
                for fileName in os.listdir(fastqPath):
                    sFileNameR1 = oFileNameR1.search(fileName)
                    sFileNameR2 = oFileNameR2.search(fileName)
                    if sFileNameR1:
                        flagR1 = 1
                        fileNameR1 = fileName
                    elif sFileNameR2:
                        flagR2 = 1
                        fileNameR2 = fileName
                if flagR1 == 1 and flagR2 == 1:
                    readLengths.append(retrieveReadLength(f'{fastqPath}/{fileNameR1}'))
                    readLengths.append(retrieveReadLength(f'{fastqPath}/{fileNameR2}'))
                elif flagR1 == 1 and flagR2 == 0:
                    readLengths.append(retrieveReadLength(f'{fastqPath}/{fileNameR1}'))
                else:
                    sys.stdout.write(f'The fastq file name in {fastqPath} is not standard, so the read length could not be retrieved.\n')
    else:
        sys.stdout.write("The run name is not recognized from the current path.\n")
        sys.stdout.write("Please assign the run name using,\n")
        sys.stdout.write("run_wordreport_dragen.py -i report.xlsx -r run_name\n")
        sys.stdout.write("The current Word report is generated without checking RunInfo.xml and RunParameter.xml\n")
        RTAVersion = ""

    for sampleName in samples:
        if len(readLengths) == 1:
            samples[sampleName].attribute2value["ReadLength"] = f'1x{readLengths[0]}'
        elif len(readLengths) == 2:
            if readLengths[0] == readLengths[1]:
                samples[sampleName].attribute2value["ReadLength"] = f'2x{readLengths[0]}'
            else:
                samples[sampleName].attribute2value["ReadLength"] = f'R1: {readLengths[0]}, R2: {readLengths[1]}'
        else:
            samples[sampleName].attribute2value["ReadLength"] = "Customized"

    laneBarcodeFile = ""
    oMetaFileName = re.compile("(.+)_([0-9]{6,})_([A-Z0-9]+)_Metadata.txt")
    sMetaFileName = oMetaFileName.search(args.fmetadata)
    if sMetaFileName:
        if flowcell == "Unknown":
            flowcell = sMetaFileName.group(3)
            sys.stdout.write(
                f'The flowcell ID is unknown as the run name is not recognized.\n'
                f'The flowcell ID is retrieved from the file name of metadata.txt, {args.fmetadata}.\n'
            )
        configWorkingDirectory(flowcell, runName, sampleName, instrument, **samples)
    else:
       sys.stderr.write("Could not identify the flowcell ID from the file name" +
                        " of the metadata: " + args.fmetadata + "\n")
       sys.exit(1)

if __name__ == "__main__":
    main(sys.argv[1:])
