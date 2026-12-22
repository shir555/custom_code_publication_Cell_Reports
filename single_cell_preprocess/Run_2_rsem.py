###############
# this code calls to run of rsem alignment
###############
import os, sys
import re, time

path = "your_path/"
b=sys.argv[1]
newPath = path + "SC_" + b
orgMus = "mm9"
Fastq = os.popen("ls -S " + newPath + "/*.fastq").read().split("\n")[:-1]

dirRsem = newPath + "/rsem_mm9_output"
os.popen("mkdir -p " + dirRsem)
os.popen(f'mkdir -p {dirRsem}/run_logs/')
count = 0
for fastq in Fastq:
    filePath = re.search(newPath + "\/(.+)\.fastq$", fastq)
    if filePath is not None:
        outRsemMus = f'{dirRsem}/{filePath.group(1)}.{orgMus}'
        os.popen(f"sbatch -J RSEM{filePath.group(1)[:2]} -o {dirRsem}/run_logs/RSEMLog{filePath.group(1)}.txt 2_rsem.sh {fastq} {orgMus} {outRsemMus}")
        count+=1
    if count == 100:
        time.sleep(30)
        count = 0
        jobs = int(os.popen('squeue -u <USER> | wc -l').read().strip())
        while jobs>20:
            time.sleep(10)
            jobs = int(os.popen('squeue -u <USER> | wc -l').read().strip())
print("End program\n")
