# ###################
# works on fastq files this script take multiple files with multiple cells and creates each cell
# a specific file need arguments where the fastqs are- 1.path 2.batch(the start string of all files from the same
# experiment) 3.path to save
# ###################
import os, sys, datetime
import pandas as pd
import re

path = sys.argv[1]
batch = sys.argv[2]
out_path = sys.argv[3]
newPath = out_path + "SC_" + batch 
os.system(f'mkdir -p {newPath}') # create a folder for this experiment
CBC2_known = os.popen('ls BC2_*.xls').read().strip().split('\n')
CBC2_seqences=set()
tab = str.maketrans("ACTG", "TGAC")
for table in CBC2_known:
    df = pd.read_table(table,header=0, index_col=False)
    df['Sequence'] = df['Sequence'].apply(lambda s: s.split('NNNNN ')[1].split(' AAGGCGTCA')[0])
    df['Sequence'] = df['Sequence'].apply(lambda x: x.translate(tab)[::-1])  # reverse compliment
    CBC2_seqences.update(df['Sequence'])

print("start of " + newPath)
print(datetime.datetime.now())
files = os.popen(f'ls {path}{batch}*.fastq').read()  # take names of all fastq files of this experiment
files = files.strip().split('\n')  # create a list of all the names without the last-empty string


log = open(newPath + "/Deconv_log.txt", 'w')

# create a dict of perturbation barcodes to compare found sequences assumed to be perts to

minNumOfTransc = 1000  # threshold for minimum number of transcripts per cell
numUmiNoFilter = 0
numUmiWithFilt = 0
numAllReads = 0
#################
# create dictionaries
eachCellAllRead2 = {}
cellBCDict = {}
uniqueReads = set()
#################
# start iterating through files
for i in range(0, len(files), 2):
    #################
    # OPEN FILES
    allReadOne = open(files[i], 'r')
    print("opened " + files[i])
    allReadTwo = open(files[i + 1], 'r')
    print("opened " + files[i + 1])
    sum_in_CBC = 0
    sum_not_CBC = 0
    #################
    line = "start"
    while line:  # while file not ended
        #################
        # extract one read (4 lines) from read1 file-no need after finding cell BC
        line1Read1 = allReadOne.readline().strip()  # go a line ahead
        line2Read1 = allReadOne.readline().strip()  # wanted line of seq from read1 file
        line1Read1 = allReadOne.readline().strip()  # go more lines ahead. don't save, garbage
        line1Read1 = allReadOne.readline().strip()  # go more lines ahead. don't save, garbage
        # extract one read (4 lines) from read2 file-in order to construct a cell fastq file
        line1Read2 = allReadTwo.readline().strip() 
        line2Read2 = allReadTwo.readline().strip() 
        line3Read2 = allReadTwo.readline().strip()
        line4Read2 = allReadTwo.readline().strip()
        line = line4Read2
        #################
        # search pattern of cell BC and UMI
        #                          GAGTGATTGCTTGTGACGCCTT == W1 spacer
        findCBC = re.search('^(\w+)GAGT.ATTGCTT.+GCCTT(\w{8})(\w{5})', line2Read1)

        if findCBC is not None and 'N' not in findCBC.group(1) + findCBC.group(2):
            if findCBC.group(2) in CBC2_seqences:
                sum_in_CBC += 1
            else:
                sum_not_CBC += 1
                continue
            cellbc = findCBC.group(1) + findCBC.group(2)  # connect cell barcodes, separated with 22bp
            umi = findCBC.group(3)  # extract UMI
            
            # recreate read2 and take unique from each
            line2Read2 = line2Read2[:30]
            line4Read2 = line4Read2[:30]
            # make a unique seq for each read to eliminate PCR duplicates
            # include cellBC to avoid match to other cells (UMIs are overlapping between cells)
            unique = cellbc + umi + line2Read2[6:20]
            if 'N' in unique:
                continue
            numUmiNoFilter += 1
            if unique not in uniqueReads:
                if cellbc in cellBCDict:  # add count of reads for this cell, if exists or not
                    cellBCDict[cellbc] += 1
                else:
                    cellBCDict[cellbc] = 1
                if cellbc not in eachCellAllRead2:  # if the key doesnt exist, initialize it
                    eachCellAllRead2[cellbc] = ""
                read = ""
                numUmiWithFilt += 1
                read += line1Read2 + ":" + umi + "\n" + line2Read2 + "\n" + line3Read2 + "\n" + line4Read2 + "\n"
                eachCellAllRead2[cellbc] += read
                uniqueReads.add(unique)
        numAllReads += 1  # just a check
    allReadOne.close()
    allReadTwo.close()
    log.write(f'number of part 2 of cell BC that are in ref: {sum_in_CBC}\n')
    log.write(f'number of part 2 of cell BC that are not in ref: {sum_not_CBC}\n')

# check quality
over500 = 0
over1000 = 0
over3000 = 0
over5000 = 0
over10000 = 0


count = 0
for k, v in cellBCDict.items():
    if v >= 500:
        over500 += 1
    if v >= 3000:
        over3000 += 1
    if v >= 5000:
        over5000 += 1
    if v >= 10000:
        over10000 += 1
    if v >= minNumOfTransc:
        over1000 += 1
        if k in eachCellAllRead2:
            with open(newPath + "/" + k + ".fastq", 'w') as singleCell:
                singleCell.write(eachCellAllRead2[k])

#################
# write logs of run
log.write("Number of reads: " + str(numAllReads))
log.write("\nNumber of significant unique cell barcode: " + str(len(cellBCDict)))
log.write("\nNumber of UMIs without filtering: " + str(numUmiNoFilter))
log.write("\nNumber of UMIs with filtering: " + str(numUmiWithFilt))
log.write("\nNumber of cells with over 500 transcripts: " + str(over500))
log.write(f"\nNumber of cells with over 3000 transcripts: " + str(over3000))
log.write(f"\nNumber of cells with over 5000 transcripts: {over5000}")
log.write("\nNumber of cells with over 10000 transcripts: " + str(over10000))
log.write(f"\nNumber of cells with over {minNumOfTransc} (threshold) transcripts: " + str(over1000))

########
# CLOSE FILES
log.close()

print("end of " + newPath)
print(datetime.datetime.now())
