###############
# this code makes a gene expression matrix
###############
import os
import sys
import pandas as pd

orgs = ['mm9']
basePath = "your_path/"
batches = ['list','of','batches']
batch = sys.argv[1]
symbols2namesmm9=pd.read_csv('UCSCtoGeneSymbol_mm9_knownGene.bed',sep='\t',header=None, index_col=0, names=['gene_name'])
symbols2namesmm9.sort_index(inplace=True)

for org in orgs:
    path = f'{basePath}SC_{batch}/rsem_mm9_output/'
    cells = os.popen(f"ls -S {path}*.{org}.genes.results").read().strip().split('\n')
    pathExpCounts = f"{basePath}SC_{batch}/named_RSEM_{org}_matrix_expected_counts_{batch}.csv"
    single_cells = list()
    idxs = list()
    for singleCell in cells:
        search = singleCell.split('rsem_mm9_output/')[-1].split(f'.{org}')[0]
        if search:
            idxs.append(search)
            df = pd.read_table(singleCell, sep='\t', index_col=0, header=0)
            df = df[['expected_count']]
            single_cells.append(df)
    matExpectedCounts = pd.concat(single_cells, ignore_index=False, axis=1)
    matExpectedCounts = matExpectedCounts.T
    matExpectedCounts.index = idxs
    matExpectedCounts.columns = symbols2namesmm9.loc[matExpectedCounts.columns,'gene_name']
    matExpectedCounts.to_csv(pathExpCounts, sep='\t',header=True, index=True)
    matExpectedCounts=matExpectedCounts.T
    matExpectedCounts['names'] = matExpectedCounts.index
    print(matExpectedCounts)
    matExpectedCounts = matExpectedCounts.groupby('names').sum()
    matExpectedCounts = matExpectedCounts.T
    matExpectedCounts.to_csv(f"{basePath}SC_{batch}/named_RSEM_{org}_matrix_expected_counts_{batch}_sum_by_genes.csv", sep='\t',header=True, index=True)
print ("End Program\n")