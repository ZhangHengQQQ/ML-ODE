# Processing data

Please run the appropriate python or R code in this order.

1. run `main_ATAC_genename.py` to get the ATAC number (RNA).
2. run `main_ATAC_gene_name.R` to convert the number to gene name.
3. run `main_RNA_genename.py` to get the number of the RNA.
4. run `main_RNAensg2name.R` to convert the number to gene name.
5. run `main_processing_byrow.py` to divide the data according to cell id days.
6. run `main_processing_bycol.py` to divide the data by genes.
7. run `main_Prot_processing.py` to get protein data.
8. run `npz2mat.py to` convert data to mat file.