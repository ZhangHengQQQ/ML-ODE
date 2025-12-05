import numpy as np
import scipy.sparse
import h5py
import hdf5plugin
import os

os.environ["HDF5_PLUGIN_PATH"] = hdf5plugin.PLUGINS_PATH
import pandas as pd
# import mygene
# from bioservices import Ensembl
# from bioservices import BioMart
import csv

if __name__ == "__main__":
    # data_path = 'open-problems-multimodal'
    data_path = "/home/zh/zhangheng_file/multi_timeseires_data/open-problems-multimodal"
    # read RNA
    RNA_name = 'train_multi_targets.h5'
    RNA_h5 = h5py.File(data_path + '/' + RNA_name, "r")
    RNA_axis0 = RNA_h5['train_multi_targets/axis0']
    RNA_axis1 = RNA_h5['train_multi_targets/axis1']
    RNA_items = RNA_h5["train_multi_targets/block0_items"]
    RNA_values = RNA_h5["train_multi_targets/block0_values"]

    RNA_axis1_array = np.array(RNA_axis1)
    cell_ids = [cellid.decode('utf-8') for cellid in RNA_axis1_array]
    cell_ids_dataframe = pd.DataFrame(cell_ids)
    cell_ids_dataframe.to_csv('processed_data/'+RNA_name + '.cell_ids.csv', index=False, header=False)

    RNA_axis0_arrqy = np.array(RNA_axis0)
    gene_ids = [geneid.decode('utf-8') for geneid in RNA_axis0_arrqy]
    gene_ids_dataframe = pd.DataFrame(gene_ids)

    csv_filename = 'processed_data/' + RNA_name + '.gene_ids.csv'
    gene_ids_dataframe.to_csv(csv_filename, index=False, header=False)




    # gene_ids.to_csv(csv_filename, index=False, header=False)

    # 使用mygene
    # mg = mygene.MyGeneInfo()
    # gene_info = mg.querymany(gene_ids, scopes='ensembl.gene', fields='symbol', species='human')
    # gene_name = [info.get("symbol") for info in gene_info]

    # 初始化 Ensembl 服务
    # ensembl = Ensembl()
    # for gene_id in gene_ids:
    #     result = ensembl.lookup(gene_id)
    #     print(gene_id, "->", result['display_name'])

    # RNA_axis0_arrqy = np.array(RNA_axis0)
    # RNA_axis1_array = np.array(RNA_axis1)
    # RNA_items_array = np.array(RNA_items)
    # RNA_values_array = np.array(RNA_values)
