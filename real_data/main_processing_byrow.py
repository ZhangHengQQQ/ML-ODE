import numpy as np
import scipy.sparse
import h5py
import hdf5plugin
import os
os.environ["HDF5_PLUGIN_PATH"] = hdf5plugin.PLUGINS_PATH
import pandas as pd
from joblib import Parallel, delayed
from tqdm import tqdm




if __name__ == "__main__":

    path = 'open-problems-multimodal'

    ATAC_name = 'train_multi_inputs.h5'
    ATAC_h5 = h5py.File(path + '/' + ATAC_name, "r")
    ATAC_axis0 = ATAC_h5['train_multi_inputs/axis0']
    ATAC_axis1 = ATAC_h5['train_multi_inputs/axis1']
    ATAC_items = ATAC_h5["train_multi_inputs/block0_items"]
    ATAC_values = ATAC_h5["train_multi_inputs/block0_values"]

    RNA_name = 'train_multi_targets.h5'
    RNA_h5 = h5py.File(path + '/' + RNA_name, "r")
    RNA_axis0 = RNA_h5['train_multi_targets/axis0']
    RNA_axis1 = RNA_h5['train_multi_targets/axis1']
    RNA_items = RNA_h5["train_multi_targets/block0_items"]
    RNA_values = RNA_h5["train_multi_targets/block0_values"]


    metadata = pd.read_csv(path + '/' + 'metadata.csv')
    process_path = 'processed_data'
    rna_cell_ids = pd.read_csv(process_path + '/' + 'train_multi_targets.h5.cell_ids.csv', header=None).iloc[:, 0].tolist()
    atac_cell_ids = pd.read_csv(process_path + '/' + 'train_multi_inputs.h5.cell_ids.csv', header=None).iloc[:, 0].tolist()

    days = [2, 3, 4, 7]
    for day in days:
        cell_ids = metadata['cell_id'][metadata['day'] == day].tolist()

        # RNA数据+
        inter_rna_cell_ids = list(set(cell_ids) & set(rna_cell_ids))
        rna_cell_ids_idx = [rna_cell_ids.index(cell_id) for cell_id in tqdm(inter_rna_cell_ids)]
        zipped_lists = zip(rna_cell_ids_idx, inter_rna_cell_ids)
        sorted_pairs = sorted(zipped_lists)  # 根据第一个列表 (list1) 的顺序进行排序
        # 拆分成两个列表
        sorted_list1, sorted_list2 = zip(*sorted_pairs)
        # 转换为列表格式输出
        rna_cell_ids_idx_sorted = list(sorted_list1)
        inter_rna_cell_ids_sorted = list(sorted_list2)
        RNA_values_array = RNA_values[rna_cell_ids_idx_sorted, :]
        RNA_values_array = RNA_values_array.transpose()
        # sparse_RNA_data = scipy.sparse.csr_matrix(RNA_values_array.transpose())

        #ATAC数据
        inter_atac_cell_ids = list(set(cell_ids) & set(atac_cell_ids))
        atac_cell_ids_idx = [atac_cell_ids.index(cell_id) for cell_id in tqdm(inter_atac_cell_ids)]
        zipped_lists = zip(atac_cell_ids_idx, inter_atac_cell_ids)
        sorted_pairs = sorted(zipped_lists)  # 根据第一个列表 (list1) 的顺序进行排序
        # 拆分成两个列表
        sorted_list1, sorted_list2 = zip(*sorted_pairs)
        # 转换为列表格式输出
        atac_cell_ids_idx_sorted = list(sorted_list1)
        inter_atac_cell_ids_sorted = list(sorted_list2)
        ATAC_values_array = ATAC_values[atac_cell_ids_idx_sorted, :]
        ATAC_values_array = ATAC_values_array.transpose()
        # sparse_ATAC_data = scipy.sparse.csr_matrix(ATAC_values_array.transpose())

        # 保存数据
        np.savez(process_path + '/' + f'day_{day}_RNA_ATAC_data.npz',
                 RNA_data=RNA_values_array, ATAC_data=ATAC_values_array,
                 inter_rna_cell_ids_sorted=inter_rna_cell_ids_sorted, inter_atac_cell_ids_sorted=inter_atac_cell_ids_sorted)
        print(f'已完成{day}')

