import numpy as np
import scipy.sparse
import h5py
import hdf5plugin
import os
os.environ["HDF5_PLUGIN_PATH"] = hdf5plugin.PLUGINS_PATH
import pandas as pd
from joblib import Parallel, delayed
from tqdm import tqdm

def ATAC_process_gene(gene_idx, gene_name, gene_to_row_idx, ATAC_values):
    # 查找基因对应的行索引
    row_idx = gene_to_row_idx.get(gene_name, [])
    if len(row_idx) == 0:
        print(f"Gene {gene_name} not found!")
        return gene_idx, ATAC_values[0, :].squeeze()  # 返回 None 表示没有结果

    # 获取 ATAC 的值并处理
    curr_gen_atac = ATAC_values[row_idx, :].squeeze()
    if curr_gen_atac.ndim == 1:  # 如果只有一个行索引
        return gene_idx, curr_gen_atac
    else:  # 如果多个行索引，计算它们的平均值
        return gene_idx, np.mean(curr_gen_atac, axis=0)

def RNA_process_gene(gene_idx, gene_name, gene_to_row_idx, RNA_values):
    # 查找基因对应的行索引
    row_idx = gene_to_row_idx.get(gene_name, [])
    if len(row_idx) == 0:
        print(f"Gene {gene_name} not found!")
        return gene_idx, RNA_values[0, :].squeeze()  # 返回 None 表示没有结果

    # 获取 ATAC 的值并处理
    curr_gen_rna = RNA_values[row_idx, :].squeeze()
    if curr_gen_rna.ndim == 1:  # 如果只有一个行索引
        return gene_idx, curr_gen_rna
    else:  # 如果多个行索引，计算它们的平均值
        return gene_idx, np.mean(curr_gen_rna, axis=0)


if __name__ == "__main__":

    path = 'open-problems-multimodal'
    process_path = 'processed_data'
    days = [2, 3, 4, 7]

    all_atac_gene_name = pd.read_csv('processed_data/train_multi_input.h5.gene_name.csv')['SYMBOL']
    all_rna_gene_name = pd.read_csv('processed_data/train_multi_targets.h5.gene_name.csv')['gene_name']
    inter_gene_name = list(set(all_atac_gene_name) & set(all_rna_gene_name))

    for day in days:
        # 载入数据
        load_data = np.load(process_path + '/' + f'day_{day}_RNA_ATAC_data.npz', allow_pickle=True)
        sparse_RNA_data = load_data['RNA_data']
        sparse_ATAC_data = load_data['ATAC_data']
        inter_rna_cell_ids = load_data['inter_rna_cell_ids_sorted']
        inter_atac_cell_ids = load_data['inter_atac_cell_ids_sorted']

        # 新建ATAC和RNA数据
        cell_num = len(inter_atac_cell_ids)
        gene_num = len(inter_gene_name)
        ATAC_mean = np.zeros((gene_num, cell_num))
        RNA_mean = np.zeros((gene_num, cell_num))


        ATAC_gene_to_row_idx = {gene: all_atac_gene_name[all_atac_gene_name == gene].index.tolist() for gene in
                           tqdm(inter_gene_name)}

        ATAC_results = Parallel(n_jobs=-1)(
            delayed(ATAC_process_gene)(gene_idx, gene_name, ATAC_gene_to_row_idx, sparse_ATAC_data)
            for gene_idx, gene_name in tqdm(enumerate(inter_gene_name), total=len(inter_gene_name)))
        for gene_idx, result in ATAC_results:
            if result is not None:
                ATAC_mean[gene_idx, :] = result

        # -------------------------------------
        RNA_gene_to_row_idx = {gene: all_rna_gene_name[all_rna_gene_name == gene].index.tolist() for gene in
                                tqdm(inter_gene_name)}

        RNA_results = Parallel(n_jobs=-1)(
            delayed(RNA_process_gene)(gene_idx, gene_name, RNA_gene_to_row_idx, sparse_RNA_data)
            for gene_idx, gene_name in tqdm(enumerate(inter_gene_name), total=len(inter_gene_name)))
        for gene_idx, result in RNA_results:
            if result is not None:
                RNA_mean[gene_idx, :] = result


        np.savez(process_path + '/' + f'day_{day}_RNA_ATAC_data_mean.npz',
                 RNA_mean=RNA_mean, ATAC_mean=ATAC_mean, inter_rna_cell_ids=inter_rna_cell_ids,
                 inter_atac_cell_ids=inter_atac_cell_ids, inter_gene_name=inter_gene_name)

    # for gene_idx, gene_name in enumerate(inter_gene_name):
    #     print(gene_idx)
    #     row_idx = gene_to_row_idx.get(gene_name, [])
    #     if len(row_idx) == 0:
    #         print(f"Gene {gene_name} not found!")
    #         continue
    #     curr_gen_atac = sparse_ATAC_data[row_idx, :].squeeze()
    #     if curr_gen_atac.ndim == 1:  # 如果只有一个行索引
    #         ATAC_mean[gene_idx, :] = curr_gen_atac
    #     else:  # 如果多个行索引，计算它们的平均值
    #         ATAC_mean[gene_idx, :] = np.mean(curr_gen_atac, axis=0)
