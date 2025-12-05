import numpy as np
import scipy.sparse
import h5py
import hdf5plugin
import os
os.environ["HDF5_PLUGIN_PATH"] = hdf5plugin.PLUGINS_PATH
import pandas as pd

from tqdm import tqdm
import pickle

if __name__ == "__main__":
    path = 'open-problems-multimodal'
    # read Prot
    pre_Prot_path = 'result/'
    pre_Prot_name = 'citeseq_pred.pickle'
    pre_Prot_matedata = 'test_metadata.csv'
    # 以二进制读取模式打开文件
    with open(pre_Prot_path + pre_Prot_name, 'rb') as file:
        Prot_data_all = pickle.load(file).T
    Prot_matedata = pd.read_csv(pre_Prot_path+pre_Prot_matedata)

    Prot_name = 'train_cite_targets.h5'
    Prot_h5 = h5py.File(path + '/' + Prot_name, "r")
    Prot_axis0 = Prot_h5['train_cite_targets/axis0']
    Prot_axis1 = Prot_h5['train_cite_targets/axis1']
    Prot_items = Prot_h5["train_cite_targets/block0_items"]
    Prot_values = Prot_h5["train_cite_targets/block0_values"]

    # Prot_axis1_array = np.array(Prot_axis1)
    cell_ids = Prot_matedata['cell_id'].tolist()
    # cell_ids_dataframe = pd.DataFrame(cell_ids)
    # cell_ids_dataframe.to_csv(Prot_name + '.cell_ids.csv', index=False, header=False)

    Prot_axis0_arrqy = np.array(Prot_axis0)
    Prot_ids = np.array([Protid.decode('utf-8') for Protid in Prot_axis0_arrqy])
    Prot_pd = pd.DataFrame(Prot_ids)
    # Prot_pd.to_csv('Prot_id.csv', index=False, header=False)
    Prot_id_gene_name = pd.read_csv('processed_data/Prot_gene_id.csv')
    Prot_gene_name = Prot_id_gene_name['gene_name']
    ph = Prot_id_gene_name['hgnc_symbol']
    gene_name = [Prot_gene_name[ph == gi].item() for gi in Prot_pd.iloc[:, 0].tolist()]

    process_path = 'processed_data'
    data_path = "processed_data"
    meta_path = 'open-problems-multimodal'
    meta_data = pd.read_csv(meta_path + '/' + 'metadata.csv')
    cell_types = meta_data['cell_type'].unique()
    days = [2, 3, 4, 7]
    for day in days:
        load_data = np.load(data_path + '/' + f'day_{day}_RNA_ATAC_data_mean.npz', allow_pickle=True)
        RNA_mean = load_data['RNA_mean']
        ATAC_mean = load_data['ATAC_mean']
        inter_atac_cell_ids = load_data['inter_atac_cell_ids']
        inter_rna_cell_ids = load_data['inter_rna_cell_ids']
        RNA_ATAC_inter_gene_name = load_data['inter_gene_name'].tolist()
        inter_gene_name = list(set(RNA_ATAC_inter_gene_name) & set(gene_name))

        prot_gen_idx = [gene_name.index(gn) for gn in inter_gene_name]
        RNA_ATAC_gen_idx = [RNA_ATAC_inter_gene_name.index(gn) for gn in inter_gene_name]

        for cell_type in tqdm(cell_types):
            # 针对于Prot
            cell_idx_prot = (Prot_matedata['cell_type'] == cell_type) & (Prot_matedata['technology'] == 'citeseq') & (
                    Prot_matedata['day'] == day)
            Prot_cell_ids_cell_type = Prot_matedata['cell_id'][cell_idx_prot].tolist()
            cell_id_inter = [cell_ids.index(cell_id) for cell_id in tqdm(Prot_cell_ids_cell_type) if
                             cell_id in cell_ids]
            Prot_data = Prot_data_all[np.ix_(prot_gen_idx, cell_id_inter)]

            # 针对于RNA和ATAC
            cell_idx = (meta_data['cell_type'] == cell_type) & (meta_data['technology'] == 'multiome') & (
                    meta_data['day'] == day)
            cell_ids_cell_type = meta_data['cell_id'][cell_idx].tolist()
            cell_id_inter = [list(inter_atac_cell_ids).index(cell_id) for cell_id in tqdm(cell_ids_cell_type) if
                             cell_id in inter_atac_cell_ids]
            RNA_ATAC_data = np.stack((RNA_mean[np.ix_(RNA_ATAC_gen_idx, cell_id_inter)], ATAC_mean[np.ix_(RNA_ATAC_gen_idx, cell_id_inter)]), axis=2)

            np.savez(process_path + '/' + f'RNA_ATAC_Prot_cell_type_{cell_type}_day_{day}_data.npz',
                     RNA_ATAC_data=RNA_ATAC_data, Prot_data=Prot_data, RNA_ATAC_cell_id=cell_ids_cell_type,
                     Prot_cell_id=Prot_cell_ids_cell_type, gene_name=inter_gene_name)




