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
    Prot_pd.to_csv('processed_data/Prot_id.csv', index=False, header=False)