import numpy as np
import scipy.sparse
import h5py
import hdf5plugin
import os
os.environ["HDF5_PLUGIN_PATH"] = hdf5plugin.PLUGINS_PATH
import pandas as pd


if __name__ == "__main__":

    # data_path = 'open-problems-multimodal'
    data_path = "/home/zh/zhangheng_file/multi_timeseires_data/open-problems-multimodal"


    # read ATAC
    ATAC_name = 'train_multi_inputs.h5'
    ATAC_h5 = h5py.File(data_path + '/' + ATAC_name, "r")
    ATAC_axis0 = ATAC_h5['train_multi_inputs/axis0']
    ATAC_axis1 = ATAC_h5['train_multi_inputs/axis1']
    ATAC_items = ATAC_h5["train_multi_inputs/block0_items"]
    ATAC_values = ATAC_h5["train_multi_inputs/block0_values"]

    ATAC_axis1_array = np.array(ATAC_axis1)
    cell_ids = [cellid.decode('utf-8') for cellid in ATAC_axis1_array]
    cell_ids_dataframe = pd.DataFrame(cell_ids)
    cell_ids_dataframe.to_csv('real_data/processed_data/' + ATAC_name + '.cell_ids.csv', index=False, header=False)

    ATAC_axis0_arrqy = np.array(ATAC_axis0)

    # 假设ATAC-seq数据是一个列表，包含 'chr:start-end' 形式的峰位置信息
    atac_peaks = [peak.decode('utf-8').split(":") for peak in ATAC_axis0_arrqy]
    atac_bed = pd.DataFrame([(p[0], int(p[1].split('-')[0]), int(p[1].split('-')[1])) for p in atac_peaks],
                            columns=['chromosome', 'start', 'end'])
    # 保存为BED文件
    atac_bed.to_csv('real_data/processed_data/atac_peaks.bed', sep='\t', header=False, index=False)


