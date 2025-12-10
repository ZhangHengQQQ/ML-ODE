import numpy as np
import scipy.sparse
import h5py
import hdf5plugin
import os
import pandas as pd
os.environ["HDF5_PLUGIN_PATH"] = hdf5plugin.PLUGINS_PATH
import pyranges as pr
from gtfparse import read_gtf
from pybiomart import Dataset
from joblib import Parallel, delayed
from tqdm import tqdm
from scipy.io import savemat
    # data_path = 'open-problems-multimodal'

def read_atec_peak(data_path, temp_path):
# read ATAC 读取每个peak的位置并保存为bed文件
    ATAC_name = 'train_multi_inputs.h5'
    ATAC_h5 = h5py.File(data_path + '/' + ATAC_name, "r")
    ATAC_axis0 = ATAC_h5['train_multi_inputs/axis0']
    ATAC_axis1 = ATAC_h5['train_multi_inputs/axis1']
    ATAC_items = ATAC_h5["train_multi_inputs/block0_items"]
    ATAC_values = ATAC_h5["train_multi_inputs/block0_values"]

    ATAC_axis1_array = np.array(ATAC_axis1)
    cell_ids = [cellid.decode('utf-8') for cellid in ATAC_axis1_array]
    cell_ids_dataframe = pd.DataFrame(cell_ids)
    cell_ids_dataframe.to_csv('processed_data/' + ATAC_name + '.cell_ids.csv', index=False, header=False)
    ATAC_axis0_arrqy = np.array(ATAC_axis0)

    # 假设ATAC-seq数据是一个列表，包含 'chr:start-end' 形式的峰位置信息
    atac_peaks = [peak.decode('utf-8').split(":") for peak in ATAC_axis0_arrqy]
    atac_bed = pd.DataFrame([(p[0], int(p[1].split('-')[0]), int(p[1].split('-')[1])) for p in atac_peaks],
                            columns=['chromosome', 'start', 'end'])
    # 保存为BED文件
    atac_bed.to_csv(temp_path + '/atac_peaks.bed', sep='\t', header=False, index=False)

# -------------------------------------------------
def atac_peak2genename(temp_path):
    # 将ATAC peak转换为基因名称
    # 将ATAC peak转换为基因名称
    # 1) 读 peaks (bed)
    peaks = pr.read_bed(temp_path+"/atac_peaks.bed")
    peaksdf = peaks.df
    peaksdf['se'] = peaksdf['Start'].astype(str)+'-'+peaksdf['End'].astype(str)
    # 2) 读 GTF 注释（hg38）
    gtf = read_gtf("gencode.v43.basic.annotation.gtf")  # 你需要自己准备hg38 gtf
    gtf_row_gene = gtf.filter(gtf["feature"] == "gene")
    genes = gtf_row_gene[["seqname","start","end","gene_id","gene_name"]]
    # genes = gtf[gtf["feature"] == "gene"][["seqname","start","end","gene_id","gene_name"]]
    genes.columns = ["Chromosome","Start","End","gene_id","gene_name"]
    genes = pr.PyRanges(genes.to_pandas())

    # 3) 找最近基因（或用 join 看重叠）
    nearest = peaks.nearest(genes)   # 最近基因
    df = nearest.df
    df['se'] = df['Start'].astype(str)+'-'+df['End'].astype(str)
    df_unique = df.drop_duplicates(subset="se")
    # 4) 整理出 ENSEMBL / SYMBOL / geneId
    df_merge = peaksdf.merge(df_unique, on='se', how='left', sort=False)
    gene_names = df_merge[["gene_id","gene_name"]].rename(
        columns={"gene_id":"ENSEMBL", "gene_name":"SYMBOL"}
    )
    gene_names.to_csv(temp_path + "/train_multi_input.h5.gene_name.csv", index=False)

def read_mrna_name(data_path, temp_path):
    # 读取mrna数据并保存基因名和细胞id
    # read RNA
    RNA_name = 'train_multi_targets.h5'
    RNA_h5 = h5py.File(data_path + '/' + RNA_name, 'r')
    RNA_axis0 = RNA_h5['train_multi_targets/axis0']
    RNA_axis1 = RNA_h5['train_multi_targets/axis1']
    RNA_items = RNA_h5["train_multi_targets/block0_items"]
    RNA_values = RNA_h5["train_multi_targets/block0_values"]

    RNA_axis1_array = np.array(RNA_axis1)
    cell_ids = [cellid.decode('utf-8') for cellid in RNA_axis1_array]
    cell_ids_dataframe = pd.DataFrame(cell_ids)
    cell_ids_dataframe.to_csv(temp_path + '/'+RNA_name + '.cell_ids.csv', index=False, header=False)

    RNA_axis0_arrqy = np.array(RNA_axis0)
    gene_ids = [geneid.decode('utf-8') for geneid in RNA_axis0_arrqy]
    gene_ids_dataframe = pd.DataFrame(gene_ids)

    csv_filename = temp_path + '/' + RNA_name + '.gene_ids.csv'
    gene_ids_dataframe.to_csv(csv_filename, index=False, header=False)

def mrna_name_convert(temp_path):
    # 读取包含 Ensembl Gene ID 的数据
    data = pd.read_csv(temp_path + "/train_multi_targets.h5.gene_ids.csv", header=None, names=["Gene stable ID"])
    # 连接到 Ensembl 数据集
    dataset = Dataset(name='hsapiens_gene_ensembl', host='http://www.ensembl.org')
    # 查询基因符号 (HGNC Symbol) 和 Entrez Gene ID
    # gene_symbols = dataset.query(
    #     attributes=['ensembl_gene_id', 'hgnc_symbol', 'entrezgene_id'],
    #     filters={'ensembl_gene_id': data['ensembl_gene_id'].tolist()}
    # )
    gene_symbols = dataset.query(
        attributes=['ensembl_gene_id', 'hgnc_symbol', 'entrezgene_id']
    )
    gene_unique = gene_symbols.drop_duplicates(subset="Gene stable ID")
    merged = data.merge(gene_unique, on="Gene stable ID", how="left", sort=False)
    # 保存结果到新的 CSV 文件
    merged.to_csv(temp_path + "/train_multi_targets.h5.gene_name.csv", index=False)
    # 查看转换结果
    print(gene_symbols)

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

    # 获取 RNA 的值并处理
    curr_gen_rna = RNA_values[row_idx, :].squeeze()
    if curr_gen_rna.ndim == 1:  # 如果只有一个行索引
        return gene_idx, curr_gen_rna
    else:  # 如果多个行索引，计算它们的平均值
        return gene_idx, np.mean(curr_gen_rna, axis=0)


def processing_data_byrow(data_path, temp_path):

    path = 'open-problems-multimodal'

    ATAC_name = 'train_multi_inputs.h5'
    ATAC_h5 = h5py.File(data_path + '/' + ATAC_name, "r")
    ATAC_axis0 = ATAC_h5['train_multi_inputs/axis0']
    ATAC_axis1 = ATAC_h5['train_multi_inputs/axis1']
    ATAC_items = ATAC_h5["train_multi_inputs/block0_items"]
    ATAC_values = ATAC_h5["train_multi_inputs/block0_values"]

    RNA_name = 'train_multi_targets.h5'
    RNA_h5 = h5py.File(data_path + '/' + RNA_name, "r")
    RNA_axis0 = RNA_h5['train_multi_targets/axis0']
    RNA_axis1 = RNA_h5['train_multi_targets/axis1']
    RNA_items = RNA_h5["train_multi_targets/block0_items"]
    RNA_values = RNA_h5["train_multi_targets/block0_values"]


    metadata = pd.read_csv(data_path + '/' + 'metadata.csv')
    process_path = 'processed_data'
    rna_cell_ids = pd.read_csv(temp_path + '/' + 'train_multi_targets.h5.cell_ids.csv', header=None).iloc[:, 0].tolist()
    atac_cell_ids = pd.read_csv(temp_path + '/' + 'train_multi_inputs.h5.cell_ids.csv', header=None).iloc[:, 0].tolist()

    days = [2, 3, 4, 7]
    for day in days:
        print("processing_data_byrow" + f"day: {day}")
        cell_ids = metadata['cell_id'][metadata['day'] == day].tolist()
        print('正在处理RNA数据')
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
        print('正在处理ATAC数据')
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
        print('正在保存数据')
        # 保存数据
        np.savez(temp_path + '/' + f'day_{day}_RNA_ATAC_data.npz',
                 RNA_data=RNA_values_array, ATAC_data=ATAC_values_array,
                 inter_rna_cell_ids_sorted=inter_rna_cell_ids_sorted, inter_atac_cell_ids_sorted=inter_atac_cell_ids_sorted)
        print(f'已完成{day}')




def processing_data_bycol(temp_path):
    days = [2, 3, 4, 7]
    all_atac_gene_name = pd.read_csv(temp_path + '/train_multi_input.h5.gene_name.csv')['SYMBOL']
    all_rna_gene_name = pd.read_csv(temp_path + '/train_multi_targets.h5.gene_name.csv')['HGNC symbol']
    inter_gene_name = list(set(all_atac_gene_name) & set(all_rna_gene_name))
    for day in days:
        print("processing_data_bycol" + f"day: {day}")
        # 载入数据
        load_data = np.load(temp_path + '/' + f'day_{day}_RNA_ATAC_data.npz', allow_pickle=True)
        sparse_RNA_data = load_data['RNA_data']
        sparse_ATAC_data = load_data['ATAC_data']
        inter_rna_cell_ids = load_data['inter_rna_cell_ids_sorted']
        inter_atac_cell_ids = load_data['inter_atac_cell_ids_sorted']
        print('开始处理ATAC')
        # 新建ATAC和RNA数据
        cell_num = len(inter_atac_cell_ids)
        gene_num = len(inter_gene_name)
        ATAC_mean = np.zeros((gene_num, cell_num))
        RNA_mean = np.zeros((gene_num, cell_num))

        ATAC_gene_to_row_idx = {gene: all_atac_gene_name[all_atac_gene_name == gene].index.tolist() for gene in
                           tqdm(inter_gene_name)}

        ATAC_results = []
        for gene_idx, gene_name in tqdm(enumerate(inter_gene_name), total=len(inter_gene_name)):
            res = ATAC_process_gene(gene_idx, gene_name, ATAC_gene_to_row_idx, sparse_ATAC_data)
            ATAC_results.append(res)

        for gene_idx, result in ATAC_results:
            if result is not None:
                ATAC_mean[gene_idx, :] = result
        print('开始处理RNA')
        # -------------------------------------
        RNA_gene_to_row_idx = {gene: all_rna_gene_name[all_rna_gene_name == gene].index.tolist() for gene in
                                tqdm(inter_gene_name)}

        RNA_results = []
        for gene_idx, gene_name in tqdm(enumerate(inter_gene_name), total=len(inter_gene_name)):
            res = RNA_process_gene(gene_idx, gene_name, RNA_gene_to_row_idx, sparse_RNA_data)
            RNA_results.append(res)

        for gene_idx, result in RNA_results:
            if result is not None:
                RNA_mean[gene_idx, :] = result
        print('开始保存数据')
        np.savez(temp_path + '/' + f'day_{day}_RNA_ATAC_data_mean.npz',
                 RNA_mean=RNA_mean, ATAC_mean=ATAC_mean, inter_rna_cell_ids=inter_rna_cell_ids,
                 inter_atac_cell_ids=inter_atac_cell_ids, inter_gene_name=inter_gene_name)
        print(f"第{day}天已完成")
def npz2mat(temp_path, save_path):
    cell_type = 'HSC'
    num_sample = 500
    # cell_type = 'HSC'
    days = [2, 3, 4, 7]
    gene_name_s = []
    RNA_ATAC_cell_id_s = []
    Prot_cell_id_s = []
    RNA_ATAC_data_s = []
    process_path = 'processed_data/'
    RNA_data = []
    ATAC_data = []
    Prot_data = []
    for day in days:
        file_name = f'RNA_ATAC_Prot_cell_type_{cell_type}_day_{day}_data.npz'
        RNA_ATAC_Prot_cell_type_day_data = np.load(temp_path + file_name, allow_pickle=True)
        RNA_ATAC_data = RNA_ATAC_Prot_cell_type_day_data['RNA_ATAC_data']
        RNA_data.append(RNA_ATAC_data[:, :, 0])
        ATAC_data.append(RNA_ATAC_data[:, :, 1])
        Prot_data.append(RNA_ATAC_Prot_cell_type_day_data['Prot_data'])
        RNA_ATAC_cell_id_s.append(RNA_ATAC_Prot_cell_type_day_data['RNA_ATAC_cell_id'])
        Prot_cell_id_s.append(RNA_ATAC_Prot_cell_type_day_data['Prot_cell_id'])
        gene_name_s.append(RNA_ATAC_Prot_cell_type_day_data['gene_name'])

    gene_name = list(gene_name_s[0])
    gene_name = list(map(str, gene_name))

    RNA_ATAC_Prot_data_time = np.empty((num_sample, len(gene_name), len(days), 3))

    for i in range(len(days)):
        RNA_time = RNA_data[i]
        ATAC_time = ATAC_data[i]
        RNA_ATAC_cell_num = RNA_time.shape[1]
        RNA_ATAC_per_cell = int(RNA_ATAC_cell_num / num_sample)

        Prot_time = Prot_data[i]
        Prot_cell_num = Prot_time.shape[1]
        Prot_per_cell = int(Prot_cell_num / num_sample)

        for j in range(num_sample):
            RNA_ATAC_Prot_data_time[j, :, i, 0] = RNA_time[:, j * RNA_ATAC_per_cell:(j + 1) * RNA_ATAC_per_cell].mean(axis=1)
            RNA_ATAC_Prot_data_time[j, :, i, 1] = ATAC_time[:, j * RNA_ATAC_per_cell:(j + 1) * RNA_ATAC_per_cell].mean(axis=1)
            RNA_ATAC_Prot_data_time[j, :, i, 2] = Prot_time[:, j * Prot_per_cell:(j + 1) * Prot_per_cell].mean(axis=1)


    # 删除零多的基因
    om1 = RNA_ATAC_Prot_data_time[:, :, :, 0]
    norm_list1 = []
    for i in range(om1.shape[1]):
        om1_gen = om1[:, i, :]
        norm_list1.append(np.linalg.norm(om1_gen, 'fro'))

    om2 = RNA_ATAC_Prot_data_time[:, :, :, 1]
    norm_list2 = []
    for i in range(om2.shape[1]):
        om2_gen = om2[:, i, :]
        norm_list2.append(np.linalg.norm(om2_gen, 'fro'))

    om3 = RNA_ATAC_Prot_data_time[:, :, :, 2]
    norm_list3 = []
    for i in range(om3.shape[1]):
        om3_gen = om3[:, i, :]
        norm_list3.append(np.linalg.norm(om3_gen, 'fro'))

    norm_list1 = np.array(norm_list1)
    norm_list2 = np.array(norm_list2)
    norm_list3 = np.array(norm_list3)
    th = 1
    zeros_idx1 = norm_list1 > th
    zeros_idx2 = norm_list2 > th
    zeros_idx3 = norm_list3 > th
    zeros_idx = np.logical_and(np.logical_and(zeros_idx1, zeros_idx2), zeros_idx3)

    RNA_ATAC_Prot_data_time = RNA_ATAC_Prot_data_time[:, zeros_idx, :, :]
    gene_name = np.array(gene_name)[zeros_idx]

    savemat(save_path + f"/RNA_ATAC_Prot_{cell_type}_real_data.mat", {"RNA_ATAC_data_time": RNA_ATAC_Prot_data_time,
                                    "gene_name": gene_name})
    

data_path = "/home/zh/zhangheng_file/multi_timeseires_data/open-problems-multimodal"
temp_path = "processed_data/"
save_path = "data/"
# read_atec_peak(data_path, temp_path)
# atac_peak2genename(temp_path)
# read_mrna_name(data_path, temp_path)
# mrna_name_convert(temp_path)
# processing_data_byrow(data_path, temp_path)
processing_data_bycol(temp_path)
# npz2mat(temp_path, save_path)
