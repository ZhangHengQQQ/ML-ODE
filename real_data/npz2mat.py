import numpy as np
from scipy.io import savemat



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
    RNA_ATAC_Prot_cell_type_day_data = np.load(process_path + file_name, allow_pickle=True)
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

savemat(f"data/RNA_ATAC_Prot_{cell_type}_real_data.mat", {"RNA_ATAC_data_time": RNA_ATAC_Prot_data_time,
                                  "gene_name": gene_name})
