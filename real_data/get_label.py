#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import pandas as pd
import numpy as np

def build_grn_from_databases(subdata_path = 'real_data/data/subdata.txt'):
    # ==============================
    # 路径配置
    # ==============================
   
    databases = {
        'RegNetwork': {
            'path': 'real_data/grn_databases/RegNetwork 2025.txt',
            'sep': '\t',
            'has_header': True,
            'tf_col': 0,      # 调控子列
            'target_col': 2   # 被调控基因列
        },
        'DoRothEA': {
            'path': 'real_data/grn_databases/DoRothEA/DoRothEA.csv',
            'sep': ',',
            'has_header': True,
            'tf_col': 1,
            'target_col': 2
        },
        'KEGG': {
            'path': 'real_data/grn_databases/kegg/KEGG_human_network_2022.csv',
            'sep': ',',
            'has_header': True,
            'tf_col': 1,
            'target_col': 3
        },
        'TRRUST': {
            'path': 'real_data/grn_databases/TRRUST/trrust_rawdata.human.tsv',
            'sep': '\t',
            'has_header': False,
            'tf_col': 0,
            'target_col': 1
        }
    }
    
    output_dir = 'real_data/data'
    os.makedirs(output_dir, exist_ok=True)

    # ==============================
    # 1. 读取 subdata.txt 获取基因列表
    # ==============================
    print("正在读取 subdata.txt ...")
    subdata_df = pd.read_csv(subdata_path, sep='\t', index_col=0)
    genes = subdata_df.index.tolist()  # 行名 = 基因列表
    n_genes = len(genes)
    
    print(f"从 subdata.txt 读取到 {n_genes} 个基因")
    print(f"前10个基因: {genes[:10]}")

    # 创建基因索引字典（便于快速查找）
    gene_to_idx = {gene: idx for idx, gene in enumerate(genes)}

    # ==============================
    # 2. 处理每个数据库，构建GRN
    # ==============================
    for db_name, db_config in databases.items():
        print(f"\n{'='*60}")
        print(f"正在处理 {db_name} 数据库...")
        print(f"{'='*60}")

        # 读取数据库文件
        try:
            if db_config['has_header']:
                db_df = pd.read_csv(db_config['path'], sep=db_config['sep'])
            else:
                db_df = pd.read_csv(db_config['path'], sep=db_config['sep'], header=None)
            
            print(f"✓ 读取成功，共 {len(db_df)} 条调控关系")
        except Exception as e:
            print(f"✗ 读取失败: {e}")
            continue

        # 提取调控关系：(调控子, 被调控基因)
        tf_col = db_config['tf_col']
        target_col = db_config['target_col']
        
        tfs = db_df.iloc[:, tf_col].astype(str).str.upper()
        targets = db_df.iloc[:, target_col].astype(str).str.upper()
        
        regulatory_pairs = set(zip(tfs, targets))
        print(f"提取到 {len(regulatory_pairs)} 条调控关系")

        # 过滤：只保留两端都在基因列表中的调控关系
        gene_set = set(g.upper() for g in genes)
        valid_pairs = [
            (tf, target) for tf, target in regulatory_pairs 
            if tf in gene_set and target in gene_set
        ]
        
        print(f"在基因列表中匹配到 {len(valid_pairs)} 条调控关系")

        # ==============================
        # 3. 构建GRN矩阵
        # ==============================
        GRN = np.zeros((n_genes, n_genes), dtype=np.int8)

        for tf, target in valid_pairs:
            # 查找基因索引（需要case-insensitive匹配）
            tf_idx = None
            target_idx = None
            
            for i, gene in enumerate(genes):
                if gene.upper() == tf.upper():
                    tf_idx = i
                if gene.upper() == target.upper():
                    target_idx = i
            
            if tf_idx is not None and target_idx is not None:
                GRN[tf_idx, target_idx] = 1

        # ==============================
        # 4. 保存GRN矩阵为 {}_B_test.txt
        # ==============================
        output_path = os.path.join(output_dir, f'{db_name}_B_test.txt')
        
        GRN_df = pd.DataFrame(GRN, index=genes, columns=genes)
        GRN_df.to_csv(output_path, sep='\t', index=True, header=True)
        
        print(f"✓ 保存完成: {output_path}")
        print(f"  矩阵维度: {GRN_df.shape}")
        print(f"  非零元素（调控关系）: {(GRN_df == 1).sum().sum()}")
        print(f"  调控关系密度: {(GRN_df == 1).sum().sum() / (n_genes * n_genes) * 100:.4f}%")

    # ==============================
    # 5. 最终统计
    # ==============================
    print(f"\n{'='*60}")
    print("所有GRN构建完成！")
    print(f"{'='*60}")
    print(f"输出目录: {output_dir}")
    print("生成的文件:")
    print("  - RegNetwork_B_test.txt")
    print("  - DoRothEA_B_test.txt")
    print("  - KEGG_B_test.txt")
    print("  - TRRUST_B_test.txt")

# ==============================
# 主程序
# ==============================
if __name__ == "__main__":
    build_grn_from_databases('real_data/data/gene_name.csv')