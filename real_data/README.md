This directory contains all files related to real data. The folder structure is as follows:
```text
.
├── data                                    # All processed data used to construct the regulatory network
├── open-problems-multimodal                # Unprocessed raw data, needs to be downloaded from the internet
├── processed_data                          # Intermediate data generated during data processing
├── grn_databases                           # Multiple databases used as GRN labels
├── result                                  # Constructed gene regulatory networks
├── gencode.v43.basic.annotation.gtf        # Data used when parsing mRNA or ATAC
├── pipeline.py                             # The specific pipeline for processing real data
└── README.md
```

**Note:** We have already preprocessed the real data and stored it in the `data/` directory, so it can be used directly. You may also reprocess the data by following the instructions below if needed.

-------------------
Before processing the data, please configure the Python environment with the following dependencies:
#### Environment
- Python: `3.10.19`
#### Dependencies
```text
h5py=3.15.1
hdf5plugin=6.0.0
pandas=2.3.3
pyranges=0.1.4
gtfparse=2.5.0
pybiomart=0.2.0
joblib=1.5.2
tqdm=4.67.1
scipy=1.15.3
```
After the environment is properly set up, run the following command.

The processed data will be saved in the `data/` directory.

Run the following code with the current directory set to `ml-ode-code-jasa/real_data`.
```bash
python pipeline.py
```