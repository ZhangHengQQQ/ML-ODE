#!/usr/bin/env bash
# This script is used to download precomputed results
set -euo pipefail

# check gdown
if ! command -v gdown >/dev/null 2>&1; then
  echo "[INFO] gdown not found, installing..."
  python3 -m pip install -U gdown
fi

SR_ID="1Q37c3e5JvngkvD17GmcL_lWCMdorjWt9"

echo "downloading main_results.zip"

gdown "https://drive.google.com/uc?id=${SR_ID}" -O "main_results.zip"

unzip -n main_results.zip -d .

rm main_results.zip