#!/usr/bin/env bash
# This script is used to download precomputed results
set -euo pipefail

# check gdown
if ! command -v gdown >/dev/null 2>&1; then
  echo "[INFO] gdown not found, installing..."
  python3 -m pip install -U gdown
fi

SR_ID="17HitP003tq37CGUWAydddi38G3ueVz71"

echo "downloading app_results.zip"

gdown "https://drive.google.com/uc?id=${SR_ID}" -O "app_results.zip"

unzip -n app_results.zip -d .

rm app_results.zip