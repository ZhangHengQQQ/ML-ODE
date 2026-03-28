#!/usr/bin/env bash
set -euo pipefail

# 检查 gdown
if ! command -v gdown >/dev/null 2>&1; then
  echo "[INFO] gdown not found, installing..."
  python3 -m pip install --user -U gdown
fi

SR_ID="1JK7O64tONNNn9F5vWVRcZBwi-idoqtad"

echo "即将下载simulation result"

./gdown-portable "https://drive.google.com/uc?id=${SR_ID}" -O "download/simulation_result.zip"
unzip -n download/simulation_result.zip -d .
