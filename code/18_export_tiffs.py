#!/usr/bin/env python3
"""18_export_tiffs.py: Export Main Figures 1-6 and Supplementary Figures 1-3 as 300-DPI RGB LZW TIFFs."""
import os
from PIL import Image

BASE    = os.environ.get("PROJECT_DIR", ".")
FIG_DIR = os.environ.get("FIG_OUT_DIR", os.path.join(BASE, "analysis", "figures"))
DEST    = os.environ.get("TIFF_OUT_DIR", os.path.join(BASE, "analysis", "figures_tiff"))

DIR_MAIN = os.path.join(DEST, "main")
DIR_SUPP = os.path.join(DEST, "supplementary")
for d in (DIR_MAIN, DIR_SUPP):
    os.makedirs(d, exist_ok=True)


def to_tiff(src_path, dst_path):
    im = Image.open(src_path).convert("RGB")
    im.save(dst_path, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    chk = Image.open(dst_path)
    print(f"OK {os.path.basename(dst_path):28s} {chk.size[0]}x{chk.size[1]} {chk.mode} dpi={chk.info.get('dpi')}")


if __name__ == "__main__":
    for i in range(1, 7):
        to_tiff(os.path.join(FIG_DIR, f"Figure_{i}.png"), os.path.join(DIR_MAIN, f"Figure_{i}.tif"))
    for i in range(1, 4):
        to_tiff(os.path.join(FIG_DIR, f"Figure_S{i}.png"), os.path.join(DIR_SUPP, f"Supplementary_Figure_{i}.tif"))
    print("All 9 publication TIFFs exported successfully.")
