#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
3D rendering of white matter tract atlases (glass brain + CSV-based colouring) - general-purpose version
===========================================================

Three atlas formats are supported (--atlas):
  (1) 3D integer label map: 0 = background, 1..N = individual tracts (e.g. XTRACT maxprob5 or JHU).
  (2) 4D probability map: volume k = label k+1 (e.g. XTRACT xtract-tract-atlases-prob-1mm.nii.gz).
      Each tract surface is extracted at (--prob-thr x its maximum value); tracts may overlap.
  (3) Directory: one NIfTI per tract, optionally in subdirectories (e.g. HCP1065 prob/ or avg_tracts nifti/).
      Binary masks are used directly; probability maps are thresholded with --prob-thr. If --lut is supplied,
      filenames are matched to LUT labels; otherwise IDs are assigned in filename order.

Values CSV (--csv): the label column may contain numeric IDs, abbreviations or full names (requires --lut). Matching ignores case and punctuation.
LUT (--lut): CSV/TSV with id in the first column; short/name and other name columns provide aliases. FSL XML is also supported.
If the available tracts are unknown, use --write-template to generate a CSV listing all tracts.

Dependencies
----
    pip install nibabel numpy pandas scipy scikit-image pyvista matplotlib

Output: --out figure.pdf / figure.svg defaults to fully vector graphics (text, colourbar and meshes).
--pdf-mode hybrid uses PyVista lighting and transparency; the 3D components are raster images.
--lighting matte (default) removes specular highlights; flat disables shading; glossy restores the original lighting.
--vector-decimate 0 retains the full mesh (fully vector PDFs may be very large).
The vector branch does not require an OpenGL window; triangle occlusion and lighting are approximate.
Headless Linux servers: xvfb-run -a python plot_wm_atlas_3d.py ... (or add --xvfb).

Examples
----
  # XTRACT (bundled with FSL, 42 tracts)
  python plot_wm_atlas_3d.py --atlas $FSLDIR/data/atlases/XTRACT/xtract-tract-atlases-prob-1mm.nii.gz \
      --lut lut/xtract42_lut.csv --template $FSLDIR/data/standard/MNI152_T1_1mm_brain.nii.gz \
      --csv csv/xtract42_values_example.csv --label-col short --value-col value \
      --title FA --out FA_xtract.png

  # HCP1065 probabilistic atlas (64 tracts, one file per tract)
  python plot_wm_atlas_3d.py --atlas atlas/hcp1065_prob64 --prob-thr 0.85 \
      --lut lut/hcp1065_prob64_lut.csv --template atlas/MNI152NLin2009aAsym_brain_mask.nii.gz \
      --csv csv/hcp1065_prob64_values_example.csv --label-col short --value-col value \
      --title FA --out FA_hcp1065.png

  # Generate a CSV template
  python plot_wm_atlas_3d.py --atlas atlas/hcp1065_prob64 --lut lut/hcp1065_prob64_lut.csv \
      --write-template my_values.csv
"""

import argparse
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import nibabel as nib
from scipy import ndimage
from skimage import measure
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.collections import PolyCollection
import pyvista as pv


# --------------------------------------------------------------------------- #
# Arguments
# --------------------------------------------------------------------------- #
def parse_args():
    p = argparse.ArgumentParser(
        description="3D rendering of white matter atlases with tract colours mapped from CSV values",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # Inputs
    p.add_argument("--atlas", required=True,
                   help="Three formats: (1) 3D integer label NIfTI; (2) 4D probability map (volume k maps to label k+1, "
                        "e.g. XTRACT); (3) directory containing one NIfTI per tract (e.g. HCP1065, including subdirectories)")
    p.add_argument("--prob-thr", type=float, default=0.3,
                   help="Isosurface threshold for 4D probability maps (fraction of each tract maximum, 0-1); higher values produce thinner tracts")
    p.add_argument("--csv", default=None, help="CSV containing regional values")
    p.add_argument("--write-template", default=None,
                   help="Write a CSV template listing all tracts from the atlas (and LUT), then exit")
    p.add_argument("--template", default=None,
                   help="Brain template or brain mask NIfTI for the glass brain shell (optional)")
    p.add_argument("--template-thr", type=float, default=None,
                   help="Template binarisation threshold; defaults to the 10th percentile of nonzero voxel intensities")
    p.add_argument("--lut", default=None,
                   help="Label lookup table (FSL XML or CSV/TSV/TXT with id,name); required when the CSV uses names")
    p.add_argument("--xml-index-offset", type=int, default=0,
                   help="Offset between FSL XML index and image label value: image value = index + offset. "
                        "Use 0 for JHU-labels.xml and 1 for JHU-tracts.xml, Harvard-Oxford, etc.")
    # CSV columns
    p.add_argument("--label-col", default="label",
                   help="CSV label column name (numeric ID or region name)")
    p.add_argument("--value-col", default="value", help="CSV numeric value column name")
    p.add_argument("--sep", default=None, help="CSV delimiter; automatically detected by default")
    p.add_argument("--exclude", type=int, nargs="*", default=[0],
                   help="Label values to exclude from rendering")
    p.add_argument("--exclude-regex", default=None,
                   help="Exclude tracts by name (case-insensitive regex), e.g. '^CN|Cerebellum|Vermis'")
    p.add_argument("--erode-mm", type=float, default=0.0,
                   help="Erode each tract mask by this many millimetres (1-2 recommended for dense masks such as HCP1065)")
    p.add_argument("--hide-missing", action="store_true",
                   help="Hide labels without CSV values (otherwise rendered in light grey)")
    # Colours
    p.add_argument("--cmap", default="white_red",
                   help="Colormap: white_red (default, white to dark red, matching the reference figure) or any Matplotlib colormap name")
    p.add_argument("--vmin", type=float, default=0.0, help="Lower colour scale limit")
    p.add_argument("--vmax", type=float, default=None, help="Upper colour scale limit; defaults to the maximum data value")
    p.add_argument("--missing-color", default="#d3d7de", help="Colour for labels without values")
    p.add_argument("--cbar-label", default="Count", help="Colourbar title")
    p.add_argument("--cbar-all-ticks", action="store_true",
                   help="Show all colourbar ticks (default: only vmin/vmax, matching the reference figure)")
    p.add_argument("--title", default="", help="Figure title, e.g. FA")
    # Meshes
    p.add_argument("--sigma", type=float, default=1.0,
                   help="Gaussian smoothing sigma (voxels) applied to each label before marching cubes")
    p.add_argument("--smooth-iter", type=int, default=30,
                   help="Number of Taubin mesh smoothing iterations (0 = no smoothing)")
    p.add_argument("--min-voxels", type=int, default=20, help="Skip labels with fewer than this many voxels")
    p.add_argument("--shell-sigma", type=float, default=2.0, help="Gaussian smoothing sigma for the glass brain shell")
    p.add_argument("--shell-decimate", type=float, default=0.7,
                   help="Shell mesh decimation fraction (0-0.95; higher values retain fewer faces)")
    # Rendering
    p.add_argument("--shell-opacity", type=float, default=0.10, help="Glass brain shell opacity")
    p.add_argument("--shell-color", default="#fafafa", help="Glass brain shell colour")
    p.add_argument("--tract-opacity", type=float, default=1.0, help="White matter tract opacity")
    p.add_argument("--lighting", choices=["matte", "flat", "glossy"], default="matte",
                   help="Lighting style: matte (no specular highlights), flat (unshaded CSV colours), or glossy (original lighting)")
    p.add_argument("--bg", default="transparent",
                   help="Background colour (transparent by default); white or #c8c8c8 may also be specified")
    p.add_argument("--views", nargs="+", default=["coronal", "sagittal", "axial"],
                   choices=["coronal", "sagittal", "axial", "coronal_post",
                            "sagittal_right", "axial_bottom"],
                   help="Views to render (up to three, arranged at upper left, upper right and bottom)")
    p.add_argument("--axial-anterior", default="left", choices=["left", "right", "up", "down"],
                   help="Anterior direction in the axial view (the lower axial view in the reference figure is horizontal)")
    p.add_argument("--zoom", type=float, default=1.35, help="Camera zoom")
    p.add_argument("--render-size", type=int, default=900, help="Render size in pixels for each view")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--out", default="wm_atlas_3d.png", help="Output image (png/pdf/svg/tif)")
    p.add_argument("--pdf-mode", choices=["vector", "hybrid"], default="vector",
                   help="PDF/SVG: vector = fully vector meshes and text; hybrid = PyVista rendering with vector text and colourbar")
    p.add_argument("--vector-decimate", type=float, default=0.8,
                   help="Vector mode only: fraction of tract mesh faces to remove (0 = no reduction; default reduction: 80%%)")
    p.add_argument("--save-views", action="store_true",
                   help="Save individual views as well: PDF/SVG in vector mode, otherwise PNG")
    p.add_argument("--xvfb", action="store_true", help="Start Xvfb on headless Linux")
    args = p.parse_args()
    if args.bg.lower() in ("transparent", "none"):
        args.bg = "none"
    if not 0 <= args.vector_decimate < 1:
        p.error("--vector-decimate must be in [0, 1)")
    if not 0 <= args.shell_opacity <= 1 or not 0 <= args.tract_opacity <= 1:
        p.error("opacity must be in [0, 1]")
    if args.zoom <= 0:
        p.error("--zoom must be positive")
    return args


# --------------------------------------------------------------------------- #
# Read label lookup tables and CSV values
# --------------------------------------------------------------------------- #
def _norm(s):
    """Normalise names for matching (ignore case, whitespace and punctuation)."""
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def read_lut(path, xml_offset=0):
    """Return {label_id: [name, alias, ...]}.
    For CSV/TSV tables, the first column (or id/label/index) contains label values; other text columns are names or aliases.
    For example, a UKB LUT may contain both ar_l and acoustic radiation (left)."""
    if path is None:
        return {}
    if path.lower().endswith(".xml"):
        root = ET.parse(path).getroot()
        lut = {}
        for el in root.iter("label"):
            idx = el.get("index")
            if idx is None:
                continue
            lut[int(idx) + xml_offset] = [(el.text or "").strip()]
        return lut
    df = pd.read_csv(path, sep=None, engine="python")
    cols = {c.lower(): c for c in df.columns}
    id_col = next((cols[c] for c in ("id", "label", "index", "value", "roi") if c in cols),
                  df.columns[0])
    alias_like = {"name", "short", "abbr", "abbreviation", "alias", "full_name", "fullname",
                  "tract", "label_name", "region", "file"}
    name_cols = [c for c in df.columns if c != id_col and
                 (c.lower() in alias_like or c.lower().startswith("alias"))]
    if not name_cols:
        name_cols = [c for c in df.columns if c != id_col][:1]
    return {int(r[id_col]): [str(r[c]) for c in name_cols if pd.notna(r[c])]
            for _, r in df.iterrows()}


def match_label(name, lut):
    """Match a CSV name to a label value. Try the following in order:
    1) Exact match to any name or alias (ignoring case, whitespace and punctuation).
    2) Name ends with an abbreviation, e.g. IDP_dMRI_ProbtrackX_FA_ar_l -> ar_l.
    3) Name contains a full name, e.g. 'Weighted-mean FA in tract acoustic radiation (left)'; use the longest match."""
    key = _norm(name)
    raw = str(name).strip().lower()
    for i, aliases in lut.items():
        if any(_norm(a) == key for a in aliases):
            return i
    for i, aliases in lut.items():
        for a in aliases:
            a_low = a.strip().lower()
            if " " not in a_low and len(a_low) <= 8 and re.search(
                    r"(^|[^a-z0-9])" + re.escape(a_low) + r"$", raw):
                return i
    best, best_len = None, 0
    for i, aliases in lut.items():
        for a in aliases:
            na = _norm(a)
            if len(na) >= 8 and na in key and len(na) > best_len:
                best, best_len = i, len(na)
    return best


def read_values(csv_path, label_col, value_col, lut, sep=None):
    """Return {label_id: value}. Labels may be numeric IDs or names (requires a LUT)."""
    df = pd.read_csv(csv_path, sep=sep, engine="python")
    for c in (label_col, value_col):
        if c not in df.columns:
            sys.exit(f"[ERROR] Column '{c}' not found in CSV. Available columns: {list(df.columns)}")
    df = df[[label_col, value_col]].dropna()
    df[value_col] = pd.to_numeric(df[value_col], errors="coerce")
    df = df.dropna()

    ids_numeric = pd.to_numeric(df[label_col], errors="coerce")
    values = {}
    if ids_numeric.notna().all():
        for i, v in zip(ids_numeric.astype(int), df[value_col]):
            values[int(i)] = float(v)
        return values

    if not lut:
        sys.exit("[ERROR] CSV labels are names rather than numbers; supply a lookup table with --lut")
    unmatched = []
    for name, v in zip(df[label_col], df[value_col]):
        i = match_label(name, lut)
        if i is None:
            unmatched.append(name)
        else:
            if i in values:
                print(f"[WARNING] Label {i} ({lut[i][0]}) matched multiple rows; using the last row: {name}")
            values[i] = float(v)
    print(f"      Name matching: {len(values)} matched, {len(unmatched)} unmatched")
    if unmatched:
        print(f"[WARNING] The following {len(unmatched)} names were not found in the LUT and have been ignored:")
        for n in unmatched:
            print("    -", n)
    return values


# --------------------------------------------------------------------------- #
# Mesh generation
# --------------------------------------------------------------------------- #
def volume_to_mesh(mask, affine, sigma=0.8, level=0.5, smooth_iter=30, decimate=0.0):
    """Convert a binary volume to a smoothed triangular mesh (pyvista.PolyData) in world coordinates (mm)."""
    vol = mask.astype(np.float32)
    # Restrict calculations to the bounding box for efficiency.
    idx = np.argwhere(mask)
    pad = int(np.ceil(3 * max(sigma, 1))) + 2
    lo = np.maximum(idx.min(0) - pad, 0)
    hi = np.minimum(idx.max(0) + pad + 1, mask.shape)
    sub = vol[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
    sub = np.pad(sub, 1)  # Ensure a closed mesh.
    if sigma > 0:
        sub = ndimage.gaussian_filter(sub, sigma)
    if sub.max() <= level:
        level = sub.max() * 0.5
    verts, faces, _, _ = measure.marching_cubes(sub, level=level)
    verts = verts - 1 + lo  # Restore original voxel coordinates.
    verts = nib.affines.apply_affine(affine, verts)  # Voxel coordinates -> mm (RAS).
    faces = np.hstack([np.full((len(faces), 1), 3), faces]).astype(np.int64).ravel()
    mesh = pv.PolyData(verts, faces)
    if decimate > 0:
        mesh = mesh.decimate(decimate)
    if smooth_iter > 0:
        mesh = mesh.smooth_taubin(n_iter=smooth_iter, pass_band=0.05)
    return mesh.compute_normals(auto_orient_normals=True, split_vertices=False)


def build_tract_meshes(atlas_img, args):
    """3D integer label map: one mesh per label value.
    4D probability map (fourth dimension = tracts): volume k -> label k+1; extract the isosurface at threshold x tract maximum.
    Tracts may overlap in 4D mode, preserving their tubular shapes and better matching the reference figure."""
    data = np.asarray(atlas_img.dataobj)
    meshes = {}
    if data.ndim == 4 and data.shape[3] > 1:
        union = np.zeros(data.shape[:3], bool)
        for k in range(data.shape[3]):
            lab = k + 1
            if excluded(lab, args._lut, args):
                continue
            v = np.asarray(data[..., k], dtype=np.float32)
            if v.max() <= 0:
                continue
            m = v >= args.prob_thr * v.max()
            if args.erode_mm > 0:
                m = erode_mm(m, atlas_img.affine, args.erode_mm)
            union |= m
            if m.sum() < args.min_voxels:
                continue
            try:
                meshes[lab] = volume_to_mesh(m, atlas_img.affine, sigma=args.sigma,
                                             smooth_iter=args.smooth_iter)
            except (RuntimeError, ValueError) as e:
                print(f"[WARNING] Mesh generation failed for volume {k} (label {lab}): {e}")
        return meshes, union.astype(np.int32)

    if data.ndim == 4:
        data = data[..., 0]
    data = np.rint(data).astype(np.int32)
    labels = [int(l) for l in np.unique(data) if l != 0 and not excluded(int(l), args._lut, args)]
    for lab in labels:
        m = data == lab
        if args.erode_mm > 0:
            m = erode_mm(m, atlas_img.affine, args.erode_mm)
        if m.sum() < args.min_voxels:
            continue
        try:
            meshes[lab] = volume_to_mesh(m, atlas_img.affine, sigma=args.sigma,
                                         smooth_iter=args.smooth_iter)
        except (RuntimeError, ValueError) as e:
            print(f"[WARNING] Mesh generation failed for label {lab}: {e}")
    return meshes, data


def erode_mm(mask, affine, mm):
    """Erode a mask by millimetres (keep voxels >= mm from the boundary) to obtain thinner tubular cores from dense tracts."""
    vox = np.abs(np.diag(affine)[:3])
    idx = np.argwhere(mask)
    if len(idx) == 0:
        return mask
    lo, hi = np.maximum(idx.min(0) - 1, 0), np.minimum(idx.max(0) + 2, mask.shape)
    sub = mask[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
    out = np.zeros_like(mask)
    out[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]] = \
        ndimage.distance_transform_edt(np.pad(sub, 1), sampling=vox)[1:-1, 1:-1, 1:-1] >= mm
    return out


def excluded(lab, lut, args):
    if lab in set(args.exclude):
        return True
    if args.exclude_regex:
        return any(re.search(args.exclude_regex, n, re.I) for n in lut.get(lab, []))
    return False


def list_tract_files(folder):
    """Directory mode: recursively find all .nii/.nii.gz files, one per tract."""
    fs = []
    for root, _, files in os.walk(folder):
        for f in files:
            if f.endswith((".nii", ".nii.gz")):
                fs.append(os.path.join(root, f))
    return sorted(fs, key=lambda p: os.path.basename(p).lower())


def _stem(path):
    return re.sub(r"\.nii(\.gz)?$", "", os.path.basename(path))


def assign_folder_ids(files, lut):
    """Assign a label value to each file: match filenames to the LUT when supplied, otherwise assign IDs in filename order.
    Return [(label value, file path)] and add filenames as LUT aliases so that the CSV can use filenames directly."""
    pairs, used = [], set()
    next_id = max(lut) + 1 if lut else 1
    for f in files:
        st = _stem(f)
        i = match_label(st, lut) if lut else None
        if i is None or i in used:
            if lut:
                print(f"[WARNING] File {st} not found in LUT; automatically assigning ID {next_id}")
            i = next_id
            next_id += 1
            lut[i] = [st]
        elif st not in lut[i]:
            lut[i].append(st)
        used.add(i)
        pairs.append((i, f))
    return pairs


def build_folder_meshes(pairs, args):
    meshes, ref_img, union = {}, None, None
    for lab, f in pairs:
        if excluded(lab, args._lut, args):
            continue
        img = nib.as_closest_canonical(nib.load(f))
        v = np.asarray(img.dataobj, dtype=np.float32)
        if v.ndim == 4:
            v = v[..., 0]
        if v.max() <= 0:
            continue
        binary = np.all(np.isin(np.unique(v), [0, 1]))
        m = v > 0 if binary else v >= args.prob_thr * v.max()
        if args.erode_mm > 0:
            m = erode_mm(m, img.affine, args.erode_mm)
        if ref_img is None:
            ref_img, union = img, np.zeros(v.shape, bool)
        if m.shape == union.shape:
            union |= m
        if m.sum() < args.min_voxels:
            continue
        try:
            meshes[lab] = volume_to_mesh(m, img.affine, sigma=args.sigma,
                                         smooth_iter=args.smooth_iter)
        except (RuntimeError, ValueError) as e:
            print(f"[WARNING] Mesh generation failed for {_stem(f)}: {e}")
    return meshes, ref_img, union.astype(np.int32)


def write_lut_template(path, lut, labels):
    rows = []
    for i in sorted(labels):
        names = lut.get(i, [str(i)])
        rows.append({"label": i, "name": names[0], "value": ""})
    pd.DataFrame(rows).to_csv(path, index=False)
    print(f"CSV template written: {path} ({len(rows)} tracts; fill in the value column)")


def build_shell_mesh(args, atlas_img, atlas_data):
    if args.template:
        timg = nib.load(args.template)
        t = np.asanyarray(timg.dataobj).astype(np.float32)
        if t.ndim == 4:
            t = t[..., 0]
        nz = t[t > 0]
        if args.template_thr is not None:
            thr = args.template_thr
        elif nz.size == 0 or np.unique(nz).size <= 2:   # Already a brain mask.
            thr = 0
        else:
            thr = np.percentile(nz, 10)
        mask = t > thr
        aff = timg.affine
    else:  # No template: approximate the brain outline by dilating and closing the atlas foreground.
        vox = np.abs(np.diag(atlas_img.affine)[:3]).mean()
        r = max(int(round(12 / vox)), 2)
        mask = ndimage.binary_dilation(atlas_data > 0, iterations=r)
        mask = ndimage.binary_closing(mask, iterations=r)
        aff = atlas_img.affine
    mask = ndimage.binary_fill_holes(mask)
    lab, n = ndimage.label(mask)  # Keep only the largest connected component.
    if n > 1:
        sizes = ndimage.sum(mask, lab, range(1, n + 1))
        mask = lab == (np.argmax(sizes) + 1)
    return volume_to_mesh(mask, aff, sigma=args.shell_sigma, smooth_iter=20,
                          decimate=args.shell_decimate)


# --------------------------------------------------------------------------- #
# Colours
# --------------------------------------------------------------------------- #
def get_cmap(name):
    if name == "white_red":
        return mcolors.LinearSegmentedColormap.from_list(
            "white_red", ["#e6e8ec", "#e3cfcb", "#d49a8e", "#b9574a", "#8e2420", "#5e0b0b"])
    return plt.get_cmap(name)


# --------------------------------------------------------------------------- #
# Rendering
# --------------------------------------------------------------------------- #
def camera_for(view, center, dist, axial_anterior):
    cx, cy, cz = center
    # RAS coordinates: x = right, y = anterior, z = superior.
    if view == "coronal":         # View from anterior to posterior.
        return [(cx, cy + dist, cz), center, (0, 0, 1)]
    if view == "coronal_post":    # View from posterior to anterior.
        return [(cx, cy - dist, cz), center, (0, 0, 1)]
    if view == "sagittal":        # View from the left.
        return [(cx - dist, cy, cz), center, (0, 0, 1)]
    if view == "sagittal_right":  # View from the right.
        return [(cx + dist, cy, cz), center, (0, 0, 1)]
    if view in ("axial", "axial_bottom"):
        sign = 1 if view == "axial" else -1
        # The camera is above or below; the up vector determines anterior orientation in the image.
        up = {"up": (0, 1, 0), "down": (0, -1, 0),
              "left": (sign * 1, 0, 0), "right": (-sign * 1, 0, 0)}[axial_anterior]
        return [(cx, cy, cz + sign * dist), center, up]
    raise ValueError(view)


def lighting_parameters(mode, is_shell=False):
    """Return ambient, diffuse, specular and shininess coefficients."""
    if mode == "flat":
        return 1.0, 0.0, 0.0, 1.0
    if mode == "matte":
        return (0.65, 0.35, 0.0, 20) if is_shell else (0.55, 0.45, 0.0, 28)
    return (0.45, 0.45, 0.15, 20) if is_shell else (0.28, 0.70, 0.65, 28)


def render_view(view, meshes, colors, shell, args):
    pl = pv.Plotter(off_screen=True, window_size=(args.render_size, args.render_size))
    pl.set_background("white" if args.bg == "none" else args.bg)
    pl.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0.0)
    try:
        pl.enable_anti_aliasing("ssaa")
    except Exception:
        pass

    # Share lighting coefficients with the vector renderer.
    ambient, diffuse, specular, power = lighting_parameters(args.lighting)
    light_kw = dict(smooth_shading=True, ambient=ambient, diffuse=diffuse,
                    specular=specular, specular_power=power,
                    lighting=(args.lighting != "flat"))
    for lab, mesh in meshes.items():
        if colors.get(lab) is None:
            continue
        pl.add_mesh(mesh, color=colors[lab], opacity=args.tract_opacity, **light_kw)
    if shell is not None:
        ambient, diffuse, specular, power = lighting_parameters(args.lighting, is_shell=True)
        shell_kw = dict(smooth_shading=True, ambient=ambient, diffuse=diffuse,
                        specular=specular, lighting=(args.lighting != "flat"))
        if args.lighting != "glossy":
            shell_kw["specular_power"] = power
        pl.add_mesh(shell, color=args.shell_color, opacity=args.shell_opacity, **shell_kw)

    ref = shell if shell is not None else pv.merge(list(meshes.values()))
    b = np.array(ref.bounds).reshape(3, 2)
    center = tuple(b.mean(1))
    dist = 4 * (b[:, 1] - b[:, 0]).max()
    pl.camera_position = camera_for(view, center, dist, args.axial_anterior)
    pl.camera.parallel_projection = True
    pl.reset_camera()
    pl.camera.zoom(args.zoom)
    img = pl.screenshot(return_img=True, transparent_background=(args.bg == "none"))
    pl.close()
    return img


def prepare_vector_meshes(meshes, colors, shell, args):
    """Simplify meshes for vector output only, leaving the original meshes and PNG rendering unchanged."""
    objects = []
    for lab, mesh in meshes.items():
        if colors.get(lab) is None or args.tract_opacity == 0:
            continue
        mesh = mesh.triangulate()
        if args.vector_decimate > 0:
            mesh = mesh.decimate(args.vector_decimate)
        objects.append((mesh, colors[lab], args.tract_opacity, False))
    if shell is not None:
        # The shell has already been simplified by --shell-decimate; do not decimate it again.
        objects.append((shell.triangulate(), args.shell_color,
                        args.shell_opacity, True))
    if not objects:
        raise ValueError("No drawable tracts or glass brain shell")
    # Precompute triangles and normals for reuse across all three views.
    prepared = []
    for mesh, color, opacity, is_shell in objects:
        if not mesh.n_cells:
            continue
        faces = np.asarray(mesh.faces).reshape(-1, 4)[:, 1:]
        tri = np.asarray(mesh.points, dtype=np.float64)[faces]
        normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        lengths = np.linalg.norm(normals, axis=1)
        valid = lengths > 1e-12
        if not valid.any():
            continue
        tri, normals = tri[valid], normals[valid] / lengths[valid, None]
        prepared.append((tri, normals, np.array(mcolors.to_rgb(color)),
                         opacity, is_shell))
    if not prepared:
        raise ValueError("No valid triangular meshes")
    print(f"      Vector meshes: {sum(len(t[0]) for t in prepared):,} triangles per view")
    return prepared


def project_vector_view(view, prepared, args):
    """Orthographically project triangles into 2D vector polygons and globally sort by depth (approximate occlusion).

    This branch uses neither screenshots nor OpenGL. Flat shading approximates the PyVista 3D appearance;
    transparent surfaces use native PDF/SVG alpha, and intersecting surfaces use the painter's algorithm approximation.
    """
    position, focal, up = camera_for(view, (0., 0., 0.), 1., args.axial_anterior)
    toward = np.asarray(position) - np.asarray(focal)
    toward /= np.linalg.norm(toward)
    right = np.cross(np.asarray(up, dtype=float), toward)
    right /= np.linalg.norm(right)
    up = np.cross(toward, right)
    basis = np.column_stack((right, up, toward))
    # A soft, view-dependent key light preserves relative CSV colour differences.
    light = 0.25 * up - 0.20 * right + toward
    light /= np.linalg.norm(light)
    half = light + toward
    half /= np.linalg.norm(half)
    polygons, depths, rgba = [], [], []
    for tri, normals, color, opacity, is_shell in prepared:
        projected = tri @ basis
        facing = normals @ toward
        # Two-sided lighting retains both front and back surfaces of the transparent shell.
        n = np.where(facing[:, None] < 0, -normals, normals)
        diffuse = np.clip(n @ light, 0, 1)
        highlight = np.clip(n @ half, 0, 1)
        ambient, diffuse_weight, specular_weight, power = lighting_parameters(args.lighting, is_shell)
        intensity = ambient + diffuse_weight * diffuse
        specular = specular_weight * highlight ** power
        rgb = np.clip(color[None, :] * intensity[:, None]
                      + specular[:, None], 0, 1)
        polygons.append(projected[:, :, :2])
        depths.append(projected[:, :, 2].mean(axis=1))
        rgba.append(np.column_stack((rgb, np.full(len(tri), opacity))))
    polys = np.concatenate(polygons)
    rgba = np.concatenate(rgba)
    order = np.argsort(np.concatenate(depths), kind="stable")  # Far to near.
    return polys[order], rgba[order]


def draw_vector_view(ax, projected, args):
    polys, rgba = projected
    collection = PolyCollection(polys, closed=True, facecolors=rgba,
                                edgecolors="none", linewidths=0,
                                antialiaseds=False, rasterized=False)
    ax.add_collection(collection)
    lo = polys.min(axis=(0, 1))
    hi = polys.max(axis=(0, 1))
    center = (lo + hi) / 2
    # Similar to cropping the background in the original script; zoom is relative to the original default of 1.35.
    half = np.maximum((hi - lo) / 2, 1e-6) * 1.04 * 1.35 / args.zoom
    ax.set_xlim(center[0] - half[0], center[0] + half[0])
    ax.set_ylim(center[1] - half[1], center[1] + half[1])
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    ax.set_facecolor(args.bg)


def save_vector_view(projected, filename, args):
    fig = plt.figure(figsize=(4, 4), facecolor=args.bg)
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    draw_vector_view(ax, projected, args)
    fig.savefig(filename, facecolor=args.bg, edgecolor="none",
                transparent=(args.bg == "none"), dpi=args.dpi)
    plt.close(fig)


def crop_bg(img, bg_rgb, pad=10):
    """Crop the plain background around the image."""
    if bg_rgb is None and img.shape[-1] == 4:
        ys, xs = np.where(img[..., 3] > 0)
    elif bg_rgb is None:
        raise RuntimeError("Transparent background rendering did not return an RGBA image")
    else:
        diff = np.abs(img[..., :3].astype(int) - np.array(bg_rgb)[None, None, :]).sum(-1)
        ys, xs = np.where(diff > 6)
    if len(ys) == 0:
        return img
    y0, y1 = max(ys.min() - pad, 0), min(ys.max() + pad + 1, img.shape[0])
    x0, x1 = max(xs.min() - pad, 0), min(xs.max() + pad + 1, img.shape[1])
    return img[y0:y1, x0:x1]


def compose_figure(imgs, views, cmap, norm, args, vector=False):
    bg = "none" if args.bg == "none" else mcolors.to_rgb(args.bg)
    fig = plt.figure(figsize=(6.4, 6.0), facecolor=bg)
    if args.title:
        fig.suptitle(args.title, fontsize=18, y=0.975)

    # Layout: upper left, upper right, bottom centre, and lower-right colourbar (matching the reference figure).
    slots = [[0.02, 0.47, 0.47, 0.46],
             [0.51, 0.47, 0.47, 0.46],
             [0.18, 0.02, 0.56, 0.44]]
    for img, slot in zip(imgs, slots[:len(imgs)]):
        ax = fig.add_axes(slot)
        if vector:
            draw_vector_view(ax, img, args)
        else:
            ax.imshow(img)
            ax.set_axis_off()
            ax.set_facecolor(bg)

    cax = fig.add_axes([0.78, 0.09, 0.025, 0.25])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, cax=cax)
    # Matplotlib may rasterise continuous colourbars by default; force vector output.
    if cb.solids is not None:
        cb.solids.set_rasterized(False)
    vmin, vmax = norm.vmin, norm.vmax
    fmt = (lambda v: f"{v:g}") if float(vmax).is_integer() else (lambda v: f"{v:.3g}")
    if not args.cbar_all_ticks:
        cb.set_ticks([vmin, vmax])
        cb.set_ticklabels([fmt(vmin), fmt(vmax)])
    cb.ax.tick_params(labelsize=14, length=0)
    cb.outline.set_visible(False)
    cb.ax.text(1.3, 0.5, args.cbar_label, transform=cb.ax.transAxes,
               fontsize=14, va="center", ha="left")
    # JPEG does not support transparency: use white. Preserve transparency for PDF/SVG/PNG.
    jpeg = os.path.splitext(args.out)[1].lower() in (".jpg", ".jpeg")
    fig.savefig(args.out, dpi=args.dpi,
                facecolor="white" if jpeg and args.bg == "none" else bg,
                edgecolor="none", transparent=(args.bg == "none" and not jpeg))
    plt.close(fig)


# --------------------------------------------------------------------------- #
def main():
    args = parse_args()
    suffix = os.path.splitext(args.out)[1].lower()
    vector = suffix in (".pdf", ".svg") and args.pdf_mode == "vector"
    # Preserve text instead of converting glyphs to paths (editable in Illustrator/Inkscape).
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["svg.fonttype"] = "none"
    if args.xvfb and not vector:
        pv.start_xvfb()
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)

    print("[1/5] Reading atlas ...")
    lut = read_lut(args.lut, args.xml_index_offset)
    args._lut = lut
    folder_mode = os.path.isdir(args.atlas)
    if folder_mode:
        files = list_tract_files(args.atlas)
        if not files:
            sys.exit(f"[ERROR] Directory {args.atlas} contains no NIfTI files")
        pairs = assign_folder_ids(files, lut)
        print(f"      Directory mode: {len(pairs)} tracts")
    else:
        atlas_img = nib.as_closest_canonical(nib.load(args.atlas))

    if args.write_template:
        if folder_mode:
            labels = [i for i, _ in pairs]
        else:
            d = np.asarray(atlas_img.dataobj)
            labels = (list(range(1, d.shape[3] + 1)) if d.ndim == 4 and d.shape[3] > 1
                      else [int(l) for l in np.unique(np.rint(d)) if l != 0])
        write_lut_template(args.write_template, lut, labels)
        return

    if not args.csv:
        sys.exit("[ERROR] Supply a values table with --csv (or generate a template with --write-template)")
    print("[2/5] Reading CSV values ...")
    values = read_values(args.csv, args.label_col, args.value_col, lut, args.sep)
    if not values:
        sys.exit("[ERROR] No usable values found in CSV")

    print("[3/5] Generating white matter tract surface meshes (marching cubes) ...")
    if folder_mode:
        meshes, atlas_img, atlas_data = build_folder_meshes(pairs, args)
    else:
        meshes, atlas_data = build_tract_meshes(atlas_img, args)
    in_atlas = set(meshes)
    not_in_atlas = sorted(set(values) - in_atlas)
    missing = sorted(in_atlas - set(values))
    print(f"      Atlas labels: {len(in_atlas)}; CSV matches: {len(in_atlas & set(values))}; "
          f"Missing CSV values: {len(missing)} ({'hidden' if args.hide_missing else 'rendered in grey'})")
    if not_in_atlas:
        print(f"[WARNING] The following CSV labels are not present in the atlas: {not_in_atlas}")

    cmap = get_cmap(args.cmap)
    vmax = args.vmax if args.vmax is not None else max(values.values())
    vmin = args.vmin if args.vmin is not None else min(values.values())
    if vmax <= vmin:
        vmax = vmin + 1
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax, clip=True)
    colors = {}
    for lab in meshes:
        if lab in values:
            colors[lab] = mcolors.to_hex(cmap(norm(values[lab])))
        else:
            colors[lab] = None if args.hide_missing else args.missing_color

    print("[4/5] Generating glass brain shell ...")
    shell = build_shell_mesh(args, atlas_img, atlas_data) if args.shell_opacity > 0 else None

    print("[5/5] Rendering and composing views ...")
    bg_rgb = (None if args.bg == "none" else
              (np.array(mcolors.to_rgb(args.bg)) * 255).round().astype(int))
    imgs = []
    stem = os.path.splitext(args.out)[0]
    if vector:
        prepared = prepare_vector_meshes(meshes, colors, shell, args)
        for v in args.views[:3]:
            projected = project_vector_view(v, prepared, args)
            imgs.append(projected)
            if args.save_views:
                save_vector_view(projected, f"{stem}_{v}{suffix}", args)
    else:
        for v in args.views[:3]:
            img = crop_bg(render_view(v, meshes, colors, shell, args), bg_rgb)
            imgs.append(img)
            if args.save_views:
                plt.imsave(f"{stem}_{v}.png", img)
    compose_figure(imgs, args.views[:3], cmap, norm, args, vector=vector)
    print(f"Completed: {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()
