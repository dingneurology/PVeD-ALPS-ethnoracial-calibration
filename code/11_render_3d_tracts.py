#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
11_render_3d_tracts.py
3D rendering of HABS-HD (plot_wm_atlas_3d_pdf.py) for HABS-HD
hemisphere-specific JHU-ICBM white-matter tract differences (29 L/R & commissural
3D meshes inside an MNI152 glass-brain shell).
"""
import os
import sys
import types
import numpy as np
import pandas as pd
import nibabel as nib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
import pyvista as pv

P = os.path.join(os.environ.get("PROJECT_DIR", "."), "analysis")
sys.path.insert(0, P)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # plot_wm_atlas_3d_pdf.py ships next to this script
import plot_wm_atlas_3d_pdf as vt

pv.OFF_SCREEN = True
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]

AT = os.path.join(P, "atlas")
O3 = os.path.join(P, "revision_v3")
FF = os.path.join(P, "final_v3", "figures")
os.makedirs(FF, exist_ok=True)

# 1. Load LUT, v3 (QA-free) hemisphere-specific tract differences (Vida1 same-scanner), and NIfTI volumes
lut_df = pd.read_csv(os.path.join(AT, "jhu_icbm48_lut.csv"))
measured_ids = sorted(lut_df.loc[lut_df["tract_bi"].notna(), "id"].astype(int).tolist())
all_jhu_ids  = sorted(lut_df["id"].astype(int).tolist())
exclude_ids  = [0] + [i for i in all_jhu_ids if i not in measured_ids]

df_lr = pd.read_csv(os.path.join(O3, "V2_R9_tract_differences_hemisphere29.csv"))
df_v  = df_lr[(df_lr["sample"] == "Vida1") & (df_lr["group"] == "Black")].copy()
n_vida = int(df_v["n"].max())

sig_counts = {
    mc: int((df_v.loc[df_v["metric"] == mc, "q"] < 0.05).sum())
    for mc in ["FA", "MD", "RD", "AD"]
}
n_tot = int(len(df_v[df_v["metric"] == "FA"]))

args = types.SimpleNamespace(
    atlas=os.path.join(AT, "JHU_1mm.nii.gz"),
    template=os.path.join(AT, "MNI152_1mm_brain.nii.gz"),
    template_thr=None,
    prob_thr=0.3,
    erode_mm=0.0,
    exclude=exclude_ids,
    exclude_regex=None,
    sigma=0.95,
    smooth_iter=35,
    min_voxels=20,
    shell_sigma=2.2,
    shell_decimate=0.70,
    shell_opacity=0.13,
    shell_color="#dce2ec",
    tract_opacity=1.0,
    missing_color="#d3d7de",
    ns_opacity=0.36,
    lighting="matte",
    bg="none",
    axial_anterior="left",
    zoom=1.36,
    render_size=950,
    dpi=300,
    vector_decimate=0.78,
    _lut=vt.read_lut(os.path.join(AT, "jhu_icbm48_lut.csv")),
)

print("[1/4] Building 29 hemisphere-specific JHU tract meshes & MNI152 glass shell via VisualTract ...")
atlas_img = nib.as_closest_canonical(nib.load(args.atlas))
meshes, atlas_data = vt.build_tract_meshes(atlas_img, args)
shell = vt.build_shell_mesh(args, atlas_img, atlas_data)
print(f"      Built {len(meshes)} tract meshes and glass shell ({shell.n_cells:,} faces). Vida1 n = {n_vida:,}; sig = {sig_counts}")

cmap_div = mcolors.LinearSegmentedColormap.from_list(
    "vt_diverging",
    ["#143d6b", "#2b6cb0", "#7fb3d5", "#eef0f4", "#dfa093", "#b9574a", "#7a1212"],
    N=256,
)
norm_div = mcolors.TwoSlopeNorm(vmin=-0.45, vcenter=0.0, vmax=0.45)


def render_metric_view_pyvista(view, meshes_dict, color_map, op_map, shell_mesh, cfg):
    pl = pv.Plotter(off_screen=True, window_size=(cfg.render_size, cfg.render_size))
    pl.set_background("white")
    pl.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0.0)
    try:
        pl.enable_anti_aliasing("ssaa")
    except Exception:
        pass

    amb, dif, spec, pwr = vt.lighting_parameters(cfg.lighting, is_shell=False)
    light_kw = dict(smooth_shading=True, ambient=amb, diffuse=dif,
                    specular=spec, specular_power=pwr, lighting=True)
    for lab, m in meshes_dict.items():
        col = color_map.get(lab)
        if col is None:
            continue
        pl.add_mesh(m, color=col, opacity=op_map.get(lab, 1.0), **light_kw)

    if shell_mesh is not None:
        s_amb, s_dif, s_spec, s_pwr = vt.lighting_parameters(cfg.lighting, is_shell=True)
        pl.add_mesh(shell_mesh, color=cfg.shell_color, opacity=cfg.shell_opacity,
                    smooth_shading=True, ambient=s_amb, diffuse=s_dif,
                    specular=s_spec, specular_power=s_pwr, lighting=True)

    b = np.array(shell_mesh.bounds).reshape(3, 2)
    center = tuple(b.mean(1))
    dist = 4.0 * (b[:, 1] - b[:, 0]).max()
    pl.camera_position = vt.camera_for(view, center, dist, cfg.axial_anterior)
    pl.camera.parallel_projection = True
    pl.reset_camera()
    pl.camera.zoom(cfg.zoom)
    img = pl.screenshot(return_img=True, transparent_background=True)
    pl.close()
    return vt.crop_bg(img, None, pad=10)


def prepare_vector_meshes_sig(meshes_dict, color_map, op_map, shell_mesh, cfg):
    objects = []
    for lab, m in meshes_dict.items():
        if color_map.get(lab) is None:
            continue
        m_tri = m.triangulate()
        if cfg.vector_decimate > 0:
            m_tri = m_tri.decimate(cfg.vector_decimate)
        objects.append((m_tri, color_map[lab], op_map.get(lab, 1.0), False))
    if shell_mesh is not None:
        objects.append((shell_mesh.triangulate(), cfg.shell_color, cfg.shell_opacity, True))

    prepared = []
    for m_tri, col, op, is_sh in objects:
        if not m_tri.n_cells:
            continue
        faces = np.asarray(m_tri.faces).reshape(-1, 4)[:, 1:]
        tri = np.asarray(m_tri.points, dtype=np.float64)[faces]
        normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        lengths = np.linalg.norm(normals, axis=1)
        valid = lengths > 1e-12
        if not valid.any():
            continue
        tri, normals = tri[valid], normals[valid] / lengths[valid, None]
        prepared.append((tri, normals, np.array(mcolors.to_rgb(col)), op, is_sh))
    return prepared


def get_colors_for_metric(metric_code):
    sub = df_v[df_v["metric"] == metric_code].set_index("id")
    colors, ops = {}, {}
    n_sig = 0
    for lab in meshes:
        if lab in sub.index:
            b = float(sub.loc[lab, "beta"])
            q = float(sub.loc[lab, "q"])
            if q < 0.05:
                colors[lab] = mcolors.to_hex(cmap_div(norm_div(np.clip(b, -0.45, 0.45))))
                ops[lab] = 1.0
                n_sig += 1
            else:
                colors[lab] = args.missing_color
                ops[lab] = args.ns_opacity
        else:
            colors[lab] = None
            ops[lab] = 0.0
    return colors, ops, n_sig


views3 = ["coronal", "sagittal", "axial"]
CACHE_DIR = os.path.join(FF, "_vt_views_cache")
os.makedirs(CACHE_DIR, exist_ok=True)
_PYVISTA_CACHE = {}


def get_pyvista_views(metric_code, colors, ops):
    if metric_code not in _PYVISTA_CACHE:
        imgs = []
        for v in views3:
            cfile = os.path.join(CACHE_DIR, f"{metric_code}_{v}.png")
            img = render_metric_view_pyvista(v, meshes, colors, ops, shell, args)
            plt.imsave(cfile, img)
            imgs.append(img)
        _PYVISTA_CACHE[metric_code] = imgs
    return _PYVISTA_CACHE[metric_code]


def add_visualtract_block(fig, x0, y0, bw, bh, metric_code, title_str, subtitle_str,
                          vector_mode=False, show_cbar=False, annotate_alps=False):
    colors, ops, n_sig = get_colors_for_metric(metric_code)

    fig.text(x0 + bw * 0.50, y0 + bh * 0.975, title_str,
             ha="center", va="top", fontsize=11.2, fontweight="bold", color="#1a1d24")
    fig.text(x0 + bw * 0.50, y0 + bh * 0.912, subtitle_str,
             ha="center", va="top", fontsize=8.3, color="#555b66")

    local_slots = [
        [0.03, 0.45, 0.45, 0.42],
        [0.51, 0.45, 0.46, 0.42],
        [0.18, 0.04, 0.54, 0.38],
    ]
    view_captions = ["Coronal", "Left sagittal", "Axial (anterior left)"]

    if vector_mode:
        prep = prepare_vector_meshes_sig(meshes, colors, ops, shell, args)
        rendered = [vt.project_vector_view(v, prep, args) for v in views3]
    else:
        rendered = get_pyvista_views(metric_code, colors, ops)

    for idx, (item, ls, vcap) in enumerate(zip(rendered, local_slots, view_captions)):
        slot = [x0 + ls[0] * bw, y0 + ls[1] * bh, ls[2] * bw, ls[3] * bh]
        ax = fig.add_axes(slot)
        if vector_mode:
            vt.draw_vector_view(ax, item, args)
        else:
            ax.imshow(item)
            ax.set_axis_off()
        ax.text(0.5, -0.025, vcap, transform=ax.transAxes,
                ha="center", va="top", fontsize=7.8, color="#68707d")

        if annotate_alps and idx == 2:
            ax.annotate("SCR / PCR\n(ALPS zone)",
                        xy=(0.45, 0.68), xycoords="axes fraction",
                        xytext=(-0.18, 0.46), textcoords="axes fraction",
                        fontsize=7.5, fontweight="bold", color="#1d3557", ha="center", va="center",
                        arrowprops=dict(arrowstyle="->", lw=0.8, color="#1d3557", shrinkA=0, shrinkB=2))
            ax.annotate("SLF",
                        xy=(0.50, 0.83), xycoords="axes fraction",
                        xytext=(1.04, 0.72), textcoords="axes fraction",
                        fontsize=7.5, fontweight="bold", color="#3d405b", ha="left", va="center",
                        arrowprops=dict(arrowstyle="->", lw=0.8, color="#3d405b", shrinkA=0, shrinkB=2))

    if show_cbar:
        cax = fig.add_axes([x0 + 0.82 * bw, y0 + 0.06 * bh, 0.026 * bw, 0.25 * bh])
        sm = plt.cm.ScalarMappable(norm=norm_div, cmap=cmap_div)
        cb = fig.colorbar(sm, cax=cax)
        if cb.solids is not None:
            cb.solids.set_rasterized(False)
        cb.set_ticks([-0.45, 0.0, 0.45])
        cb.set_ticklabels(["\u22120.45", "0", "+0.45"])
        cb.ax.tick_params(labelsize=8.0, length=0, pad=3)
        cb.outline.set_visible(False)
        cb.ax.set_title("Black vs\nWhite (SD)", fontsize=7.8, fontweight="bold",
                        pad=7, loc="center", color="#22262e")


print("[2/4] Rendering Fig 4A 3-panel VisualTract strip (FA, RD, AD; PNG + true vector PDF) ...")
panel_specs_3 = [
    ("FA", "Fractional anisotropy (FA)", f"Lower in SCR/PCR/SLF & CST ({sig_counts['FA']}/{n_tot} q < 0.05)"),
    ("RD", "Radial diffusivity (RD)", f"Higher in corona radiata SCR/PCR ({sig_counts['RD']}/{n_tot} q < 0.05)"),
    ("AD", "Axial diffusivity (AD)", f"Directional shift across projection tracts ({sig_counts['AD']}/{n_tot} q < 0.05)"),
]

for vec_flag, out_name in [
    (False, os.path.join(FF, "Fig4A_visualtract_3panel.png")),
    (True,  os.path.join(FF, "Fig4A_visualtract_vector.pdf")),
]:
    fig = plt.figure(figsize=(13.2, 4.55), facecolor="white")
    fig.suptitle(
        f"3D white-matter tract microstructure differences in HABS-HD ({n_tot} JHU-ICBM regions in MNI152 glass brain; Siemens Vida, n = {n_vida:,})",
        fontsize=11.5, fontweight="bold", y=0.985, color="#111318"
    )
    bw = 0.316
    for idx, (mc, ttl, sub) in enumerate(panel_specs_3):
        x_pos = 0.018 + idx * 0.324
        add_visualtract_block(
            fig, x_pos, 0.068, bw, 0.855, mc, ttl, sub,
            vector_mode=vec_flag,
            show_cbar=(idx == 2),
            annotate_alps=(idx == 0),
        )
        if idx < 2:
            line_x = x_pos + bw + 0.004
            fig.add_artist(plt.Line2D([line_x, line_x], [0.10, 0.88],
                                      transform=fig.transFigure, color="#e6e9ef", lw=0.9))

    fig.text(
        0.5, 0.012,
        "Coloured tracts: BH-FDR q < 0.05 (MICE-adjusted for age, sex, education, ICV, scan year, ADI, and income on same-scanner Siemens Vida); translucent grey: q \u2265 0.05.",
        ha="center", va="bottom", fontsize=8.0, color="#555b66"
    )
    fig.savefig(out_name, dpi=300, facecolor="white", edgecolor="none")
    plt.close(fig)
    print("      Saved:", out_name)

print("[3/4] Rendering Fig S2A 4-metric VisualTract 2x2 atlas (FA, MD, RD, AD) ...")
panel_specs_4 = [
    ("FA", "Fractional anisotropy (FA)", f"{sig_counts['FA']} / {n_tot} regions significant (BH-FDR q < 0.05)"),
    ("MD", "Mean diffusivity (MD)",      f"Muted / null in corona radiata ({sig_counts['MD']} / {n_tot} q < 0.05)"),
    ("RD", "Radial diffusivity (RD)",    f"Elevated in SCR / PCR & SCC ({sig_counts['RD']} / {n_tot} q < 0.05)"),
    ("AD", "Axial diffusivity (AD)",     f"Widespread projection/commissural shift ({sig_counts['AD']} / {n_tot} q < 0.05)"),
]

for vec_flag, out_name in [
    (False, os.path.join(FF, "FigS2A_visualtract_4metrics.png")),
    (True,  os.path.join(FF, "FigS2A_visualtract_4metrics_vector.pdf")),
]:
    fig = plt.figure(figsize=(10.6, 8.8), facecolor="white")
    fig.suptitle(
        f"Hemisphere-specific 3D JHU-ICBM white-matter differences across all four tensor metrics (HABS-HD Vida, n = {n_vida:,})",
        fontsize=11.5, fontweight="bold", y=0.985, color="#111318"
    )
    coords_2x2 = [(0.02, 0.50), (0.51, 0.50), (0.02, 0.04), (0.51, 0.04)]
    for idx, ((mc, ttl, sub), (xp, yp)) in enumerate(zip(panel_specs_4, coords_2x2)):
        add_visualtract_block(
            fig, xp, yp, 0.46, 0.435, mc, ttl, sub,
            vector_mode=vec_flag,
            show_cbar=(idx in (1, 3)),
            annotate_alps=(idx == 0),
        )
    fig.text(
        0.5, 0.008,
        "Each block shows coronal (upper left), left sagittal (upper right), and horizontal axial (bottom) glass-brain projections. Coloured: BH-FDR q < 0.05; translucent grey: q \u2265 0.05.",
        ha="center", va="bottom", fontsize=8.0, color="#555b66"
    )
    fig.savefig(out_name, dpi=300, facecolor="white", edgecolor="none")
    plt.close(fig)
    print("      Saved:", out_name)

print("[4/4] VisualTract 3D rendering (v3, QA-free) completed!")
