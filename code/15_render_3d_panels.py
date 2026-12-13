#!/usr/bin/env python3
"""15_render_3d_panels.py: Assemble 3-panel (Figure 4A) and 4-panel (Supplementary Fig. 1A) 3D glass-brain figures."""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors

BASE  = os.environ.get("PROJECT_DIR", ".")
O3    = os.path.join(BASE, "analysis", "revision_v3")
CACHE = os.path.join(BASE, "analysis", "final_v3", "figures", "_vt_views_cache")
OUT   = os.environ.get("FIG_OUT_DIR", os.path.join(BASE, "analysis", "figures"))
os.makedirs(OUT, exist_ok=True)

df_lr = pd.read_csv(os.path.join(O3, "V2_R9_tract_differences_hemisphere29.csv"))
df_v = df_lr[(df_lr["sample"] == "Vida1") & (df_lr["group"] == "Black")].copy()
n_vida = int(df_v["n"].max())
sig_counts = {mc: int((df_v.loc[df_v["metric"] == mc, "q"] < 0.05).sum()) for mc in ["FA", "MD", "RD", "AD"]}
n_tot = int(len(df_v[df_v["metric"] == "FA"]))

views3 = ["coronal", "sagittal", "axial"]
assert all(os.path.exists(os.path.join(CACHE, f"{mc}_{v}.png")) for mc in ["FA", "MD", "RD", "AD"] for v in views3)

matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
cmap_div = mcolors.LinearSegmentedColormap.from_list(
    "vt_diverging",
    ["#143d6b", "#1d4e89", "#7fb3d5", "#eef0f4", "#dfa093", "#c83e3b", "#7a1212"],
    N=256,
)
norm_div = mcolors.TwoSlopeNorm(vmin=-0.45, vcenter=0.0, vmax=0.45)

def add_block(fig, x0, y0, bw, bh, mc, ttl, sub, show_cbar=False, annotate_alps=False):
    fig.text(x0 + bw * 0.50, y0 + bh * 0.975, ttl, ha="center", va="top", fontsize=11.2, fontweight="bold", color="#0F172A")
    fig.text(x0 + bw * 0.50, y0 + bh * 0.912, sub, ha="center", va="top", fontsize=8.3, color="#475569")
    local_slots = [[0.03, 0.45, 0.45, 0.42], [0.51, 0.45, 0.46, 0.42], [0.18, 0.04, 0.54, 0.38]]
    view_captions = ["Coronal", "Left sagittal", "Axial (anterior left)"]
    for idx, (v, ls, vcap) in enumerate(zip(views3, local_slots, view_captions)):
        slot = [x0 + ls[0] * bw, y0 + ls[1] * bh, ls[2] * bw, ls[3] * bh]
        ax = fig.add_axes(slot)
        img = plt.imread(os.path.join(CACHE, f"{mc}_{v}.png"))
        ax.imshow(img)
        ax.set_axis_off()
        ax.text(0.5, -0.025, vcap, transform=ax.transAxes, ha="center", va="top", fontsize=7.8, color="#64748B")
        if annotate_alps and idx == 2:
            ax.annotate("SCR / PCR\n(ALPS zone)", xy=(0.45, 0.68), xycoords="axes fraction",
                        xytext=(-0.18, 0.46), textcoords="axes fraction",
                        fontsize=7.5, fontweight="bold", color="#1D4E89", ha="center", va="center",
                        arrowprops=dict(arrowstyle="->", lw=0.8, color="#1D4E89", shrinkA=0, shrinkB=2))
            ax.annotate("SLF", xy=(0.50, 0.83), xycoords="axes fraction",
                        xytext=(1.04, 0.72), textcoords="axes fraction",
                        fontsize=7.5, fontweight="bold", color="#334155", ha="left", va="center",
                        arrowprops=dict(arrowstyle="->", lw=0.8, color="#334155", shrinkA=0, shrinkB=2))
    if show_cbar:
        cax = fig.add_axes([x0 + 0.82 * bw, y0 + 0.06 * bh, 0.026 * bw, 0.25 * bh])
        sm = plt.cm.ScalarMappable(norm=norm_div, cmap=cmap_div)
        cb = fig.colorbar(sm, cax=cax)
        cb.set_ticks([-0.45, 0.0, 0.45])
        cb.set_ticklabels(["\u22120.45", "0", "+0.45"])
        cb.ax.tick_params(labelsize=8.0, length=0, pad=3)
        cb.outline.set_visible(False)
        cb.ax.set_title("Black vs\nWhite (SD)", fontsize=7.8, fontweight="bold", pad=7, loc="center", color="#1E293B")

# 3-panel strip for Figure 4A (no leading zero q < .05; no 4-digit comma n = 2218)
panel_specs_3 = [
    ("FA", "Fractional anisotropy (FA)", f"Lower in SCR/PCR/SLF & CST ({sig_counts['FA']}/{n_tot} q < .05)"),
    ("RD", "Radial diffusivity (RD)", f"Higher in corona radiata SCR/PCR ({sig_counts['RD']}/{n_tot} q < .05)"),
    ("AD", "Axial diffusivity (AD)", f"Directional shift across projection tracts ({sig_counts['AD']}/{n_tot} q < .05)"),
]
fig = plt.figure(figsize=(13.2, 4.45), facecolor="white")
fig.suptitle(f"3D white-matter tract microstructure differences in HABS-HD ({n_tot} JHU-ICBM regions in MNI152 glass brain; Siemens Vida, n = {n_vida})",
             fontsize=11.4, fontweight="bold", y=0.985, color="#0F172A")
bw = 0.316
for idx, (mc, ttl, sub) in enumerate(panel_specs_3):
    x_pos = 0.018 + idx * 0.324
    add_block(fig, x_pos, 0.04, bw, 0.89, mc, ttl, sub, show_cbar=(idx == 2), annotate_alps=(idx == 0))
    if idx < 2:
        line_x = x_pos + bw + 0.004
        fig.add_artist(plt.Line2D([line_x, line_x], [0.08, 0.90], transform=fig.transFigure, color="#E2E8F0", lw=0.9))
fig.savefig(os.path.join(OUT, "Fig4A_3panel_ad.png"), dpi=300, facecolor="white", edgecolor="none")
plt.close(fig)

# 4-panel 2x2 atlas for Supplementary Fig. 1A (no leading zero q < .05; no 4-digit comma n = 2218)
panel_specs_4 = [
    ("FA", "Fractional anisotropy (FA)", f"{sig_counts['FA']}/{n_tot} regions significant (BH-FDR q < .05)"),
    ("MD", "Mean diffusivity (MD)", f"Muted/null in corona radiata ({sig_counts['MD']}/{n_tot} q < .05)"),
    ("RD", "Radial diffusivity (RD)", f"Elevated in SCR/PCR & SCC ({sig_counts['RD']}/{n_tot} q < .05)"),
    ("AD", "Axial diffusivity (AD)", f"Widespread projection/commissural shift ({sig_counts['AD']}/{n_tot} q < .05)"),
]
fig = plt.figure(figsize=(10.6, 8.6), facecolor="white")
fig.suptitle(f"Hemisphere-specific 3D JHU-ICBM white-matter differences across four tensor metrics (HABS-HD Vida, n = {n_vida})",
             fontsize=11.3, fontweight="bold", y=0.985, color="#0F172A")
coords_2x2 = [(0.02, 0.495), (0.51, 0.495), (0.02, 0.025), (0.51, 0.025)]
for idx, ((mc, ttl, sub), (xp, yp)) in enumerate(zip(panel_specs_4, coords_2x2)):
    add_block(fig, xp, yp, 0.46, 0.445, mc, ttl, sub, show_cbar=(idx in (1, 3)), annotate_alps=(idx == 0))
fig.savefig(os.path.join(OUT, "FigS1A_4metrics_ad.png"), dpi=300, facecolor="white", edgecolor="none")
plt.close(fig)
print(f"Saved A&D 3D VisualTract panels cleanly (n = {n_vida}, q < .05)!")
