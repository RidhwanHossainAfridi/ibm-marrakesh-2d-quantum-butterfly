"""Offline 2D Quantum Butterfly Analysis, Ghost-Bridge Causality Audit & 2D Filmstrip Renderer (0s QPU)."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np

from butterfly_shockwave_2d import CHAOS_DEPTHS, CLIFFORD_DEPTHS

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
NPZ_PATH = DATA_DIR / "marrakesh_butterfly_2d_raw.npz"
META_PATH = DATA_DIR / "marrakesh_butterfly_2d_meta.json"
OUT_FILM_PNG = RESULTS_DIR / "marrakesh_butterfly_2d_filmstrip.png"
OUT_JSON = RESULTS_DIR / "marrakesh_butterfly_2d_summary.json"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

npz = np.load(NPZ_PATH)
meta = json.loads(META_PATH.read_text(encoding="utf-8"))
patch_nodes = list(meta["patch_nodes"])
patch_edges = [tuple(e) for e in meta["patch_edges"]]
ring_ids = npz["ring_ids"]
n_q = len(patch_nodes)
shots = int(meta["shots"])
idx_of = {q: i for i, q in enumerate(patch_nodes)}
epi_phys = int(meta["epicenter_physical"])

# 1. Ghost-Bridge Speed-of-Light Audit & Max Outside-Cone Outlier Check
print("=== 1. CAUSAL SPEED-OF-LIGHT & EXP #1 GHOST-BRIDGE AUDIT (r > d) ===")
causality_audit = []
for suite, depths in [("chaos", CHAOS_DEPTHS), ("cliff", CLIFFORD_DEPTHS)]:
    for d in depths:
        p_poke = npz[f"{suite}_d{d}_poke"].mean(axis=0)
        p_ctrl = npz[f"{suite}_d{d}_ctrl"].mean(axis=0)
        dp = p_poke - p_ctrl
        se = np.sqrt((p_poke * (1 - p_poke) + p_ctrl * (1 - p_ctrl)) / shots + 1e-12)
        z = dp / se
        out_idx = np.where(ring_ids > d)[0]
        worst_out = out_idx[int(np.argmax(np.abs(z[out_idx])))]
        rec = {
            "circuit": f"{suite}_d{d}",
            "n_outside_qubits": int(len(out_idx)),
            "outside_mean_dp": float(dp[out_idx].mean()),
            "outside_std_dp": float(dp[out_idx].std()),
            "max_abs_z_qubit": int(patch_nodes[worst_out]),
            "max_abs_z_ring": int(ring_ids[worst_out]),
            "max_abs_z_dp": float(dp[worst_out]),
            "max_abs_z": float(z[worst_out]),
        }
        causality_audit.append(rec)
        print(
            f"  [{suite:5s} d={d}] Outside(r>{d}, {len(out_idx):2d}q): mean ΔP={rec['outside_mean_dp']:+.4f} "
            f"(std={rec['outside_std_dp']:.4f}) | max |z|: Q{rec['max_abs_z_qubit']:03d} (r={rec['max_abs_z_ring']:2d}) "
            f"ΔP={rec['max_abs_z_dp']:+.4f} ({rec['max_abs_z']:+.2f}σ)"
        )

print("\n  Specific Check on Exp #1 Confirmed Ghost Bridge Q107 (r=4) <-> Q087 (r=6):")
ghost_bridge_checks = []
i107, i87 = idx_of[107], idx_of[87]
for suite, depths in [("chaos", [3, 4, 5]), ("cliff", [3, 4])]:
    for d in depths:
        pp = npz[f"{suite}_d{d}_poke"].mean(axis=0)
        pc = npz[f"{suite}_d{d}_ctrl"].mean(axis=0)
        dp107 = float(pp[i107] - pc[i107])
        dp87 = float(pp[i87] - pc[i87])
        se87 = float(np.sqrt((pp[i87] * (1 - pp[i87]) + pc[i87] * (1 - pc[i87])) / shots))
        z87 = dp87 / se87 if se87 > 0 else 0.0
        ghost_bridge_checks.append({
            "circuit": f"{suite}_d{d}", "q107_dp": dp107, "q87_dp": dp87, "q87_z": z87
        })
        print(f"    {suite:5s} d={d} | Q107 (r=4, inside): ΔP={dp107:+.4f} -> Q087 (r=6, outside): ΔP={dp87:+.4f} (z={z87:+.2f}σ)")

# 2. Active CZ-Stress Defect Audit on Control Echo (chaos_d5_ctrl)
print("\n=== 2. NEW ACTIVE CZ-STRESS DEFECT CHECK ON CONTROL ECHO (chaos_d5_ctrl) ===")
ctrl_d5 = npz["chaos_d5_ctrl"].mean(axis=0)
ctrl_d1 = npz["chaos_d1_ctrl"].mean(axis=0)
order_bad = np.argsort(ctrl_d5)[::-1]
ctrl_outliers = []
print(f"  Mean control error: d=1 -> {ctrl_d1.mean():.4f} | d=5 -> {ctrl_d5.mean():.4f} (std={ctrl_d5.std():.4f})")
print("  Top 8 highest-error qubits on 73-qubit 2D patch (chaos_d5_ctrl):")
for i in order_bad[:8]:
    rec = {"qubit": int(patch_nodes[i]), "ring": int(ring_ids[i]), "ctrl_d1": float(ctrl_d1[i]), "ctrl_d5": float(ctrl_d5[i])}
    ctrl_outliers.append(rec)
    print(f"    Q{rec['qubit']:03d} (r={rec['ring']:2d}): ctrl_d1={rec['ctrl_d1']:.3f} -> ctrl_d5={rec['ctrl_d5']:.3f}")

# 3. Ring-by-ring tables for JSON + heatmap
max_r_plot = 6
dp_matrix = np.zeros((len(CHAOS_DEPTHS), max_r_plot + 1))
otoc_matrix = np.zeros((len(CHAOS_DEPTHS), max_r_plot + 1))
cliff_dp_matrix = np.zeros((len(CLIFFORD_DEPTHS), max_r_plot + 1))

for di, d in enumerate(CHAOS_DEPTHS):
    pp = npz[f"chaos_d{d}_poke"].mean(axis=0)
    pc = npz[f"chaos_d{d}_ctrl"].mean(axis=0)
    zp, zc = 1.0 - 2.0 * pp, 1.0 - 2.0 * pc
    for r in range(max_r_plot + 1):
        m = ring_ids == r
        dp_matrix[di, r] = float(np.mean(pp[m] - pc[m]))
        otoc_matrix[di, r] = float(0.5 * (1.0 - np.mean(zp[m]) / np.mean(zc[m])))

for di, d in enumerate(CLIFFORD_DEPTHS):
    pp = npz[f"cliff_d{d}_poke"].mean(axis=0)
    pc = npz[f"cliff_d{d}_ctrl"].mean(axis=0)
    for r in range(max_r_plot + 1):
        m = ring_ids == r
        cliff_dp_matrix[di, r] = float(np.mean(pp[m] - pc[m]))

# 4. Render 2x5 Dark-Mode 2D Quantum Butterfly Filmstrip (`marrakesh_butterfly_2d_filmstrip.png`)
coords = np.array(meta["coords"], dtype=float)
if coords[:, 1].max() > 0 and coords[:, 1].min() >= 0:
    coords[:, 1] = -coords[:, 1]

# Crop view cleanly to the active r <= 6 shockwave zone + immediate neighbors so qubits look big & vivid
focus_mask = ring_ids <= 7
focus_nodes = [patch_nodes[i] for i in range(n_q) if focus_mask[i]]
fx = coords[focus_nodes, 0]
fy = coords[focus_nodes, 1]
xmin, xmax = fx.min() - 1.0, fx.max() + 1.0
ymin, ymax = fy.min() - 1.0, fy.max() + 1.0

patch_edge_segs = [[coords[u], coords[v]] for u, v in patch_edges]
patch_coords = coords[patch_nodes]

plt.rcParams.update({
    "figure.facecolor": "#000000", "axes.facecolor": "#07070A",
    "axes.edgecolor": "#262A36", "text.color": "#F4F6FF",
    "axes.labelcolor": "#F4F6FF", "xtick.color": "#9BA0B4",
    "ytick.color": "#9BA0B4",
})

fig, axes = plt.subplots(2, 5, figsize=(20.0, 9.0), dpi=180)
fig.suptitle(
    f"The 2D Quantum Butterfly Effect on ibm_marrakesh (73-Qubit Heavy-Hex Web, Epicenter Q{epi_phys}, Job {meta['job_id']})",
    fontsize=15.5,
    fontweight="bold",
    color="#F4F6FF",
    y=0.975,
)

def draw_2d_frame(ax, vals, title, cmap="inferno", vmax=0.75):
    ax.add_collection(LineCollection(patch_edge_segs, colors="#252A38", linewidths=1.1, zorder=1))
    sc = ax.scatter(
        patch_coords[:, 0],
        patch_coords[:, 1],
        c=np.clip(vals, -0.04, vmax),
        cmap=cmap,
        vmin=0.0,
        vmax=vmax,
        s=92,
        edgecolors="#0F1117",
        linewidths=0.6,
        zorder=3,
    )
    # Mark epicenter with a crisp white/cyan ring
    ax.scatter(
        [coords[epi_phys, 0]],
        [coords[epi_phys, 1]],
        s=155,
        facecolors="none",
        edgecolors="#00E5FF",
        linewidths=1.8,
        zorder=5,
    )
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10.2, fontweight="bold", color="#F4F6FF", pad=6)
    ax.set_xticks([])
    ax.set_yticks([])
    return sc

# Top row: Suite A Chaotic Butterfly (d = 1..5)
sc_top = None
for idx, d in enumerate(CHAOS_DEPTHS):
    pp = npz[f"chaos_d{d}_poke"].mean(axis=0)
    pc = npz[f"chaos_d{d}_ctrl"].mean(axis=0)
    dp = pp - pc
    front_val = dp_matrix[idx, d]
    sc_top = draw_2d_frame(
        axes[0, idx],
        dp,
        f"Chaotic (α=π/4) d={d}\nFront r{d}: ΔP={front_val:+.3f} (C={otoc_matrix[idx, d]:.2f})",
        cmap="inferno",
        vmax=0.72,
    )

# Bottom row cols 0..3: Suite B Clifford Hollow Ripple (d = 1..4)
sc_bot = None
for idx, d in enumerate(CLIFFORD_DEPTHS):
    pp = npz[f"cliff_d{d}_poke"].mean(axis=0)
    pc = npz[f"cliff_d{d}_ctrl"].mean(axis=0)
    dp = pp - pc
    pred = npz[f"cliff_exact_d{d}"]
    on_val = float(np.mean(dp[pred == 1]))
    sc_bot = draw_2d_frame(
        axes[1, idx],
        dp,
        f"Clifford Hollow (α=0) d={d}\nON={on_val:+.3f} | OFF={float(np.mean(dp[pred==0])):+.3f}",
        cmap="magma",
        vmax=0.72,
    )

# Bottom-Right Panel (1, 4): Lieb-Robinson Light-Cone OTOC Heatmap C_ring(d)
ax_lc = axes[1, 4]
im = ax_lc.imshow(otoc_matrix, origin="lower", aspect="auto", cmap="inferno", vmin=0.0, vmax=1.0)
for di in range(len(CHAOS_DEPTHS)):
    for r in range(max_r_plot + 1):
        val = otoc_matrix[di, r]
        txt_col = "#000000" if val > 0.62 else "#F4F6FF"
        ax_lc.text(r, di, f"{val:.2f}", ha="center", va="center", fontsize=7.6, fontweight="bold", color=txt_col)
# Overlay exact v_B = 1.0 hop/step causal light-cone boundary
ax_lc.plot([1, 5], [0, 4], color="#00E5FF", linestyle="--", linewidth=1.8, label="v_B = 1 hop/step")
ax_lc.set_xticks(range(max_r_plot + 1))
ax_lc.set_xticklabels([f"r{r}" for r in range(max_r_plot + 1)], fontsize=8.5)
ax_lc.set_yticks(range(len(CHAOS_DEPTHS)))
ax_lc.set_yticklabels([f"d={d}" for d in CHAOS_DEPTHS], fontsize=8.5)
ax_lc.set_xlabel("Ring Distance r from Q125", fontsize=9.2, fontweight="bold")
ax_lc.set_ylabel("Scrambling Depth d", fontsize=9.2, fontweight="bold")
ax_lc.set_title("Lieb–Robinson Light Cone\nNormalized OTOC C(r, d)", fontsize=10.2, fontweight="bold", pad=6)

# Add shared colorbar for the 9 2D lattice frames
cbar_ax = fig.add_axes([0.962, 0.14, 0.012, 0.72])
cb = fig.colorbar(sc_top, cax=cbar_ax)
cb.set_label("Noise-Subtracted Shockwave ΔP = P_poke − P_ctrl", fontsize=10.0, fontweight="bold")

fig.text(0.015, 0.72, "SUITE A\nChaotic\n(Filled Wake)", rotation=90, va="center", ha="center",
         fontsize=10.5, fontweight="bold", color="#FF9E64")
fig.text(0.015, 0.28, "SUITE B\nClifford\n(Hollow Ring)", rotation=90, va="center", ha="center",
         fontsize=10.5, fontweight="bold", color="#C084FC")

fig.subplots_adjust(left=0.042, right=0.948, top=0.885, bottom=0.07, wspace=0.14, hspace=0.25)
fig.savefig(OUT_FILM_PNG, dpi=180, facecolor="#000000")
plt.close(fig)

OUT_JSON.write_text(
    json.dumps(
        {
            "backend": meta["backend"],
            "job_id": meta["job_id"],
            "n_qubits": n_q,
            "epicenter": epi_phys,
            "chaos_dp_by_ring": [[round(float(x), 4) for x in row] for row in dp_matrix],
            "chaos_otoc_by_ring": [[round(float(x), 4) for x in row] for row in otoc_matrix],
            "clifford_dp_by_ring": [[round(float(x), 4) for x in row] for row in cliff_dp_matrix],
            "causality_outside_cone_audit": causality_audit,
            "exp1_ghost_bridge_q107_q87_check": ghost_bridge_checks,
            "top_control_echo_outliers_d5": ctrl_outliers,
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
)
print(f"\nSaved 2D Quantum Butterfly filmstrip -> {OUT_FILM_PNG.name}")
print(f"Saved structured JSON summary -> {OUT_JSON.name}")
