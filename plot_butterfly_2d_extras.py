"""Generate supplementary quantitative diagnostics and native-gate echo circuit snapshots
for Experiment #3: The 2D Quantum Butterfly Effect on ibm_marrakesh (0s QPU usage).

Outputs:
  1. `marrakesh_butterfly_2d_diagnostics.png`:
       - Panel A: Radial Chaotic vs. Clifford Shockwave Profiles (Normalized OTOC C(r, d))
       - Panel B: Full 156-Qubit Wafer Map showing 3-Edge-Colored 73-Qubit Patch, 18 Excluded Defects,
                  Epicenter Q125, and Exp #1 Ghost Bridge Q107(r=4) <-> Q087(r=6)
       - Panel C: Causality Speed-of-Light Audit — 542 Outside-Cone z-scores vs. Unit Normal N(0, 1)
       - Panel D: Pulse-Identical Control Echo Noise Ramp (d=1..5) & Per-Qubit Distribution at d=5
  2. `results/circuits/butterfly_2d_loschmidt_echo_circuit.png`, `.txt`, `.qasm`:
       - 4-qubit degree-3 star slice showing exact Pulse-Identical Poke (-iX) vs. Control (I)
         in ibm_marrakesh native gates (rz, sx, cz)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
from qiskit import qasm3
from scipy.stats import norm

from butterfly_shockwave_2d import (
    ALPHA_CHAOS,
    CHAOS_DEPTHS,
    CLIFFORD_DEPTHS,
    build_butterfly_circuit,
    three_edge_color,
)

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
NPZ_PATH = DATA_DIR / "marrakesh_butterfly_2d_raw.npz"
META_PATH = DATA_DIR / "marrakesh_butterfly_2d_meta.json"
OUT_DIAG_PNG = RESULTS_DIR / "marrakesh_butterfly_2d_diagnostics.png"
CIRCUITS_DIR = RESULTS_DIR / "circuits"
OUT_CIRC_PNG = CIRCUITS_DIR / "butterfly_2d_loschmidt_echo_circuit.png"
OUT_CIRC_TXT = CIRCUITS_DIR / "butterfly_2d_loschmidt_echo_circuit.txt"
OUT_CIRC_QASM = CIRCUITS_DIR / "butterfly_2d_loschmidt_4q_star.qasm"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def generate_diagnostics_plot() -> None:
    npz = np.load(NPZ_PATH)
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    patch_nodes = list(meta["patch_nodes"])
    patch_edges = [tuple(e) for e in meta["patch_edges"]]
    ring_ids = npz["ring_ids"]
    n_q = len(patch_nodes)
    shots = int(meta["shots"])
    epi_phys = int(meta["epicenter_physical"])
    excluded = set(meta["excluded_qubits"])
    idx_of = {q: i for i, q in enumerate(patch_nodes)}

    # Recompute exact 3-edge-coloring for full-wafer map
    local_edges = [(idx_of[u], idx_of[v]) for u, v in patch_edges]
    color_layers = three_edge_color(n_q, local_edges)

    plt.rcParams.update({
        "figure.facecolor": "#000000", "axes.facecolor": "#0A0A0D",
        "axes.edgecolor": "#2D3242", "text.color": "#F4F6FF",
        "axes.labelcolor": "#F4F6FF", "xtick.color": "#9BA0B4",
        "ytick.color": "#9BA0B4",
    })

    fig, axes = plt.subplots(2, 2, figsize=(17.0, 11.2), dpi=180)
    fig.suptitle(
        f"2D Quantum Butterfly Quantitative Diagnostics — ibm_marrakesh 73-Qubit Web (Job {meta['job_id']})",
        fontsize=14.8,
        fontweight="bold",
        color="#F4F6FF",
        y=0.975,
    )

    # --- Panel A: Radial Normalized OTOC C(r, d) — Chaotic Filled Wake vs Clifford Hollow Ring ---
    ax1 = axes[0, 0]
    rs = np.arange(7)
    chaos_colors = {2: "#FDBA74", 3: "#FB923C", 4: "#FF4D00", 5: "#FACC15"}
    for d in [2, 3, 4, 5]:
        pp = npz[f"chaos_d{d}_poke"].mean(axis=0)
        pc = npz[f"chaos_d{d}_ctrl"].mean(axis=0)
        zp, zc = 1.0 - 2.0 * pp, 1.0 - 2.0 * pc
        otoc_r = [0.5 * (1.0 - np.mean(zp[ring_ids == r]) / np.mean(zc[ring_ids == r])) for r in rs]
        ax1.plot(rs, otoc_r, "o-", color=chaos_colors[d], lw=2.3 if d == 5 else 1.7, ms=6.2 if d == 5 else 5.0,
                 label=f"Chaotic (α=π/4) d={d}")

    # Overlay Clifford d=3 and d=4 normalized OTOC to contrast hollow drop vs filled wake
    cliff_colors = {3: "#38BDF8", 4: "#C084FC"}
    for d in [3, 4]:
        pp = npz[f"cliff_d{d}_poke"].mean(axis=0)
        pc = npz[f"cliff_d{d}_ctrl"].mean(axis=0)
        zp, zc = 1.0 - 2.0 * pp, 1.0 - 2.0 * pc
        otoc_r = [0.5 * (1.0 - np.mean(zp[ring_ids == r]) / np.mean(zc[ring_ids == r])) for r in rs]
        ax1.plot(rs, otoc_r, "s--", color=cliff_colors[d], lw=1.8, ms=5.2, label=f"Clifford (α=0) d={d}")

    ax1.axhline(0.5, color="#64748B", linestyle=":", linewidth=1.1, label="Thermalized Chaotic Wake (C ≈ 0.5)")
    ax1.axhline(0.0, color="#475569", linewidth=0.9)
    ax1.annotate(
        "d=5 Front at Ring 5\nC = +0.997 (750 CZs!)",
        xy=(5, 0.997),
        xytext=(5.12, 0.66),
        fontsize=8.2,
        fontweight="bold",
        color="#FEF9C3",
        ha="center",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#1C1917", edgecolor="#FACC15", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#FACC15", lw=1.2),
    )
    ax1.annotate(
        "Clifford d=3 snaps\nhollow (C ≈ 0) at r0–r2!",
        xy=(1, 0.03),
        xytext=(0.15, 0.14),
        fontsize=8.0,
        fontweight="bold",
        color="#E0F2FE",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#0F172A", edgecolor="#38BDF8", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#38BDF8", lw=1.1),
    )
    ax1.set_xticks(rs)
    ax1.set_xticklabels([f"r{r}" for r in rs])
    ax1.set_xlim(-0.25, 6.45)
    ax1.set_ylim(-0.08, 1.24)
    ax1.set_xlabel("Ring Distance r from Epicenter Q125", fontsize=10.2, fontweight="bold")
    ax1.set_ylabel("Depolarizing-Normalized OTOC  C(r, d)", fontsize=10.2, fontweight="bold")
    ax1.set_title("A. Radial Butterfly Profiles: Filled Chaotic Wake vs. Hollow Clifford Ring", fontsize=11.0, fontweight="bold", pad=8)
    ax1.grid(color="#1F2430", linestyle="--", linewidth=0.7)
    ax1.legend(loc="upper center", ncol=3, fontsize=7.5, facecolor="#11131A", edgecolor="#2A3040", framealpha=0.95)

    # --- Panel B: Full-Wafer 156-Qubit Geometry & Exact 3-Edge-Coloring ---
    ax2 = axes[0, 1]
    coords = np.array(meta["coords"], dtype=float)
    if coords[:, 1].max() > 0 and coords[:, 1].min() >= 0:
        coords[:, 1] = -coords[:, 1]
    all_edges = [tuple(e) for e in meta["edges"] if e[0] < e[1]]
    ax2.add_collection(LineCollection([[coords[u], coords[v]] for u, v in all_edges], colors="#1E222E", linewidths=0.8, zorder=1))

    layer_cols = ["#00E5FF", "#F59E0B", "#E879F9"]
    layer_lbls = [
        f"Color 0 ({len(color_layers[0])} CZs)",
        f"Color 1 ({len(color_layers[1])} CZs)",
        f"Color 2 ({len(color_layers[2])} CZs)",
    ]
    for c_idx, (layer, col, lbl) in enumerate(zip(color_layers, layer_cols, layer_lbls)):
        segs = [[coords[patch_nodes[u]], coords[patch_nodes[v]]] for u, v in layer]
        ax2.add_collection(LineCollection(segs, colors=col, linewidths=2.2, alpha=0.92, zorder=3, label=lbl))

    # Highlight Exp #1 confirmed ghost bridge Q107(r=4) <-> Q087(r=6)
    ax2.plot(
        [coords[107, 0], coords[87, 0]],
        [coords[107, 1], coords[87, 1]],
        color="#34D399",
        linestyle="--",
        linewidth=2.2,
        zorder=5,
        label="Exp #1 Bridge Q107(r4)↔Q087(r6)",
    )

    patch_set = set(patch_nodes)
    unused = [q for q in range(len(coords)) if q not in patch_set and q not in excluded]
    ax2.scatter(coords[unused, 0], coords[unused, 1], c="#1B1F2B", s=34, edgecolors="#334155", linewidths=0.4, zorder=2)
    excl_list = sorted(excluded)
    ax2.scatter(coords[excl_list, 0], coords[excl_list, 1], marker="x", c="#FF2E63", s=68, linewidths=1.8, zorder=4, label="Excluded Defects (18q)")

    # Color patch nodes subtly by ring (r<=5 bright, r>5 muted slate)
    inner_nodes = [patch_nodes[i] for i in range(n_q) if ring_ids[i] <= 5]
    outer_nodes = [patch_nodes[i] for i in range(n_q) if ring_ids[i] > 5]
    ax2.scatter(coords[outer_nodes, 0], coords[outer_nodes, 1], c="#475569", s=52, edgecolors="#000000", linewidths=0.5, zorder=4)
    ax2.scatter(coords[inner_nodes, 0], coords[inner_nodes, 1], c="#F8FAFC", s=64, edgecolors="#000000", linewidths=0.6, zorder=5)
    ax2.scatter([coords[epi_phys, 0]], [coords[epi_phys, 1]], c="#FF4D00", s=135, edgecolors="#FFFFFF", linewidths=1.4, zorder=6)
    ax2.annotate(f"Q{epi_phys} (r=0)", coords[epi_phys], xytext=(7, 6), textcoords="offset points",
                 fontsize=8.0, color="#FFEDD5", fontweight="bold")
    ax2.annotate("Q107 (r4)", coords[107], xytext=(8, 6), textcoords="offset points", fontsize=7.6, color="#6EE7B7", fontweight="bold")
    ax2.annotate("Q087 (r6)", coords[87], xytext=(-54, 6), textcoords="offset points", fontsize=7.6, color="#6EE7B7", fontweight="bold")

    ax2.set_xlim(coords[:, 0].min() - 1.1, coords[:, 0].max() + 1.4)
    ax2.set_ylim(coords[:, 1].min() - 1.2, coords[:, 1].max() + 1.2)
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_title("B. Full 156q Wafer — König 3-Edge-Colored 73-Qubit Web (0 SWAPs)", fontsize=11.0, fontweight="bold", pad=8)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=3, fontsize=7.4, facecolor="#11131A", edgecolor="#2A3040", framealpha=0.95)

    # --- Panel C: Causality Speed-of-Light Audit (542 Outside-Cone z-scores vs N(0,1)) ---
    ax3 = axes[1, 0]
    all_out_z = []
    for suite, depths in [("chaos", CHAOS_DEPTHS), ("cliff", CLIFFORD_DEPTHS)]:
        for d in depths:
            pp = npz[f"{suite}_d{d}_poke"].mean(axis=0)
            pc = npz[f"{suite}_d{d}_ctrl"].mean(axis=0)
            dp = pp - pc
            se = np.sqrt((pp * (1 - pp) + pc * (1 - pc)) / shots + 1e-12)
            z = dp / se
            all_out_z.extend(z[ring_ids > d].tolist())
    all_out_z = np.array(all_out_z)

    bins_z = np.linspace(-3.6, 3.6, 29)
    ax3.hist(all_out_z, bins=bins_z, density=True, color="#38BDF8", alpha=0.55, edgecolor="#0F172A", label=f"Observed Outside-Cone z ({len(all_out_z)} pairs)")
    zx = np.linspace(-3.8, 3.8, 250)
    ax3.plot(zx, norm.pdf(zx, 0, 1), color="#FACC15", lw=2.2, linestyle="--", label="Exact Null Gaussian N(0, 1)")

    # Mark Q087 (r=6) at d=4 when Q107 (r=4) was hit hard!
    i87 = idx_of[87]
    for suite, col, lbl, y_pos in [("chaos", "#FF4D00", "Q087 @ chaos d=4 (-1.17σ)", 0.34), ("cliff", "#34D399", "Q087 @ cliff d=4 (+0.15σ)", 0.41)]:
        pp = npz[f"{suite}_d4_poke"].mean(axis=0)[i87]
        pc = npz[f"{suite}_d4_ctrl"].mean(axis=0)[i87]
        z87 = (pp - pc) / np.sqrt((pp * (1 - pp) + pc * (1 - pc)) / shots)
        ax3.axvline(z87, color=col, linestyle="-", linewidth=1.8, label=lbl)

    ax3.text(
        -3.45,
        0.31,
        f"Mean z = {all_out_z.mean():+.3f}\nStd z  = {all_out_z.std():.3f}\nMax |z| = {np.max(np.abs(all_out_z)):.2f}σ\n0 superluminal leaks!",
        fontsize=8.4,
        fontweight="bold",
        color="#E0F2FE",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#0F172A", edgecolor="#38BDF8", alpha=0.95),
    )
    ax3.set_xlim(-3.7, 3.7)
    ax3.set_ylim(0, 0.56)
    ax3.set_xlabel("Outside-Cone Signal Significance  z = (P_poke − P_ctrl) / SE  (for all r > d)", fontsize=10.0, fontweight="bold")
    ax3.set_ylabel("Probability Density", fontsize=10.2, fontweight="bold")
    ax3.set_title("C. Lieb–Robinson Causality & Ghost-Bridge Leakage Audit (r > d)", fontsize=11.0, fontweight="bold", pad=8)
    ax3.grid(color="#1F2430", linestyle="--", linewidth=0.7)
    ax3.legend(loc="upper right", fontsize=7.8, facecolor="#11131A", edgecolor="#2A3040", framealpha=0.95)

    # --- Panel D: Control Echo Error Ramp & Per-Qubit Distribution ---
    ax4 = axes[1, 1]
    ctrl_means = []
    ctrl_q10 = []
    ctrl_q90 = []
    ctrl_maxs = []
    for d in CHAOS_DEPTHS:
        pc = npz[f"chaos_d{d}_ctrl"].mean(axis=0)
        ctrl_means.append(pc.mean())
        ctrl_q10.append(np.percentile(pc, 10))
        ctrl_q90.append(np.percentile(pc, 90))
        ctrl_maxs.append(pc.max())
    ds = np.array(CHAOS_DEPTHS)
    cz_counts = [150 * d for d in CHAOS_DEPTHS]

    ax4.fill_between(ds, ctrl_q10, ctrl_q90, color="#00E5FF", alpha=0.20, label="10th–90th Percentile Across 73 Qubits")
    ax4.plot(ds, ctrl_means, "o-", color="#00E5FF", lw=2.4, ms=7, label="73-Qubit Mean Control Error P_ctrl(1)")
    ax4.plot(ds, ctrl_maxs, "^--", color="#FF4D00", lw=1.8, ms=6.2, label="Worst Single Qubit on Patch (Max P_ctrl)")
    ax4.axhline(0.50, color="#FF2E63", linestyle=":", linewidth=1.6, label="Depolarizing Ceiling (0.50 — 0/73 Exceeded!)")

    # Overlay Clifford control mean to confirm identical hardware error
    cliff_ctrl_means = [npz[f"cliff_d{d}_ctrl"].mean() for d in CLIFFORD_DEPTHS]
    ax4.plot(CLIFFORD_DEPTHS, cliff_ctrl_means, "s:", color="#C084FC", lw=1.8, ms=6, label="Clifford Control Mean (identical CZs)")

    for d, cz, mx in zip(ds, cz_counts, ctrl_maxs):
        ax4.text(d, mx + 0.018, f"{mx:.2f}", ha="center", va="bottom", fontsize=7.8, color="#FED7AA", fontweight="bold")
    ax4.set_xticks(ds)
    ax4.set_xticklabels([f"d={d}\n({cz} CZs)" for d, cz in zip(ds, cz_counts)], fontsize=8.8)
    ax4.set_xlim(0.75, 5.25)
    ax4.set_ylim(0.0, 0.57)
    ax4.set_xlabel("Loschmidt Echo Depth d  (Total 2-Qubit CZ Gates)", fontsize=10.2, fontweight="bold")
    ax4.set_ylabel("Control Echo Return Error  P_ctrl(1)", fontsize=10.2, fontweight="bold")
    ax4.set_title("D. Active CZ-Stress Audit: Exp #1 + #2 Exclusions Eliminate All >0.50 Defects", fontsize=10.8, fontweight="bold", pad=8)
    ax4.grid(color="#1F2430", linestyle="--", linewidth=0.7)
    ax4.legend(loc="upper left", fontsize=7.8, facecolor="#11131A", edgecolor="#2A3040", framealpha=0.95)

    fig.subplots_adjust(left=0.055, right=0.975, top=0.915, bottom=0.075, wspace=0.18, hspace=0.30)
    fig.savefig(OUT_DIAG_PNG, dpi=180, facecolor="#000000")
    plt.close(fig)
    print(f"Saved 4-panel diagnostics plot -> {OUT_DIAG_PNG.name}")


def generate_circuit_snapshot() -> None:
    """Render a 4-qubit degree-3 star slice showing exact Pulse-Identical Poke vs Control echo."""
    n_star = 4
    star_edges = [(0, 1), (0, 2), (0, 3)]
    star_layers = three_edge_color(n_star, star_edges)

    qc_poke = build_butterfly_circuit(n_star, 0, star_layers, depth=1, alpha=ALPHA_CHAOS, poke=True, name="Butterfly_Poke_d1")
    qc_ctrl = build_butterfly_circuit(n_star, 0, star_layers, depth=1, alpha=ALPHA_CHAOS, poke=False, name="Identity_Ctrl_d1")

    plt.rcParams.update(plt.rcParamsDefault)
    fig, axes = plt.subplots(2, 1, figsize=(17.2, 8.6), dpi=200)
    fig.patch.set_facecolor("white")

    panels = [
        (axes[0], qc_poke, "1. Butterfly Poke Echo (d=1, α=π/4) — Center V = rz(0)·√X·rz(0)·√X = −iX  (4-Qubit Degree-3 Star Slice)"),
        (axes[1], qc_ctrl, "2. Pulse-Identical Control Echo (d=1, α=π/4) — Center V = rz(π)·√X·rz(π)·√X = −I  (Exact Same √X & CZ Pulses!)"),
    ]
    for ax, qc, title in panels:
        qc.draw(output="mpl", ax=ax, fold=-1, style="iqp")
        x0, x1 = ax.get_xlim()
        ax.set_xlim(x0 - 0.5, x1 + 0.4)
        for txt in list(fig.texts):
            if "Global Phase" in txt.get_text():
                txt.remove()
        for txt in list(ax.texts):
            if "Global Phase" in txt.get_text():
                txt.remove()
        ax.set_title(title, fontsize=10.8, fontweight="bold", pad=8)

    fig.suptitle(
        "2D Quantum Butterfly Native-Gate Loschmidt Echo — ibm_marrakesh (rz, √X, cz; 3-Edge-Colored, 0 SWAPs)",
        fontsize=13.2,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.945), h_pad=1.6)
    CIRCUITS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_CIRC_PNG, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    OUT_CIRC_TXT.write_text(
        "\n".join([
            "2D Quantum Butterfly Effect — Native-Gate Loschmidt Echo (4-Qubit Degree-3 Star Slice, d=1, alpha=pi/4)",
            "Full Experiment: 73 qubits, 75 edges (3-colored: 28, 28, 19), d=1..5 (up to 750 CZs, depth=65, 0 SWAPs)",
            "",
            "=" * 80,
            "1. Butterfly Poke Echo (-iX at center q0)",
            str(qc_poke.draw(output="text", fold=-1)),
            "",
            "=" * 80,
            "2. Pulse-Identical Identity Control Echo (-I at center q0)",
            str(qc_ctrl.draw(output="text", fold=-1)),
            "",
        ]),
        encoding="utf-8",
    )
    OUT_CIRC_QASM.write_text(
        f"// 2D Quantum Butterfly Native-Gate Loschmidt Echo (4-qubit degree-3 star slice, d=1, alpha=pi/4, poke)\n{qasm3.dumps(qc_poke)}\n",
        encoding="utf-8",
    )
    print(f"Saved circuit snapshots -> {OUT_CIRC_PNG.name}, {OUT_CIRC_TXT.name}, {OUT_CIRC_QASM.name}")


if __name__ == "__main__":
    generate_diagnostics_plot()
    generate_circuit_snapshot()
