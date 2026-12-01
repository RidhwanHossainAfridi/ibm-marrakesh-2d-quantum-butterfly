"""Experiment #3: The 2D Quantum Butterfly Effect on a ~90-Qubit Heavy-Hex Web.

Films a quantum scrambling shockwave expanding ring-by-ring across a clean 2D heavy-hex
patch on `ibm_marrakesh` via a pulse-identical Time-Reversed Loschmidt Echo:
    |psi_poke(d)> = U(d)^dag (-i X_{q0}) U(d) |0...0>
    |psi_ctrl(d)> = U(d)^dag (I)         U(d) |0...0>

Combines Experiment #1 (idle/TLS/RO/telegrapher) and Experiment #2 (active CZ-stress)
hardware forensics to avoid all known defects, uses exact König / Kempe-chain
3-edge-coloring for 0-SWAP native-gate execution, and compares:
  - Suite A (Chaotic Non-Clifford / Magic, alpha = pi/4, d = 1..5): filled chaotic wake
  - Suite B (Clifford Cellular Automaton, alpha = 0, d = 1..4): hollow ripple vs exact GF(2)

Usage:
    python butterfly_shockwave_2d.py --validate   # Local 14q exact check + 0-SWAP 2D audit (0s QPU)
    python butterfly_shockwave_2d.py              # Execute all 18 circuits live on ibm_marrakesh
"""

from __future__ import annotations

import argparse
from collections import deque
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import qiskit
import qiskit_ibm_runtime
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.primitives import StatevectorSampler
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

from ibm_quantum import get_service

try:
    from qiskit_ibm_runtime.executor_sampler import Sampler
except ImportError:
    from qiskit_ibm_runtime import SamplerV2 as Sampler

# Execution & geometry parameters
MAX_RADIUS = 20         # Full clean 2D connected component around epicenter (73 pristine qubits)
PRINT_MAX_R = 6         # Print rings r = 0..6 in terminal summary (outer rings pooled in Outside)
MAX_QUBITS = 95         # Upper cap on 2D patch size
SHOTS = 2048

CHAOS_DEPTHS = [1, 2, 3, 4, 5]     # Suite A: Non-Clifford magic (alpha = pi/4)
CLIFFORD_DEPTHS = [1, 2, 3, 4]     # Suite B: Clifford hollow ripple (alpha = 0)
ALPHA_CHAOS = float(np.pi / 4.0)

# Combined Exp #1 (idle/TLS/RO/telegraphers) + Exp #2 (active CZ-stress) exclusions
EXP1_BAD_QUBITS = {4, 26, 45, 53, 65, 74, 82, 83, 91, 94, 113, 119, 130, 133, 153}
EXP2_CZ_STRESS_BAD = {29, 102, 111}

# Exp #1 FDR-confirmed non-adjacent Ramsey phase ghost bridges (for speed-of-light audit)
EXP1_GHOST_BRIDGES = [
    (7, 9), (5, 7), (87, 107), (110, 112), (131, 151), (131, 152),
]

PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_NPZ = DATA_DIR / "marrakesh_butterfly_2d_raw.npz"
OUTPUT_META = DATA_DIR / "marrakesh_butterfly_2d_meta.json"


def load_combined_exclusions() -> tuple[set[int], dict[int, float], dict[int, float]]:
    """Load Exp #1 + Exp #2 exclusions plus live T1 & live RO metrics if available."""
    bad = set(EXP1_BAD_QUBITS) | set(EXP2_CZ_STRESS_BAD)
    live_t1: dict[int, float] = {}
    live_ro: dict[int, float] = {}

    for p in [
        PROJECT_ROOT / "marrakesh_seismograph_raw.npz",
        PROJECT_ROOT / "data" / "marrakesh_seismograph_raw.npz",
    ]:
        if p.exists():
            try:
                npz = np.load(p)
                z0 = npz["zero_0us"].mean(axis=0)
                o0 = npz["one_0us"].mean(axis=0)
                ro = 0.5 * (z0 + (1.0 - o0))
                for i, v in enumerate(ro):
                    live_ro[i] = float(v)
                    if v > 0.12:
                        bad.add(i)
            except Exception:
                pass
            break

    for p in [
        PROJECT_ROOT / "marrakesh_forensics_summary.json",
        PROJECT_ROOT / "results" / "marrakesh_forensics_summary.json",
    ]:
        if p.exists():
            try:
                s1 = json.loads(p.read_text(encoding="utf-8"))
                t1_sum = s1.get("t1_summary", {})
                for q in t1_sum.get("unfitted_qubits", []):
                    bad.add(int(q))
                for i, v in enumerate(t1_sum.get("live_t1_us", [])):
                    if v is not None:
                        live_t1[i] = float(v)
                        if v < 25.0:
                            bad.add(i)
                for entry in t1_sum.get("worst_drops", []) + s1.get("worst_t1_drops", []):
                    if entry.get("live_t1_us", 999) < 35.0:
                        bad.add(int(entry["qubit"]))
            except Exception:
                pass
            break

    return bad, live_t1, live_ro


def bfs_distances(nodes: set[int], adj: dict[int, list[int]], src: int) -> dict[int, int]:
    dist = {src: 0}
    dq = deque([src])
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v in nodes and v not in dist:
                dist[v] = dist[u] + 1
                dq.append(v)
    return dist


def select_2d_patch(backend, exclude: set[int]) -> tuple[list[int], int, list[tuple[int, int]], dict[int, int]]:
    """Select the cleanest degree-3 epicenter & concentric 2D heavy-hex patch (r <= MAX_RADIUS)."""
    n_total = backend.num_qubits
    props = backend.properties()

    clean_nodes = set(range(n_total)) - set(exclude)
    adj: dict[int, list[int]] = {q: [] for q in clean_nodes}
    edge_err: dict[tuple[int, int], float] = {}
    for u, v in backend.coupling_map.get_edges():
        if u in clean_nodes and v in clean_nodes:
            if v not in adj[u]:
                adj[u].append(v)
            if u not in adj[v]:
                adj[v].append(u)
            err = 0.005
            if props:
                for g in ("cz", "ecr", "cx"):
                    try:
                        err = float(props.gate_error(g, [u, v]))
                        break
                    except Exception:
                        continue
            edge_err[(min(u, v), max(u, v))] = err

    # Score every degree-3 candidate epicenter by ring completeness (r=1..5) and low local error
    best_score = -1e9
    best_pack = None
    for cand in sorted(clean_nodes):
        if len(adj[cand]) < 3:
            continue
        dists = bfs_distances(clean_nodes, adj, cand)
        in_ball = sorted(
            [q for q, d in dists.items() if d <= MAX_RADIUS],
            key=lambda q: (dists[q], np.mean([edge_err.get((min(q, w), max(q, w)), 0.01) for w in adj[q]])),
        )[:MAX_QUBITS]
        ball_set = set(in_ball)
        ring_counts = [sum(1 for q in in_ball if dists[q] == r) for r in range(MAX_RADIUS + 1)]
        if min(ring_counts[1:6]) < 3:
            continue

        patch_edges = [(u, v) for u in in_ball for v in adj[u] if u < v and v in ball_set]
        mean_cz_err = float(np.mean([edge_err.get((u, v), 0.01) for u, v in patch_edges]))
        cycles = len(patch_edges) - len(in_ball) + 1
        # Favor rich inner rings r=1..5, full 2D patch size, 2D hex loops, and low CZ error
        score = len(in_ball) + 3.0 * cycles + 3.0 * sum(ring_counts[1:6]) - 1500.0 * mean_cz_err
        if score > best_score:
            best_score = score
            best_pack = (in_ball, cand, patch_edges, {q: dists[q] for q in in_ball})

    if best_pack is None:
        raise RuntimeError("Could not find a clean degree-3 2D patch—try relaxing exclusions.")
    return best_pack


def three_edge_color(n_local: int, local_edges: list[tuple[int, int]]) -> list[list[tuple[int, int]]]:
    """Exact König / Kempe-chain 3-edge-coloring for any bipartite graph of max degree <= 3."""
    edge_color: dict[tuple[int, int], int] = {}
    node_inc: list[dict[int, int | None]] = [{0: None, 1: None, 2: None} for _ in range(n_local)]

    def set_color(u: int, v: int, c: int) -> None:
        key = (min(u, v), max(u, v))
        edge_color[key] = c
        node_inc[u][c] = v
        node_inc[v][c] = u

    for u, v in local_edges:
        free_u = [c for c in (0, 1, 2) if node_inc[u][c] is None]
        free_v = [c for c in (0, 1, 2) if node_inc[v][c] is None]
        shared = [c for c in free_u if c in free_v]
        if shared:
            set_color(u, v, shared[0])
            continue

        # Kempe-chain swap of (c1, c2) starting from v
        c1, c2 = free_u[0], free_v[0]
        path = []
        curr, cur_c = v, c1
        while node_inc[curr][cur_c] is not None:
            nxt = node_inc[curr][cur_c]
            path.append((curr, nxt, cur_c))
            curr = nxt
            cur_c = c2 if cur_c == c1 else c1

        for a, b, c in path:
            node_inc[a][c] = None
            node_inc[b][c] = None
        for a, b, c in path:
            set_color(a, b, c2 if c == c1 else c1)
        set_color(u, v, c1)

    layers: list[list[tuple[int, int]]] = [[], [], []]
    for (u, v), c in edge_color.items():
        layers[c].append((u, v))

    # Strict verification: zero vertex conflicts inside every color layer
    for c, layer in enumerate(layers):
        used: set[int] = set()
        for u, v in layer:
            assert u not in used and v not in used, f"Color {c} conflict on {(u, v)}"
            used.update((u, v))
    return layers


def build_butterfly_circuit(
    n_q: int,
    epicenter_idx: int,
    color_layers: list[list[tuple[int, int]]],
    depth: int,
    alpha: float,
    poke: bool,
    name: str = "",
) -> QuantumCircuit:
    """Native-gate (rz, sx, cz) 2D Loschmidt Echo: U(d)^dag V_{q0} U(d) |0...0>.

    Poke (V = -iX) and Control (V = I) use identical 2-sx pulses on q0 and identical CZ layers.
    """
    q = QuantumRegister(n_q, "q")
    c = ClassicalRegister(n_q, "meas")
    qc = QuantumCircuit(q, c, name=name or f"butterfly_d{depth}_{'poke' if poke else 'ctrl'}")

    # 1. Forward scrambling U(d): [M(alpha) -> CZ(c0, c1, c2)]^d
    for _ in range(depth):
        # M(alpha) = Rz(alpha) Ry(pi/2) = Rz(alpha + pi/2) SX Rz(-pi/2)
        for i in range(n_q):
            qc.rz(-np.pi / 2, q[i])
            qc.sx(q[i])
            qc.rz(alpha + np.pi / 2, q[i])
        qc.barrier(q)
        for layer in color_layers:
            for u, v in layer:
                qc.cz(q[u], q[v])
            qc.barrier(q)

    # 2. Central Butterfly Poke vs. Pulse-Identical Identity Control
    if poke:
        qc.rz(0.0, q[epicenter_idx])
        qc.sx(q[epicenter_idx])
        qc.barrier(q[epicenter_idx])
        qc.rz(0.0, q[epicenter_idx])
        qc.sx(q[epicenter_idx])
    else:
        qc.rz(np.pi, q[epicenter_idx])
        qc.sx(q[epicenter_idx])
        qc.barrier(q[epicenter_idx])
        qc.rz(np.pi, q[epicenter_idx])
        qc.sx(q[epicenter_idx])
    qc.barrier(q)

    # 3. Exact Time-Reversal U(d)^dag: [CZ(c2, c1, c0) -> M(alpha)^dag]^d
    for _ in range(depth):
        for layer in reversed(color_layers):
            for u, v in layer:
                qc.cz(q[u], q[v])
            qc.barrier(q)
        # M(alpha)^dag = Ry(-pi/2) Rz(-alpha) = Rz(-pi/2) SX Rz(pi/2 - alpha)
        for i in range(n_q):
            qc.rz(np.pi / 2 - alpha, q[i])
            qc.sx(q[i])
            qc.rz(-np.pi / 2, q[i])
        qc.barrier(q)

    qc.measure(q, c)
    return qc


def exact_clifford_prediction(
    n_q: int, local_edges: list[tuple[int, int]], epicenter_idx: int, max_d: int
) -> dict[int, np.ndarray]:
    """Exact GF(2) cellular automaton prediction x_{k+1} = A x_k ^ x_{k-1} for Suite B (alpha=0)."""
    A = np.zeros((n_q, n_q), dtype=np.int8)
    for u, v in local_edges:
        A[u, v] = 1
        A[v, u] = 1
    x_prev = np.zeros(n_q, dtype=np.int8)
    x_curr = np.zeros(n_q, dtype=np.int8)
    x_curr[epicenter_idx] = 1
    preds = {0: x_curr.copy()}
    for d in range(1, max_d + 1):
        x_next = (A @ x_curr + x_prev) % 2
        preds[d] = x_next.copy()
        x_prev, x_curr = x_curr, x_next
    return preds


def bitarray_to_bool_matrix(bit_array) -> np.ndarray:
    if hasattr(bit_array, "to_bool_array"):
        return bit_array.to_bool_array(order="little")
    strings = bit_array.get_bitstrings()
    return np.array([[ch == "1" for ch in reversed(s)] for s in strings], dtype=bool)


def build_specs() -> list[tuple[str, str, int, float, bool]]:
    specs = []
    for d in CHAOS_DEPTHS:
        specs.append((f"chaos_d{d}_poke", "chaos", d, ALPHA_CHAOS, True))
        specs.append((f"chaos_d{d}_ctrl", "chaos", d, ALPHA_CHAOS, False))
    for d in CLIFFORD_DEPTHS:
        specs.append((f"cliff_d{d}_poke", "cliff", d, 0.0, True))
        specs.append((f"cliff_d{d}_ctrl", "cliff", d, 0.0, False))
    return specs


def summarize_rings(p_poke: np.ndarray, p_ctrl: np.ndarray, ring_ids: np.ndarray, max_r: int) -> str:
    parts = []
    for r in range(max_r + 1):
        mask = ring_ids == r
        if not np.any(mask):
            continue
        dp = float(np.mean(p_poke[mask] - p_ctrl[mask]))
        parts.append(f"r{r}:{dp:+.3f}")
    return " | ".join(parts)


def summarize_otoc_rings(p_poke: np.ndarray, p_ctrl: np.ndarray, ring_ids: np.ndarray, max_r: int) -> str:
    """Depolarizing-normalized butterfly OTOC C_i(d) = 0.5 * (1 - <Z>_poke / <Z>_ctrl)."""
    z_poke = 1.0 - 2.0 * p_poke
    z_ctrl = 1.0 - 2.0 * p_ctrl
    parts = []
    for r in range(max_r + 1):
        mask = ring_ids == r
        if not np.any(mask):
            continue
        # Ratio of ring means is robust against individual near-zero <Z>_ctrl denominators
        zc = float(np.mean(z_ctrl[mask]))
        zp = float(np.mean(z_poke[mask]))
        c_val = 0.5 * (1.0 - zp / zc) if abs(zc) > 0.05 else float("nan")
        parts.append(f"r{r}:{c_val:+.3f}")
    return " | ".join(parts)


def run_local_mini_2d_validation(patch_nodes, epicenter, patch_edges, dist_map) -> None:
    """Exact statevector sanity check on the r <= 3 sub-patch (~14 qubits, 0 QPU seconds)."""
    mini_nodes = [q for q in patch_nodes if dist_map[q] <= 3][:14]
    mini_set = set(mini_nodes)
    idx_map = {q: i for i, q in enumerate(mini_nodes)}
    mini_edges = [(idx_map[u], idx_map[v]) for u, v in patch_edges if u in mini_set and v in mini_set]
    mini_layers = three_edge_color(len(mini_nodes), mini_edges)
    mini_rings = np.array([dist_map[q] for q in mini_nodes])
    epi_i = idx_map[epicenter]
    cliff_pred = exact_clifford_prediction(len(mini_nodes), mini_edges, epi_i, max_d=3)

    print(f"=== LOCAL {len(mini_nodes)}-QUBIT 2D EXACT PHYSICS CHECK (r <= 3, 0 QPU SECONDS) ===")
    sim_specs = [
        ("chaos_d1", 1, ALPHA_CHAOS), ("chaos_d2", 2, ALPHA_CHAOS), ("chaos_d3", 3, ALPHA_CHAOS),
        ("cliff_d1", 1, 0.0),         ("cliff_d2", 2, 0.0),         ("cliff_d3", 3, 0.0),
    ]
    circs = []
    for name, d, alpha in sim_specs:
        circs.append(build_butterfly_circuit(len(mini_nodes), epi_i, mini_layers, d, alpha, poke=True, name=f"{name}_p"))
        circs.append(build_butterfly_circuit(len(mini_nodes), epi_i, mini_layers, d, alpha, poke=False, name=f"{name}_c"))
    res = StatevectorSampler().run(circs, shots=2048).result()

    for idx, (name, d, alpha) in enumerate(sim_specs):
        p_poke = bitarray_to_bool_matrix(res[2 * idx].data.meas).mean(axis=0)
        p_ctrl = bitarray_to_bool_matrix(res[2 * idx + 1].data.meas).mean(axis=0)
        outside_max = float(np.max(p_poke[mini_rings > d])) if np.any(mini_rings > d) else 0.0
        extra = ""
        if alpha == 0.0:
            exact_err = float(np.max(np.abs(p_poke - cliff_pred[d])))
            extra = f" | GF(2) max err={exact_err:.4f}"
        print(
            f"  {name:8s} | Ctrl max={p_ctrl.max():.4f} | Outside(r>{d})={outside_max:.4f} | "
            f"{summarize_rings(p_poke, p_ctrl, mini_rings, 3)}{extra}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Experiment #3: 2D Quantum Butterfly Effect on ibm_marrakesh")
    parser.add_argument("--validate", action="store_true", help="Run local 2D physics check + transpilation check (0s QPU)")
    args = parser.parse_args()

    service = get_service()
    backend = service.backend("ibm_marrakesh")
    exclude, live_t1, live_ro = load_combined_exclusions()

    patch_nodes, epicenter, patch_edges, dist_map = select_2d_patch(backend, exclude)
    n_q = len(patch_nodes)
    idx_map = {q: i for i, q in enumerate(patch_nodes)}
    local_edges = [(idx_map[u], idx_map[v]) for u, v in patch_edges]
    color_layers = three_edge_color(n_q, local_edges)
    ring_ids = np.array([dist_map[q] for q in patch_nodes], dtype=np.int16)
    epi_idx = idx_map[epicenter]
    ring_hist = {int(r): int(np.sum(ring_ids == r)) for r in range(int(ring_ids.max()) + 1)}

    # Check which Exp #1 confirmed ghost bridges fall inside the selected 2D patch
    in_patch_bridges = [
        (u, v, dist_map[u], dist_map[v])
        for u, v in EXP1_GHOST_BRIDGES
        if u in dist_map and v in dist_map
    ]

    print(
        f"Target: {backend.name} | Clean 2D Patch: {n_q} qubits, {len(local_edges)} edges "
        f"(3-colored: {[len(l) for l in color_layers]})"
    )
    print(f"  Epicenter: Q{epicenter:03d} (degree 3) | Excluded {len(exclude)} Exp#1+Exp#2 defects | Ring counts: {ring_hist}")
    if live_t1 and live_ro:
        avg_t1 = float(np.mean([live_t1[q] for q in patch_nodes if q in live_t1]))
        avg_ro = float(np.mean([live_ro[q] for q in patch_nodes if q in live_ro]) * 100.0)
        print(f"  Live patch health (from Exp #1): mean T1={avg_t1:.1f} us | mean RO error={avg_ro:.2f}%")
    print(f"  Exp #1 ghost bridges inside 2D patch: {in_patch_bridges}\n")

    if args.validate:
        run_local_mini_2d_validation(patch_nodes, epicenter, patch_edges, dist_map)

    specs = build_specs()
    circuits = [
        build_butterfly_circuit(n_q, epi_idx, color_layers, d, alpha, poke, name=name)
        for name, _, d, alpha, poke in specs
    ]

    # Strict optimization_level=0 + routing_method="none" preserves exact native echo structure
    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=0,
        initial_layout=patch_nodes,
        routing_method="none",
    )
    isa_circuits = pm.run(circuits)

    print("\n=== TRANSPILATION & NOISE-MATCH AUDIT ===")
    transpile_meta = []
    for i in range(0, len(specs), 2):
        op_p = {k: int(v) for k, v in isa_circuits[i].count_ops().items()}
        op_c = {k: int(v) for k, v in isa_circuits[i + 1].count_ops().items()}
        assert "swap" not in op_p and "swap" not in op_c, "Unexpected SWAP!"
        assert op_p.get("cz", 0) == op_c.get("cz", 0), "CZ mismatch between poke and ctrl!"
        assert op_p.get("sx", 0) == op_c.get("sx", 0), "SX mismatch between poke and ctrl!"
        for offset, ops in ((0, op_p), (1, op_c)):
            s = specs[i + offset]
            transpile_meta.append({
                "name": s[0], "suite": s[1], "depth_d": s[2], "alpha": s[3], "poke": s[4],
                "circuit_depth": int(isa_circuits[i + offset].depth()),
                "cz": ops.get("cz", 0), "sx": ops.get("sx", 0), "rz": ops.get("rz", 0),
            })
        if specs[i][2] in (1, 4, 5):
            print(
                f"  {specs[i][0]:14s} vs ctrl -> depth={isa_circuits[i].depth():3d} | "
                f"cz={op_p.get('cz', 0):4d} | sx={op_p.get('sx', 0):4d} (0 SWAPs, 100% pulse-matched)"
            )

    if args.validate:
        print("\nValidation passed! Remove --validate to launch the 2D Butterfly Shockwave live on ibm_marrakesh.")
        return

    coords = None
    try:
        cfg = backend.configuration()
        if hasattr(cfg, "coords") and cfg.coords is not None:
            coords = [[float(c[0]), float(c[1])] for c in cfg.coords]
    except Exception:
        coords = None

    sampler = Sampler(mode=backend)
    job = sampler.run(isa_circuits, shots=SHOTS)
    job_id = job.job_id()
    print(f"\nSubmitted Job ID: {job_id} ({len(isa_circuits)} circuits x {SHOTS} shots on {n_q} qubits)...", flush=True)
    result = job.result()
    now_utc = datetime.now(timezone.utc)
    now_local = now_utc.astimezone()

    mats = {specs[i][0]: bitarray_to_bool_matrix(result[i].data.meas) for i in range(len(specs))}
    cliff_preds = exact_clifford_prediction(n_q, local_edges, epi_idx, max_d=max(CLIFFORD_DEPTHS))

    job_usage_s = None
    try:
        job_usage_s = job.usage()
    except Exception as exc:
        print(f"Job usage unavailable: {exc}")

    job_usage_metrics = None
    try:
        job_usage_metrics = job.metrics().get("usage")
    except Exception as exc:
        print(f"Job metrics unavailable: {exc}")

    account_usage = None
    try:
        account_usage = service.usage()
    except Exception as exc:
        print(f"Account usage unavailable: {exc}")

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        OUTPUT_NPZ,
        **mats,
        patch_nodes=np.array(patch_nodes, dtype=np.int16),
        ring_ids=ring_ids,
        local_edges=np.array(local_edges, dtype=np.int16),
        **{f"cliff_exact_d{d}": cliff_preds[d] for d in CLIFFORD_DEPTHS},
    )
    with open(OUTPUT_META, "w", encoding="utf-8") as f:
        json.dump(
            {
                "experiment": "2D Quantum Butterfly Effect (Loschmidt Echo & OTOC on Heavy-Hex Web)",
                "backend": backend.name,
                "job_id": job_id,
                "timestamp_utc": now_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "timestamp_local": now_local.isoformat(timespec="seconds"),
                "n_qubits": n_q,
                "epicenter_physical": epicenter,
                "epicenter_local": epi_idx,
                "patch_nodes": patch_nodes,
                "patch_edges": patch_edges,
                "color_layers_counts": [len(l) for l in color_layers],
                "ring_counts": ring_hist,
                "excluded_qubits": sorted(exclude),
                "in_patch_exp1_ghost_bridges": [
                    {"u": u, "v": v, "r_u": ru, "r_v": rv} for u, v, ru, rv in in_patch_bridges
                ],
                "edges": [list(e) for e in backend.coupling_map.get_edges()],
                "coords": coords,
                "shots": SHOTS,
                "alpha_chaos": ALPHA_CHAOS,
                "specs": transpile_meta,
                "usage": {
                    "qpu_charge_time_seconds": job_usage_s,
                    "resource_units": (job_usage_metrics or {}).get("value"),
                    "quota_consumed_seconds": (account_usage or {}).get("usage_consumed_seconds"),
                    "quota_limit_seconds": (account_usage or {}).get("usage_limit_seconds"),
                    "quota_remaining_seconds": (account_usage or {}).get("usage_remaining_seconds"),
                },
                "versions": {
                    "qiskit": qiskit.__version__,
                    "qiskit_ibm_runtime": qiskit_ibm_runtime.__version__,
                },
            },
            f,
            indent=2,
        )
    print(f"Saved raw 2D dataset -> {OUTPUT_NPZ.name} & {OUTPUT_META.name}\n")

    print("=== SUITE A: 2D CHAOTIC BUTTERFLY SHOCKWAVE (Delta P = P_poke - P_ctrl by Ring) ===")
    for d in CHAOS_DEPTHS:
        p_poke = mats[f"chaos_d{d}_poke"].mean(axis=0)
        p_ctrl = mats[f"chaos_d{d}_ctrl"].mean(axis=0)
        out_mask = ring_ids > d
        out_dp = float(np.mean(p_poke[out_mask] - p_ctrl[out_mask])) if np.any(out_mask) else float("nan")
        print(
            f"  d={d} | Mean Ctrl P1={p_ctrl.mean():.3f} | Outside(r>{d})={out_dp:+.4f} | "
            f"{summarize_rings(p_poke, p_ctrl, ring_ids, PRINT_MAX_R)}"
        )

    print("\n=== SUITE A (DEPOLARIZING-NORMALIZED OTOC C_ring(d) = 0.5*(1 - <Z>_poke/<Z>_ctrl)) ===")
    for d in CHAOS_DEPTHS:
        p_poke = mats[f"chaos_d{d}_poke"].mean(axis=0)
        p_ctrl = mats[f"chaos_d{d}_ctrl"].mean(axis=0)
        print(f"  d={d} | {summarize_otoc_rings(p_poke, p_ctrl, ring_ids, PRINT_MAX_R)}")

    print("\n=== SUITE B: CLIFFORD HOLLOW RIPPLE vs. EXACT GF(2) GROUND TRUTH ===")
    for d in CLIFFORD_DEPTHS:
        p_poke = mats[f"cliff_d{d}_poke"].mean(axis=0)
        p_ctrl = mats[f"cliff_d{d}_ctrl"].mean(axis=0)
        pred = cliff_preds[d]
        on_dp = float(np.mean((p_poke - p_ctrl)[pred == 1]))
        off_dp = float(np.mean((p_poke - p_ctrl)[pred == 0]))
        print(
            f"  d={d} | Predicted-ON Delta={on_dp:+.4f} vs Predicted-OFF Delta={off_dp:+.4f} | "
            f"{summarize_rings(p_poke, p_ctrl, ring_ids, PRINT_MAX_R)}"
        )

    print("\n=== QPU USAGE & MONTHLY QUOTA ===")
    print(f"  Job QPU usage (s): {job_usage_s} (resource_units: {(job_usage_metrics or {}).get('value')})")
    if account_usage:
        print(
            f"  Account quota: consumed={account_usage.get('usage_consumed_seconds')}s / "
            f"{account_usage.get('usage_limit_seconds')}s "
            f"(remaining={account_usage.get('usage_remaining_seconds')}s)"
        )


if __name__ == "__main__":
    main()
