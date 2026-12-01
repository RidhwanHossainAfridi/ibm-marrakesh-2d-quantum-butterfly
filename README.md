# The 2D Quantum Butterfly Effect (`ibm_marrakesh`, 73-Qubit Heavy-Hex Web)

Live 2D quantum scrambling and **Lieb–Robinson butterfly velocity** experiment executed on a pristine **73-qubit, 75-edge 2D heavy-hex web** ($2^{73} \approx 9.4 \times 10^{21}$ computational basis states) on IBM Quantum's 156-qubit Heron r2 superconducting processor (`ibm_marrakesh`).

Combining hardware forensics from [**Experiment #1 (`ibm-marrakesh-156q-seismograph`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-156q-seismograph) and [**Experiment #2 (`ibm-marrakesh-false-vacuum-decay`)**](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-false-vacuum-decay) eliminates all 18 known idle, TLS, readout, and active `CZ`-stress defects. Using an exact **König / Kempe-chain 3-edge-coloring** and a **pulse-identical native-gate Loschmidt echo**, the 2D chaotic shockwave expands cleanly through **all 5 concentric rings** (`C(r5, d=5) = +0.997`, `750 CZ` gates, `0 SWAPs`, `depth = 65`) in just **12 seconds** of QPU time while maintaining an exact causal speed limit (`Outside(r > d) = ±0.0017`) across all 542 outside-cone measurements.

![10-Panel 2D Quantum Butterfly Filmstrip and Lieb-Robinson Light Cone](results/marrakesh_butterfly_2d_filmstrip.png)

---

## Executive Summary (Job `dc7f2hinj2vs73doco1g`)

| Metric | Live `ibm_marrakesh` Result |
| :--- | :--- |
| **Backend** | `ibm_marrakesh` (156-qubit Heron r2, Open Plan) |
| **IBM Quantum Job ID** | `dc7f2hinj2vs73doco1g` (`2026-12-01T16:09:57Z`) |
| **Active 2D Heavy-Hex Web** | **73 qubits, 75 edges** (3 full 2D hex loops, degree-3 epicenter **`Q125`**, Hilbert space $2^{73} \approx 9.4 \times 10^{21}$) |
| **Combined Forensics Exclusions** | **18 defects excluded** (15 Exp #1 idle/TLS/RO/telegraphers + 3 Exp #2 active `CZ`-stress sites `Q029, Q102, Q111`) |
| **Live Patch Health (from Exp #1)** | Mean live $T_1$ = **`132.4 µs`** (vs. `113.3 µs` chip median), mean live readout error = **`2.28%`** |
| **König 3-Edge-Coloring & Depth** | 3 parallel layers `[28, 28, 19]` `CZ`s/step; **0 SWAPs**; `d = 5` compiles to **`depth = 65`**, **`750 CZ`**, **`732 √X`** |
| **Batch Size & QPU Time** | 18 circuits × 2,048 shots (36,864 shots; 2.69M qubit measurements); **12 seconds** billed (`0.195367` RU) |
| **Suite A — 2D Chaotic Front (`d = 1..5`)** | Normalized OTOC front: `r1: 0.966 → r2: 0.974 → r3: 0.961 → r4: 0.937 → r5: 0.997` ($v_B = 1.0\text{ hop/step}$) |
| **Suite A — Chaotic Wake (`r < d`)** | Filled glowing wake (`C ≈ 0.34–0.59`) matching exact 13q simulator (`r0: 0.493, 0.258, 0.524` vs. exact `0.500, 0.250, 0.500`) |
| **Suite B — Clifford Hollow Ripple** | Exact GF(2) cellular automaton match: `Predicted-ON = +0.830 → +0.457` vs. `Predicted-OFF = -0.0011..+0.0015` |
| **Lieb–Robinson Causality Audit** | **0 superluminal leaks** across 542 outside-cone measurements (`mean z = +0.025`, `std = 0.914`, `max |z| = 3.10σ`) |
| **Exp #1 Ghost-Bridge Audit** | `Q107 (r=4) ↔ Q087 (r=6)`: when `Q107` hits `+0.510 / +0.567` at `d = 4`, `Q087` stays `-0.015 (-1.17σ) / +0.002 (+0.15σ)` |
| **Active `CZ`-Stress Control Check** | **0 / 73 qubits** exceeded `0.50` depolarizing floor at `d = 5` (mean `ctrl_d5 = 0.328`, worst `Q048 = 0.465`) |

---

## 1. Mathematical & Circuit Architecture

We implement a **Time-Reversed Loschmidt Echo** directly in `ibm_marrakesh`'s native gate set (`rz`, `sx` = $\sqrt{X}$, `cz`) at `optimization_level = 0` and `routing_method = "none"`:

$$|\psi_{\text{poke}}(d)\rangle = U(d)^\dagger \, V_{\text{poke}}^{(q_0)} \, U(d) \, |0\dots 0\rangle \quad \text{vs.} \quad |\psi_{\text{ctrl}}(d)\rangle = U(d)^\dagger \, V_{\text{ctrl}}^{(q_0)} \, U(d) \, |0\dots 0\rangle$$

1. **Forward Scrambling Layer $U(1) = C_{\text{2D}} \cdot M(\alpha)$:**
   - Single-qubit mixer on every qubit: $M(\alpha) = R_z(\alpha + \frac{\pi}{2})\,\sqrt{X}\,R_z(-\frac{\pi}{2}) = e^{i\pi/4} R_z(\alpha) R_y(\frac{\pi}{2})$.
   - Full 2D entangler $C_{\text{2D}} = \prod_{(u,v)\in E} \text{CZ}_{u,v}$ partitioned into **3 conflict-free parallel layers** (`[28, 28, 19]`) via exact König / Kempe-chain 3-edge-coloring (guaranteed for any bipartite heavy-hex graph with $\Delta \le 3$).
2. **Pulse-Identical Center Perturbation on Epicenter `Q125`:**
   - **Butterfly Poke:** $V_{\text{poke}} = R_z(0)\,\sqrt{X}\,R_z(0)\,\sqrt{X} = \text{SX}^2 = e^{-i\pi/2} X_{q_0}$ (up to global phase).
   - **Identity Control:** $V_{\text{ctrl}} = R_z(\pi)\,\sqrt{X}\,R_z(\pi)\,\sqrt{X} = (-i Z)\,\sqrt{X}\,(-i Z)\,\sqrt{X} = -\sqrt{X}^\dagger \sqrt{X} = -I$.
   - Both circuits execute the **exact same number of physical $\sqrt{X}$ and `CZ` microwave pulses** (`732 √X`, `750 CZ` at `d = 5`), differing only in zero-duration virtual `Rz` frame angles.
3. **Exact Time-Reversal $U(d)^\dagger$:** Reverses the 3 `CZ` color layers and applies $M(\alpha)^\dagger = R_z(-\frac{\pi}{2})\,\sqrt{X}\,R_z(\frac{\pi}{2} - \alpha)$.
4. **Two Complementary Regimes:**
   - **Suite A (Non-Clifford Chaotic / Magic, $\alpha = \pi/4$, `d = 1..5`):** $R_z(\pi/4) = T$ injects magic at every site and step, generating a filled, thermalizing 2D butterfly wake behind a sharp $v_B = 1.0\text{ hop/step}$ front.
   - **Suite B (Clifford Cellular Automaton, $\alpha = 0$, `d = 1..4`):** Reduces exactly to a deterministic GF(2) linear cellular automaton over the 73-qubit adjacency matrix $A$:
     $$x_{k+1} = (A x_k + x_{k-1}) \bmod 2, \quad x_0 = e_{q_0}$$
     providing an exact 0/1 ground truth on all 73 qubits (verified to `0.0000` error on local statevector simulation).

### Observables

For each qubit $i$ at graph distance $r$ from epicenter `Q125`, we compute both:
1. **Noise-Subtracted Shockwave:** $\Delta P_i(d) = P_i^{\text{poke}}(1) - P_i^{\text{ctrl}}(1)$
2. **Depolarizing-Normalized Butterfly OTOC (ring mean):** $C_{\text{ring}}(d) = \frac{1}{2}\!\left(1 - \frac{\overline{\langle Z \rangle}_{\text{poke}}}{\overline{\langle Z \rangle}_{\text{ctrl}}}\right)$, where $\langle Z_i \rangle = 1 - 2P_i(1)$.

---

## 2. Quantitative Diagnostics & Full Wafer Layout

![4-Panel 2D Quantum Butterfly Quantitative Diagnostics](results/marrakesh_butterfly_2d_diagnostics.png)

### 2.1 Suite A — 2D Chaotic Butterfly (`α = π/4`): Raw Shockwave `ΔP` by Ring

| Depth `d` | Total `CZ`s | Circuit Depth | Mean `P_ctrl(1)` | `Outside (r > d)` | `r0` (1q) | `r1` (3q) | `r2` (3q) | `r3` (6q) | `r4` (6q) | `r5` (10q) | `r6` (6q) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 150 | 17 | `0.059` | `+0.0015` | `+0.373` | **`+0.845`** | `+0.001` | `+0.005` | `+0.003` | `-0.001` | `+0.002` |
| `2` | 300 | 29 | `0.119` | `-0.0010` | `+0.143` | `+0.340` | **`+0.713`** | `-0.000` | `-0.003` | `+0.003` | `+0.002` |
| `3` | 450 | 41 | `0.191` | `-0.0016` | `+0.209` | `+0.189` | `+0.237` | **`+0.587`** | `-0.000` | `-0.000` | `+0.003` |
| `4` | 600 | 53 | `0.260` | `-0.0009` | `+0.119` | `+0.165` | `+0.188` | `+0.200` | **`+0.458`** | `-0.007` | `-0.000` |
| `5` | 750 | 65 | `0.328` | `+0.0017` | `+0.077` | `+0.080` | `+0.064` | `+0.129` | `+0.136` | **`+0.388`** | `-0.004` |

### 2.2 Suite A — Depolarizing-Normalized Butterfly OTOC `C_ring(d)`

| Depth `d` | `r0` (1q) | `r1` (3q) | `r2` (3q) | `r3` (6q) | `r4` (6q) | `r5` (10q) | `r6` (6q) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | `+0.493` | **`+0.966`** | `+0.001` | `+0.005` | `+0.004` | `-0.001` | `+0.002` |
| `2` | `+0.258` | `+0.497` | **`+0.974`** | `-0.000` | `-0.004` | `+0.004` | `+0.003` |
| `3` | `+0.524` | `+0.373` | `+0.499` | **`+0.961`** | `-0.000` | `-0.001` | `+0.005` |
| `4` | `+0.500` | `+0.487` | `+0.590` | `+0.497` | **`+0.937`** | `-0.014` | `-0.001` |
| `5` | `+0.482` | `+0.414` | `+0.341` | `+0.514` | `+0.477` | **`+0.997`** | `-0.011` |

*(Compare `d = 1..3` live hardware against the exact 13-qubit statevector simulator: `d=1` `(0.493, 0.966)` vs. exact `(0.500, 1.000)`; `d=2` `(0.258, 0.497, 0.974)` vs. exact `(0.250, 0.500, 1.000)`; `d=3` `(0.524, 0.373, 0.499, 0.961)` vs. exact `(0.500, 0.375, 0.500, 1.000)`.)*

### 2.3 Suite B — Clifford Hollow Ripple (`α = 0`) vs. Exact GF(2) Cellular Automaton

| Depth `d` | Predicted-ON `ΔP` | Predicted-OFF `ΔP` | `r0` | `r1` | `r2` | `r3` | `r4` | `r5` | `r6` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | **`+0.8301`** | `+0.0003` | `-0.022` | **`+0.830`** | `-0.002` | `+0.003` | `-0.002` | `+0.002` | `+0.003` |
| `2` | **`+0.7127`** | `+0.0013` | `+0.043` | `-0.004` | **`+0.713`** | `+0.000` | `+0.001` | `+0.003` | `+0.001` |
| `3` | **`+0.5925`** | `+0.0015` | `-0.017` | `+0.023` | `-0.008` | **`+0.593`** | `-0.003` | `+0.004` | `-0.003` |
| `4` | **`+0.4572`** | `-0.0011` | `-0.013` | `+0.015` | **`+0.364`**\* | `-0.003` | **`+0.504`** | `-0.008` | `+0.003` |

*\*At `d = 4`, `r2` lights up in Suite B because degree-2 heavy-hex edge nodes receive an odd number (`1`) of back-propagating excitations under $x_4 = (A x_3 + x_2) \bmod 2$, which live hardware reproduces cleanly while keeping all Predicted-OFF sites at `-0.0011`.*

### 2.4 Causality Speed-of-Light & Experiment #1 Ghost-Bridge Leakage Audit

Across all **542** outside-cone (`r > d`) qubit-depth measurements across Suites A and B, the standardized difference $z = (P_{\text{poke}} - P_{\text{ctrl}}) / \text{SE}$ follows a clean zero-mean null distribution (`mean = +0.025`, `std = 0.914`, `max |z| = 3.10σ`—zero superluminal violations).

Specifically testing the Experiment #1 FDR-confirmed Ramsey phase bridge **`Q107 (r = 4) ↔ Q087 (r = 6)`** right as the butterfly shockwave strikes `Q107`:

| Circuit | `Q107` (`r = 4`, inside cone) `ΔP` | `Q087` (`r = 6`, outside cone) `ΔP` | `Q087` Significance `z` | Verdict |
| :--- | ---: | ---: | ---: | :--- |
| `chaos_d3` | `-0.0054` | `-0.0005` | `-0.04σ` | Null (pre-arrival) |
| **`chaos_d4`** | **`+0.5103`** | **`-0.0151`** | **`-1.17σ`** | **Zero superluminal leakage** |
| `chaos_d5` | `+0.1284` | `-0.0083` | `-0.59σ` | Zero superluminal leakage |
| `cliff_d3` | `+0.0010` | `+0.0034` | `+0.31σ` | Null (pre-arrival) |
| **`cliff_d4`** | **`+0.5674`** | **`+0.0020`** | **`+0.15σ`** | **Zero superluminal leakage** |

*(Unlike Experiment #1's `30 µs` static idle Ramsey delay, the fast pulsed Loschmidt echo naturally suppresses static residual $ZZ$ crosstalk across `hop = 2` via rapid frame flipping.)*

---

## 3. Pulse-Identical Native-Gate Circuit Snapshot

![2D Quantum Butterfly Native-Gate Loschmidt Echo Circuit](results/circuits/butterfly_2d_loschmidt_echo_circuit.png)

---

## Repository Contents

- **Live QPU Experiment, 2D Patch Selector & König 3-Coloring:** [butterfly_shockwave_2d.py](butterfly_shockwave_2d.py) (supports `--validate` for local 13q exact check + 0-SWAP pulse-match audit)
- **Offline Causality Audit & 10-Panel 2D Filmstrip Renderer:** [analyze_butterfly_2d.py](analyze_butterfly_2d.py)
- **Offline Quantitative Diagnostics & Circuit Snapshot Generator:** [plot_butterfly_2d_extras.py](plot_butterfly_2d_extras.py)
- **IBM Credentials Loader:** [ibm_quantum.py](ibm_quantum.py)
- **Raw 73-Qubit Dataset (18 × 2,048 × 73 = 2.69M measurements + GF(2) exact):** [data/marrakesh_butterfly_2d_raw.npz](data/marrakesh_butterfly_2d_raw.npz)
- **Patch Geometry, Exclusions, Transpilation & 2D Coords Metadata:** [data/marrakesh_butterfly_2d_meta.json](data/marrakesh_butterfly_2d_meta.json)
- **Structured Audit Summary (JSON):** [results/marrakesh_butterfly_2d_summary.json](results/marrakesh_butterfly_2d_summary.json)
- **Detailed Technical Report:** [results/marrakesh_butterfly_2d_report.md](results/marrakesh_butterfly_2d_report.md)
- **Visual Figures & Circuit Snapshots:**
  - [results/marrakesh_butterfly_2d_filmstrip.png](results/marrakesh_butterfly_2d_filmstrip.png)
  - [results/marrakesh_butterfly_2d_diagnostics.png](results/marrakesh_butterfly_2d_diagnostics.png)
  - [results/circuits/butterfly_2d_loschmidt_echo_circuit.png](results/circuits/butterfly_2d_loschmidt_echo_circuit.png)
  - [results/circuits/butterfly_2d_loschmidt_echo_circuit.txt](results/circuits/butterfly_2d_loschmidt_echo_circuit.txt)
  - [results/circuits/butterfly_2d_loschmidt_4q_star.qasm](results/circuits/butterfly_2d_loschmidt_4q_star.qasm)

---

## Reproducing Offline (0s QPU Time, No IBM Account Needed)

All 2,691,072 live qubit measurements (`data/marrakesh_butterfly_2d_raw.npz`) and patch metadata (`data/marrakesh_butterfly_2d_meta.json`) are included so you can reproduce every OTOC curve, causality audit, and figure locally:

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux / macOS:
# source .venv/bin/activate
pip install -r requirements.txt

# Re-run causality & ghost-bridge audit and 10-panel 2D filmstrip
python analyze_butterfly_2d.py

# Re-render 4-panel diagnostics (radial OTOC, 3-colored wafer, causality histogram, CZ-stress ramp) and circuit snapshots
python plot_butterfly_2d_extras.py
```

## Running Fresh Live Data on `ibm_marrakesh`

1. Copy `.env.example` to `.env` and add your IBM Quantum Platform API key.
2. Run the local exact 2D physics check + 0-SWAP pulse-match validation (0s QPU time):
   ```bash
   python butterfly_shockwave_2d.py --validate
   ```
3. Execute all 18 circuits live on `ibm_marrakesh` (~12s QPU time):
   ```bash
   python butterfly_shockwave_2d.py
   ```

## Related Experiments in This Series

1. [ibm-quantum-chsh-bell-test](https://github.com/RidhwanHossainAfridi/ibm-quantum-chsh-bell-test) — Live CHSH Bell inequality violation (`|S| = 2.6333 ± 0.0235`, `26.93σ`)
2. [blind-brane-5d-interferometer](https://github.com/RidhwanHossainAfridi/blind-brane-5d-interferometer) — Synthetic 5D Golden-Ratio extra-dimensions interferometer (`r = 0.9982`, `-0.4493` / `21.9σ < 0`)
3. [ibm-marrakesh-156q-seismograph](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-156q-seismograph) — 156-qubit hardware forensics & live TLS telegraphing map (Exp #1)
4. [ibm-marrakesh-false-vacuum-decay](https://github.com/RidhwanHossainAfridi/ibm-marrakesh-false-vacuum-decay) — 86-qubit False Vacuum Decay & quark-style confinement snake (Exp #2)

## License

MIT — see [LICENSE](LICENSE).
