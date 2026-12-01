# 2D Quantum Butterfly Effect — Technical Report (`ibm_marrakesh`)

- **Job ID:** `dc7f2hinj2vs73doco1g`
- **Executed:** `2026-12-01T16:09:57Z` (`2026-12-01T22:09:57+06:00`)
- **Backend:** `ibm_marrakesh` (156-qubit Heron r2, Open Plan)
- **Active 2D Patch:** 73 qubits, 75 edges (3 full 2D heavy-hex loops), degree-3 epicenter `Q125`, König 3-edge-colored `[28, 28, 19]`
- **Combined Exclusions (18q):** `[4, 26, 29, 45, 53, 65, 74, 82, 83, 91, 94, 102, 111, 113, 119, 130, 133, 153]`
- **Live Patch Health (Exp #1):** Mean live $T_1 = 132.4\text{ µs}$, mean live readout error $= 2.28\%$
- **Batch & Complexity:** 18 circuits × 2,048 shots = 36,864 shots (2,691,072 individual measurements); **0 SWAPs**; `d = 5` compiles to `depth = 65`, `750 CZ`, `732 √X` (100% pulse-matched between Poke and Control)
- **QPU Charge Time:** 12 seconds (`0.195367` resource units)

## 1. Visual Summary

### 10-Panel 2D Quantum Butterfly Filmstrip & Lieb–Robinson Light Cone
![2D Butterfly Filmstrip](marrakesh_butterfly_2d_filmstrip.png)

### 4-Panel Quantitative Diagnostics & Full-Wafer 3-Color Map
![2D Butterfly Diagnostics](marrakesh_butterfly_2d_diagnostics.png)

## 2. Key Verified Findings

1. **Full 5-Ring 2D Butterfly Wavefront ($v_B = 1.0\text{ hop/step}$):**
   - Depolarizing-normalized OTOC $C_{\text{ring}}(d)$ tracks the expanding 2D front near unity all the way to Ring 5: `r1: +0.966 (d=1) → r2: +0.974 (d=2) → r3: +0.961 (d=3) → r4: +0.937 (d=4) → r5: +0.997 (d=5, raw ΔP = +0.388 across 10 qubits)`.
   - Interior chaotic wake (`r < d`) thermalizes around `C ≈ 0.34–0.59`, matching exact 13-qubit statevector values at `d = 1..3` within ~1–2%.
2. **Clifford Hollow Ripple vs. Exact GF(2) Automaton:**
   - Suite B (`α = 0`) cleanly snaps interior rings back to `0.000` at `d = 1..3` and matches exact GF(2) predictions (`Predicted-ON = +0.8301 → +0.4572` vs. `Predicted-OFF = -0.0011..+0.0015`), including the exact 2D back-interference revival on Ring 2 (`+0.364`) at `d = 4`.
3. **Strict Lieb–Robinson Causality & Zero Ghost-Bridge Leakage:**
   - Across all 542 outside-cone (`r > d`) qubit-depth measurements, `mean z = +0.025`, `std = 0.914`, `max |z| = 3.10σ` (pure Gaussian noise, zero superluminal leakage).
   - Experiment #1's confirmed Ramsey phase bridge `Q107 (r = 4) ↔ Q087 (r = 6)` showed zero leakage even when `Q107` peaked at `+0.510` (`chaos_d4`, `Q087: -1.17σ`) and `+0.567` (`cliff_d4`, `Q087: +0.15σ`).
4. **Clean Active `CZ`-Stress Floor:**
   - Combining Experiment #1 + Experiment #2 exclusions eliminated all `> 0.50` depolarizing-overshoot defects: at `d = 5` (750 `CZ`s), mean `p_ctrl = 0.328` and the highest single qubit on the 73-qubit patch was `Q048` at `0.465` (`r = 15`, outside the active shockwave zone).

## 3. Native-Gate Loschmidt Echo Architecture
![Pulse-Identical Loschmidt Echo Circuit](circuits/butterfly_2d_loschmidt_echo_circuit.png)

- **Raw Shot Archive:** [../data/marrakesh_butterfly_2d_raw.npz](../data/marrakesh_butterfly_2d_raw.npz)
- **Patch & Hardware Metadata:** [../data/marrakesh_butterfly_2d_meta.json](../data/marrakesh_butterfly_2d_meta.json)
- **Structured Audit JSON:** [marrakesh_butterfly_2d_summary.json](marrakesh_butterfly_2d_summary.json)
- **ASCII & OpenQASM 3:** [circuits/butterfly_2d_loschmidt_echo_circuit.txt](circuits/butterfly_2d_loschmidt_echo_circuit.txt), [circuits/butterfly_2d_loschmidt_4q_star.qasm](circuits/butterfly_2d_loschmidt_4q_star.qasm)
