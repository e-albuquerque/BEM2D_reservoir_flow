# Flow2DB / Extended DCC Modern — 2D Transient BEM Solver (Heat Diffusion & Porous Media Flow)

Extension of the modernized Fortran 90 **`DCC_MODERN`** 2D transient Boundary Element Method (BEM) solver (straight **constant boundary elements**, 1 midpoint node per element) incorporating the physical and numerical capabilities of **`FLOW2DB.FOR`** (*2D/3D Boundary Element Programming in Petroleum Engineering and Geomechanics*, Chapter 13 & Appendix C, pp. 325–346 and 554–579), while preserving 100% regression compatibility with the 3 original heat-diffusion benchmarks.

## Key Capabilities & Architecture

1. **Variable Time Grid (`TF(0:NINTER)`) with Automatic Fast Path**:
   - Replaces rigid constant $\Delta t$ with an explicit increasing time vector `TF(0:NINTER)` (`TF(0) = 0`, arbitrary $\Delta t_m = t_m - t_{m-1}$: uniform, geometric, logarithmic across multiple decades, or piecewise-refined).
   - **Automatic fast-path detection**: when all $\Delta t_m$ are uniform (within memory cap), precomputes lag-indexed influence matrices `G(:,:,lag)`, `H(:,:,lag)` once in parallel (`MATGH`) and reuses a single LAPACK LU factorization (`DGETRF` + `DGETRS`) when BCs keep static types.
   - **Variable-$\Delta t$ memory-efficient path ($O(N_E^2)$)**: avoids 4D tensors by assembling only current-step `G_CURR(NE, NE)`, `H_CURR(NE, NE)` when $\Delta t_M$ changes and accumulating past-step convolution history $m = 1 \dots M-1$ on-the-fly in parallel with OpenMP (`ACCUMULATE_HISTORY_RHS`).
   - Preserves analytic logarithmic singularity extraction $E_1(a) = E_{1s}(a) - \ln(a)$ on $I = J$ (with exact closed-form `EXPI(a) + sqrt(pi/a)*erf(sqrt(a))` fallback when $a_{\max} > 1$ for ultra-small logarithmic $\Delta t_M$), and extends `PTINT` / `EVAL_INTERNAL_POINT` (with Johnston & Elliott 2005 `sinh` transformation) to arbitrary `TF(0:NINTER)`.
2. **Dynamic Boundary Condition Type Switching (`KODE(NE, NINTER)`)**:
   - Every boundary element can switch dynamically between Dirichlet (`0` = potential/pressure prescribed) and Neumann (`1` = flux prescribed) at any time step (e.g., Dirichlet $\to$ adiabatic, or constant-rate drawdown $\to$ constant bottom-hole pressure).
   - Lazily rebuilds `C_MAT`/`B_MAT` and refactors `A_MAT` via LAPACK `DGETRF` **only** on steps where $\Delta t_M$ or `KODE(:, IT)` changes.
3. **Dual Physics Modes (`PHYS_MODE`) & Internal Line Sources/Sinks (`QLINE`)**:
   - **`PHYS_MODE = 0` (Potential / Heat Diffusion)**:
     $$\nabla^2 u + \sum_{s=1}^{N_{\text{src}}} S_s(t)\,\delta(\mathbf{x} - \mathbf{x}_s) = \frac{1}{K}\frac{\partial u}{\partial t}, \qquad q = \frac{\partial u}{\partial n}$$
   - **`PHYS_MODE = 1` (Slightly Compressible Reservoir / `FLOW2DB` in $\Delta\rho \leftrightarrow p$)**:
     $$\nabla^2(\Delta\rho) - \sum_{s=1}^{N_{\text{src}}} \frac{Q_{\text{line,mass}}^{(s)}(t)}{\text{AKVISC}\cdot h}\,\delta(\mathbf{x}-\mathbf{x}_s) = \frac{\phi\,\mu\,c}{C_1 k}\frac{\partial(\Delta\rho)}{\partial t}$$
     $$\rho(p) = \rho_s \exp\!\bigl[c(p - p_s)\bigr], \qquad p(\rho) = p_s + \frac{1}{c}\ln\!\left(\frac{\rho}{\rho_s}\right), \qquad \text{AKVISC} = \frac{C_1 k}{\mu c}, \qquad \eta = \frac{\text{AKVISC}}{\phi}$$
     Supports both `FLOW2DB.FOR` oilfield units ($C_1 = 2.6368 \times 10^{-4}$ for md, cP, psi, ft, h) and consistent SI units ($C_1 = 1.0$).
   - **Outward normal & sign convention**: $\mathbf{n} = (\Delta y, -\Delta x)/L$ points **outward from the domain $\Omega$** (CCW for finite domains; **clockwise** for exterior infinite-reservoir wellbores so $\mathbf{n}$ points radially toward the well center). Positive production mass flux leaving the reservoir ($Q_{\text{mass}} > 0$, `QFACE > 0`) maps to $q = \frac{\partial(\Delta\rho)}{\partial n} = -Q_{\text{mass}}/\text{AKVISC}$; positive line sink extraction ($Q_{\text{line,mass}} > 0$, `QLINE > 0`) maps to $S_s = -Q_{\text{line,mass}}/(\text{AKVISC}\cdot h)$.
   - **Accumulated line source/sink superposition** added to both boundary RHS and internal point evaluation (`PTINT`) for $\mathbf{x}_p \neq \mathbf{x}_s$:
     $$\Delta F_i^{(M)} = \sum_{s=1}^{N_{\text{src}}} \sum_{m=1}^{M} S_s^{(m)} \frac{E_1\!\left(a_{is}^{(M,m-1)}\right) - E_1\!\left(a_{is}^{(M,m)}\right)}{4\pi}, \qquad E_1\!\left(a_{is}^{(M,M)}\right) \equiv 0$$
4. **Modular Fortran 90 & Python + Gmsh + ParaView Workflow**:
   - Fortran modules: [`data_mod.f90`](data_mod.f90), [`solver_mod.f90`](solver_mod.f90), [`assembly_mod.f90`](assembly_mod.f90), [`io_mod.f90`](io_mod.f90), [`main.f90`](main.f90).
   - Python pipeline: [`input_data.py`](input_data.py), [`preproc.py`](preproc.py) (finite Gmsh `.geo` domains & exterior circular wellbore meshes + auxiliary polar triangulation), [`posproc.py`](posproc.py) (exact analytical validation, Horner plots, mass-balance / PSS checks, 2D contour maps, and ParaView `.vtk` export).

## Requirements

- **Fortran Compiler & Math Libraries** (Windows MSYS2 UCRT64 at `C:\msys64\ucrt64\bin`, or Linux):
  - `gfortran` (`-O2 -fopenmp -fdefault-real-8`) with `LAPACK` and `BLAS` (`-llapack -lblas`).
- **Python 3** packages:
  - `numpy`, `scipy`, `matplotlib`, `gmsh`, `meshio`.

## Building

On Windows (MSYS2 UCRT64):
```bat
mingw32-make
```
or:
```bat
build.bat
```
> Note: On Windows, `Makefile` captures the system `PYTHON` path *before* prepending `C:\msys64\ucrt64\bin` to `PATH` (ensuring MSYS2 UCRT64 DLLs are used by `gfortran` without masking the Python environment containing `numpy`/`gmsh`/`meshio`), and `build.bat` scopes its `PATH` update inside `setlocal`.

## Usage

Run any benchmark end-to-end (`--problem` accepts `1`, `2`, `3`, `4`, `5a`, `5b`, `6`):
```bash
python preproc.py --problem 4
./dcc_modern.exe
python posproc.py --problem 4
```
Additional CLI options in `preproc.py`:
- `--nonuniform`: use non-uniform variable time grid on Benchmarks 1, 2, or 3.
- `--ne <N>`: override wellbore element count on exterior problems (`4`, `5b`) for mesh refinement studies.
- `--no-src`: disable internal `QLINE` sources (reproducing the single-well `FLOW2DB.FOR` steps 2–5 on Problem 4).

Or via `Makefile`:
```bash
mingw32-make run PROB=6
```

## Input File Format (`dcc_modern.dat`)

```text
<JOB_TITLE (up to 80 chars)>
NE  NN  NINTER  NPI  NG  PHYS_MODE  NSRC
[If PHYS_MODE == 0:]  K_DIFF
[If PHYS_MODE == 1:]  PERM  PORO  THICK  COMP  VISC  DENS_S  P_S  P_INI  C1_UNIT
TF(1)  TF(2)  ...  TF(NINTER)                      ! Strictly increasing times (TF(0)=0 implicit)
1   XG(1)  YG(1)                                   ! NN geometric boundary nodes
...
1   CONEC(1,1)  CONEC(1,2)                         ! NE straight constant elements
...
KODE(1,1)  KODE(1,2)  ...  KODE(1,NINTER)          ! NE rows: 0=Dirichlet (u or p), 1=Neumann (q or Q_mass)
...
BCVAL(1,1) BCVAL(1,2) ...  BCVAL(1,NINTER)         ! NE rows: prescribed u/q (mode 0) or p/Q_mass (mode 1)
...
[If NSRC > 0, repeated NSRC times:]
  S   XSRC(S)  YSRC(S)
  QSRC(S,1)  QSRC(S,2)  ...  QSRC(S,NINTER)        ! S_s (mode 0) or Q_line,mass > 0 sink (mode 1)
[If NPI > 0:]
  1   XI(1)  YI(1)                                 ! NPI internal evaluation points
  ...
```

### Generated Output Files
- Always generated: `dcc_modern.out` (formatted report + diagnostics), `ubou.dat`, `pbou.dat`, `uint.dat`.
- Additionally generated in reservoir mode (`PHYS_MODE = 1`): `pres_bou.dat`, `qmass_bou.dat`, `qvol_bou.dat`, `pres_int.dat`.
- Post-processing outputs: `geometry.png`, `result_plot.png`, `temperature_map.png` (mode 0) or `pressure_map.png` (mode 1), and `resultado_dcc.vtk` (ParaView).

## Validation Suite & Benchmark Results (8 OpenMP Threads)

| Problem | Description & Mode | Discretization & Time Grid | Execution Path (`LU`) | Validation Metrics | Runtime |
| :--- | :--- | :--- | :--- | :--- | :---: |
| **1** (Uniform) | Rect `[-5,5]x[-4,4]`, $u=1$ (`PHYS_MODE=0`) | `NE=68`, `NPI=305`, `dt=1.0 s`, `NINTER=20` | Fast path (`1 LU`) | Global $L_2 = 1.9904\%$, Final $L_2 = \mathbf{0.0714\%}$ | `0.047 s` |
| **1** (Variable) | Same, non-uniform grid (`--nonuniform`) | `NE=68`, `NPI=305`, `dt=0.4..2.0 s`, `NINTER=16` | Variable $\Delta t$ (`4 LU`) | Global $L_2 = 1.9151\%$, Final $L_2 = \mathbf{0.0959\%}$ | `0.235 s` |
| **2** (Uniform) | Plate `[0,6]^2`, 1D mixed BCs (`PHYS_MODE=0`) | `NE=56`, `NPI=202`, `dt=0.5 s`, `NINTER=40` | Fast path (`1 LU`) | Global $L_2 = 0.9267\%$, Final $L_2 = \mathbf{0.0745\%}$ | `0.053 s` |
| **2** (Variable) | Same, non-uniform grid (`--nonuniform`) | `NE=56`, `NPI=202`, `dt=0.067..0.83 s`, `NINTER=30` | Variable $\Delta t$ (`10 LU`) | Global $L_2 = 0.9985\%$, Final $L_2 = \mathbf{0.0756\%}$ | `0.527 s` |
| **3** (Uniform) | Disk $R=1$, thermal shock $50\to 100$ (`PHYS_MODE=0`) | `NE=48`, `NPI=193`, `dt=0.025 s`, `NINTER=40` | Fast path (`1 LU`) | Global $L_2 = 1.0296\%$, Final $L_2 = \mathbf{0.0942\%}$ | `0.043 s` |
| **3** (Variable) | Same, shock-refined non-uniform grid (`--nonuniform`) | `NE=48`, `NPI=193`, `dt=0.008..0.05 s`, `NINTER=29` | Variable $\Delta t$ (`14 LU`) | Global $L_2 = 0.8365\%$, Final $L_2 = \mathbf{0.0862\%}$ | `0.392 s` |
| **4** (`FLOW2DB`) | Infinite well $r_w=0.2539$ ft + `QLINE(30,0)` (`PHYS_MODE=1`) | `NE=64`, `NPI=451`, `t=[12,24,120,240,2400] h` | Variable $\Delta t$ (`4 LU`) | $t=12\text{ h}$: **2524.7–2544.5 psi** (book: 2525–2544); Internal $L_2 = \mathbf{0.0107\%}$ vs Theis | `0.034 s` |
| **5a** (Dynamic CC) | Plate `[0,6]^2`, `KODE 0->1` at $t_s=4$ s (`PHYS_MODE=0`) | `NE=56`, `NPI=202`, `dt=0.04..0.5 s`, `NINTER=51` | Variable $\Delta t$ (`16 LU`) | Final $L_2 = \mathbf{0.8803\%}$, Mean conservation drift $\mathbf{0.879\%}$ ($A_0=109.39$) | `1.608 s` |
| **5b** (Well Test) | Drawdown + Buildup over 5 log decades (`PHYS_MODE=1`) | `NE=64`, `NPI=242`, `t=1e-2..1e3 h`, `NINTER=50` | Variable $\Delta t$ (`50 LU`) | BHP $L_2 = \mathbf{0.0042\%}$ ($\max\Delta p=0.43$ psi), Internal $L_2 = \mathbf{0.0033\%}$ vs Theis/Horner | `1.732 s` |
| **6** (Closed PSS) | Closed `[0,500]^2` ft$^2$ + `QLINE(190,250)` (`PHYS_MODE=1`) | `NE=64`, `NPI=351`, `dt=0.25 h`, `NINTER=80` | Fast path (`1 LU`) | Images $L_2 = \mathbf{0.0915\%}$, PSS $d\bar{p}/dt = -30.84$ vs $-30.57$ psi/h ($\mathbf{0.87\%}$ err) | `0.188 s` |

### Problem 4 Mesh Refinement Study & `FLOW2DB.FOR` Chapter 13 Comparison

| `NE` | $t=12$ h BEM (psi) | $t=24$ h BEM (psi) | $t=2400$ h BEM (psi) | Final Internal $L_2$ vs Theis | Runtime |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `16` | `2528.90 – 2548.38` | `3770.87` | `3659.17` | `0.1503%` | `0.011 s` |
| `32` | `2525.51 – 2545.26` | `3767.43` | `3654.22` | `0.0376%` | `0.019 s` |
| `64` | `2524.66 – 2544.49` | `3766.58` | `3652.99` | `0.0094%` | `0.034 s` |
| `128` | `2524.45 – 2544.30` | `3766.37` | `3652.69` | `0.0024%` | `0.070 s` |
| **Theis (with hist.)** | `2529.37 / 2539.30`* | `3766.29` | `3652.58` | — | — |
| **Book `FLOW2DB.FOR`** | `2525 – 2544` | `3967`** | `3654`** | — | — |

*\*At $t = 12\text{ h}$, the wellbore acts as a Neumann cylindrical cavity in the pressure gradient of the neighbor sink at $(30, 0)$, producing the classic $2\times$ dipole pressure variation (`2525–2544 psi`), captured identically by both quadratic `FLOW2DB.FOR` and our constant-element BEM.*  
*\*\*Technical note on `FLOW2DB.FOR` (Appendix C, subroutine `LOAD2D`): when `NQLINE = 0` is entered on steps 2–5, `IF(NQLINE.LE.0) GO TO 200` skips the historical convolution loop `DO JTIME = 1, ITIMEM1` of the step-1 sink, producing single-well pressures (`3967, 3858, 3811, 3654 psi`). Our solver retains the exact physical convolution memory of the step-1 pulse (matching analytical Theis superposition: `3766.58, 3827.51, 3796.12, 3652.99 psi`), and when run in single-well mode (`--no-src`, `NE=64`) reproduces all four published late-time book values (`3967.35, 3858.10, 3811.02, 3654.45 psi`, within `0.012%`).*

### Additional Verification Checks
- **Dynamic `KODE: 1 -> 0` (Neumann $\to$ Dirichlet)**: Constant-rate drawdown switching to constant bottom-hole pressure $p_{wf} = 4000\text{ psi}$ at $t = 10\text{ h}$ reproduces exact Dirichlet enforcement (`4000.00 psi`) and smooth post-switch rate decline (`7.628 -> 6.480 ft^3/h/ft^2`).
- **SI Unit Consistency (`C1 = 1.0`)**: Problem 4 converted to SI units (`m, s, Pa, m^2, Pa·s, kg/m^3`) with `C1_UNIT = 1.0` reproduces oilfield-unit pressures (`C1_UNIT = 2.6368e-4`) to `0.01 psi` (`2524.65–2544.48`, `3766.57`, `3652.99 psi`).
