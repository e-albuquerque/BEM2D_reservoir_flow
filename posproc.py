"""Pos-processamento, validacao analitica e visualizacao do solver BEM 2D
Transiente estendido (DCC Moderno + extensoes FLOW2DB).

Le os arquivos gerados por dcc_modern.exe:
  - Modo 0 (Calor/Potencial): ubou.dat, pbou.dat, uint.dat
  - Modo 1 (Reservatorio):    + pres_bou.dat, qmass_bou.dat, qvol_bou.dat, pres_int.dat

Valida os 6 benchmarks obrigatorios (1, 2, 3, 4, 5a, 5b, 6), imprime erros L2,
balanco de massa / taxa PSS / comparacoes com Tabela 3.1 e FLOW2DB.FOR Cap. 13,
gera graficos (result_plot.png, temperature_map.png ou pressure_map.png) e
exporta campos transientes para ParaView (resultado_dcc.vtk).
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import meshio
import numpy as np
from scipy.special import exp1

from input_data import get_problem_config, normalize_problem_id


# ---------------------------------------------------------------------------
# Funcoes especiais (Bessel J0, J1 e zeros de J0)
# ---------------------------------------------------------------------------

def _bessel_j0_j1(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calcula J0(x) e J1(x) com precisao de maquina via quadratura periodica."""
    x_arr = np.asarray(x, dtype=float)
    theta = np.linspace(0.0, 2.0 * np.pi, 1024, endpoint=False)
    arg = x_arr[..., None] * np.cos(theta)
    j0 = np.mean(np.cos(arg), axis=-1)
    j1 = np.mean(np.sin(arg) * np.cos(theta), axis=-1)
    return j0, j1


def _j0_zeros(n_roots: int = 60) -> np.ndarray:
    """Encontra os primeiros n_roots zeros positivos de J0(alpha) = 0 via Newton."""
    idx = np.arange(1, n_roots + 1, dtype=float)
    beta = (idx - 0.25) * np.pi
    alpha = beta + 1.0 / (8.0 * beta) - 31.0 / (384.0 * beta**3)
    for _ in range(7):
        j0_val, j1_val = _bessel_j0_j1(alpha)
        alpha = alpha + j0_val / j1_val
    return alpha


# ---------------------------------------------------------------------------
# Solucoes analiticas exatas — Problemas 1, 2, 3, 4, 5a, 5b, 6
# ---------------------------------------------------------------------------

def analytical_rect_10x8(
    x: np.ndarray, y: np.ndarray, t: float, k_diff: float = 1.0, u0: float = 1.0
) -> np.ndarray:
    """Solucao analitica 2D por serie de Fourier no retangulo [-5,5]x[-4,4]."""
    if t <= 0.0:
        return np.zeros_like(x, dtype=float)
    a, b = 5.0, 4.0
    modes = np.arange(0, 60, dtype=float)
    odd = 2.0 * modes + 1.0
    sign = (-1.0) ** modes

    kx = odd * np.pi / (2.0 * a)
    ky = odd * np.pi / (2.0 * b)

    wx = (sign / odd)[:, None] * np.cos(kx[:, None] * x[None, :])
    wy = (sign / odd)[:, None] * np.cos(ky[:, None] * y[None, :])
    ex = np.exp(-k_diff * (kx**2) * t)[:, None]
    ey = np.exp(-k_diff * (ky**2) * t)[:, None]

    sx = np.sum(wx * ex, axis=0)
    sy = np.sum(wy * ey, axis=0)
    return u0 * (1.0 - (16.0 / (np.pi**2)) * sx * sy)


def analytical_placa_6x6(
    x: np.ndarray, _y: np.ndarray, t: float, k_diff: float = 1.0, u0: float = 300.0
) -> np.ndarray:
    """Solucao analitica 1D por serie de Fourier na placa [0,6]x[0,6] (Tese Eq. A2.19)."""
    if t <= 0.0:
        return np.zeros_like(x, dtype=float)
    length = 6.0
    n = np.arange(1, 151, dtype=float)[:, None]
    x_row = np.asarray(x, dtype=float)[None, :]
    series = np.sum(
        (1.0 / n)
        * np.sin(n * np.pi * x_row / length)
        * np.exp(-k_diff * (n * np.pi / length) ** 2 * t),
        axis=0,
    )
    return u0 * (1.0 - np.asarray(x, dtype=float) / length) - (2.0 * u0 / np.pi) * series


_DISK_ALPHAS = None
_DISK_J1 = None


def _analytical_disk_step(
    r: np.ndarray, tau: float, k_diff: float, u_step: float, radius: float = 1.0
) -> np.ndarray:
    """Resposta a degrau unitario de temperatura no contorno de um disco de raio R."""
    global _DISK_ALPHAS, _DISK_J1
    if tau <= 0.0:
        return np.zeros_like(r, dtype=float)
    if _DISK_ALPHAS is None:
        _DISK_ALPHAS = _j0_zeros(60)
        _, _DISK_J1 = _bessel_j0_j1(_DISK_ALPHAS)

    alphas = _DISK_ALPHAS
    j1_vals = _DISK_J1
    r_arr = np.clip(np.asarray(r, dtype=float), 0.0, radius)

    arg = alphas[:, None] * (r_arr[None, :] / radius)
    j0_vals, _ = _bessel_j0_j1(arg)
    decay = np.exp(-k_diff * (alphas**2) * tau / (radius**2))[:, None]
    coeff = (1.0 / (alphas * j1_vals))[:, None]
    return u_step * (1.0 - 2.0 * np.sum(coeff * j0_vals * decay, axis=0))


def analytical_disco_r1(
    x: np.ndarray, y: np.ndarray, t: float, k_diff: float = 1.0
) -> np.ndarray:
    """Solucao analitica por superposicao de Duhamel no disco R=1 (Tese Sec. 3.4)."""
    r = np.hypot(x, y)
    u = _analytical_disk_step(r, t, k_diff, 50.0, radius=1.0)
    if t > 0.5 + 1.0e-12:
        u = u + _analytical_disk_step(r, t - 0.5, k_diff, 50.0, radius=1.0)
    return u


def analytical_placa_switch_5a(
    x: np.ndarray,
    y: np.ndarray,
    t: float,
    k_diff: float = 1.0,
    u0: float = 300.0,
    t_switch: float = 4.0,
) -> np.ndarray:
    """Solucao analitica exata para a placa [0,6] com troca dinamica de CC (KODE 0->1):
    - 0 < t <= t_switch: Dirichlet u(0,t)=300, u(6,t)=0
    - t > t_switch: todas as faces adiabaticas (du/dn = 0), conservando a media A0.
    """
    if t <= t_switch + 1.0e-12:
        return analytical_placa_6x6(x, y, t, k_diff=k_diff, u0=u0)

    length = 6.0
    dt_post = t - t_switch
    x_arr = np.asarray(x, dtype=float)

    n_odd = np.arange(1, 201, 2, dtype=float)
    a0 = 0.5 * u0 - (4.0 * u0 / (np.pi**2)) * np.sum(
        np.exp(-k_diff * (n_odd * np.pi / length) ** 2 * t_switch) / (n_odd**2)
    )

    m_arr = np.arange(1, 161, dtype=float)
    n_all = np.arange(1, 261, dtype=float)
    exp_n = np.exp(-k_diff * (n_all * np.pi / length) ** 2 * t_switch)

    am = np.zeros_like(m_arr)
    for idx, m in enumerate(m_arr):
        term1 = 2.0 * (1.0 - (-1.0) ** m) / ((m**2) * (np.pi**2))
        mask = ((n_all.astype(int) + int(m)) % 2) == 1
        term2 = (8.0 / (np.pi**2)) * np.sum(exp_n[mask] / (n_all[mask] ** 2 - m**2))
        am[idx] = u0 * (term1 - term2)

    decay = np.exp(-k_diff * (m_arr * np.pi / length) ** 2 * dt_post)[:, None]
    cos_mx = np.cos(m_arr[:, None] * np.pi * x_arr[None, :] / length)
    return a0 + np.sum(am[:, None] * cos_mx * decay, axis=0)


def exact_mean_5a(k_diff: float = 1.0, u0: float = 300.0, t_switch: float = 4.0) -> float:
    """Media espacial exata A0 conservada para todo t >= t_switch no Problema 5a."""
    length = 6.0
    n_odd = np.arange(1, 201, 2, dtype=float)
    return float(
        0.5 * u0
        - (4.0 * u0 / (np.pi**2))
        * np.sum(np.exp(-k_diff * (n_odd * np.pi / length) ** 2 * t_switch) / (n_odd**2))
    )


def dden_to_pressure(dden: np.ndarray, res: dict) -> np.ndarray:
    """Converte variacao de densidade drho = rho - rho_ini em pressao p."""
    den_tot = np.maximum(dden + res["den_ini"], 1.0e-30)
    return res["p_s"] + np.log(den_tot / res["dens_s"]) / res["comp"]


def analytical_theis_p4(
    x: np.ndarray,
    y: np.ndarray,
    t: float,
    res: dict,
    rw: float,
    qface_mass: float,
    qline_mass: float,
    x_src: float = 30.0,
    y_src: float = 0.0,
    t_src_off: float = 12.0,
    include_src_history: bool = True,
) -> np.ndarray:
    """Superposicao analitica de Theis (E1) em densidade -> pressao para o Problema 4."""
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    eta = res["eta"]
    akvisc = res["akvisc"]
    thick = res["thick"]

    r1 = np.maximum(np.hypot(x_arr, y_arr), rw)
    q_well_per_ft = qface_mass * 2.0 * np.pi * rw
    dden = -(q_well_per_ft / (4.0 * np.pi * akvisc)) * exp1((r1**2) / (4.0 * eta * t))

    if abs(qline_mass) > 0.0:
        r2 = np.hypot(x_arr - x_src, y_arr - y_src)
        safe = r2 > 1.0e-8
        r2_s = np.where(safe, r2, 1.0)
        q_src_per_ft = qline_mass / thick
        if t <= t_src_off + 1.0e-12:
            e1_term = exp1((r2_s**2) / (4.0 * eta * t))
        elif include_src_history:
            e1_term = exp1((r2_s**2) / (4.0 * eta * t)) - exp1(
                (r2_s**2) / (4.0 * eta * (t - t_src_off))
            )
        else:
            e1_term = np.zeros_like(r2_s)
        dden = dden - np.where(safe, (q_src_per_ft / (4.0 * np.pi * akvisc)) * e1_term, 0.0)

    return dden_to_pressure(dden, res)


def analytical_theis_p5b(
    x: np.ndarray,
    y: np.ndarray,
    t: float,
    res: dict,
    rw: float,
    qface_mass: float,
    t_prod: float = 100.0,
) -> np.ndarray:
    """Superposicao analitica de Theis para Drawdown (0<t<=t_p) + Buildup (t>t_p)."""
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    eta = res["eta"]
    akvisc = res["akvisc"]

    r = np.maximum(np.hypot(x_arr, y_arr), rw)
    q_well_per_ft = qface_mass * 2.0 * np.pi * rw
    e1_val = exp1((r**2) / (4.0 * eta * t))
    if t > t_prod + 1.0e-12:
        e1_val = e1_val - exp1((r**2) / (4.0 * eta * (t - t_prod)))

    dden = -(q_well_per_ft / (4.0 * np.pi * akvisc)) * e1_val
    return dden_to_pressure(dden, res)


def analytical_closed_rect_p6(
    x: np.ndarray,
    y: np.ndarray,
    t: float,
    res: dict,
    lx: float,
    ly: float,
    xs: float,
    ys: float,
    q_line_mass: float,
    n_img: int = 16,
) -> tuple[np.ndarray, np.ndarray]:
    """Solucao analitica exata por Metodo das Imagens (contorno Neumann q=0)
    no reservatorio fechado [0, Lx]x[0, Ly] com sumidouro em (xs, ys).
    Retorna (pressao, dden).
    """
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    eta = res["eta"]
    akvisc = res["akvisc"]
    thick = res["thick"]
    coef = q_line_mass / (4.0 * np.pi * akvisc * thick)
    inv_4et = 1.0 / (4.0 * eta * t)

    dden = np.zeros_like(x_arr, dtype=float)
    for m in range(-n_img, n_img + 1):
        for sx in (-1.0, 1.0):
            xi_img = 2.0 * m * lx + sx * xs
            dx2 = (x_arr - xi_img) ** 2
            for n in range(-n_img, n_img + 1):
                for sy in (-1.0, 1.0):
                    yi_img = 2.0 * n * ly + sy * ys
                    r2 = dx2 + (y_arr - yi_img) ** 2
                    a = r2 * inv_4et
                    mask = (r2 > 1.0e-10) & (a < 100.0)
                    if np.any(mask):
                        dden[mask] -= coef * exp1(a[mask])

    return dden_to_pressure(dden, res), dden


# Dados publicados de referencia
THESIS_TABLE_3_1 = {
    "t": np.array([2, 4, 6, 8, 10, 12, 14, 16, 18, 20], dtype=float),
    "anal": np.array([0.114, 0.420, 0.646, 0.786, 0.871, 0.922, 0.953, 0.972, 0.983, 0.990]),
    "dcc_28": np.array([0.092, 0.388, 0.621, 0.769, 0.859, 0.915, 0.948, 0.968, 0.981, 0.988]),
}

# Resultados publicados do FLOW2DB.FOR no Cap. 13 (pp. 339-346)
FLOW2DB_BOOK_P4 = {
    "times": np.array([12.0, 24.0, 120.0, 240.0, 2400.0], dtype=float),
    "p_min": np.array([2525.0, 3967.0, 3858.0, 3811.0, 3654.0], dtype=float),
    "p_max": np.array([2544.0, 3967.0, 3858.0, 3811.0, 3654.0], dtype=float),
    # Perfil azimutal publicado em t = 12 h (30 nos quadraticos em torno do poco, p. 339)
    "t12_nodes_p": np.array([
        2533, 2531, 2530, 2528, 2526, 2525, 2525, 2525, 2525, 2525,
        2526, 2528, 2530, 2531, 2533, 2536, 2538, 2539, 2541, 2543,
        2544, 2544, 2544, 2544, 2544, 2543, 2541, 2539, 2538, 2536,
    ], dtype=float),
}


# ---------------------------------------------------------------------------
# Leitura de entrada, saidas do solver e reconstrucao de campos nos nos
# ---------------------------------------------------------------------------

def read_solver_input(dat_path: Path) -> dict:
    """Le cabecalho, parametros fisicos, grade temporal TF, malha, KODE e fontes."""
    raw_lines = dat_path.read_text(encoding="utf-8").splitlines()
    title = raw_lines[0].strip()
    tokens = " ".join(raw_lines[1:]).split()
    pos = 0

    def take_int() -> int:
        nonlocal pos
        val = int(tokens[pos])
        pos += 1
        return val

    def take_float() -> float:
        nonlocal pos
        val = float(tokens[pos])
        pos += 1
        return val

    ne = take_int()
    nn = take_int()
    ninter = take_int()
    npi = take_int()
    ng = take_int()
    phys_mode = take_int()
    nsrc = take_int()

    res = None
    if phys_mode == 0:
        k_diff = take_float()
    else:
        perm = take_float()
        poro = take_float()
        thick = take_float()
        comp = take_float()
        visc = take_float()
        dens_s = take_float()
        p_s = take_float()
        p_ini = take_float()
        c1_unit = take_float()
        akvisc = c1_unit * perm / (visc * comp)
        k_diff = akvisc / poro
        den_ini = dens_s * np.exp(comp * (p_ini - p_s))
        res = {
            "perm": perm,
            "poro": poro,
            "thick": thick,
            "comp": comp,
            "visc": visc,
            "dens_s": dens_s,
            "p_s": p_s,
            "p_ini": p_ini,
            "c1_unit": c1_unit,
            "akvisc": akvisc,
            "eta": k_diff,
            "den_ini": den_ini,
        }

    times = np.array([take_float() for _ in range(ninter)], dtype=float)

    b_coords = np.zeros((nn, 2), dtype=float)
    for _ in range(nn):
        kn = take_int() - 1
        b_coords[kn, 0] = take_float()
        b_coords[kn, 1] = take_float()

    conec = np.zeros((ne, 2), dtype=int)
    for _ in range(ne):
        ke = take_int() - 1
        conec[ke, 0] = take_int()
        conec[ke, 1] = take_int()

    kode = np.zeros((ne, ninter), dtype=int)
    for i in range(ne):
        for k in range(ninter):
            kode[i, k] = take_int()

    bcvals = np.zeros((ne, ninter), dtype=float)
    for i in range(ne):
        for k in range(ninter):
            bcvals[i, k] = take_float()

    src_coords = np.zeros((nsrc, 2), dtype=float)
    qsrc = np.zeros((nsrc, ninter), dtype=float)
    for _ in range(nsrc):
        ks = take_int() - 1
        src_coords[ks, 0] = take_float()
        src_coords[ks, 1] = take_float()
        for k in range(ninter):
            qsrc[ks, k] = take_float()

    int_coords = np.zeros((npi, 2), dtype=float)
    for _ in range(npi):
        kn = take_int() - 1
        int_coords[kn, 0] = take_float()
        int_coords[kn, 1] = take_float()

    return {
        "title": title,
        "ne": ne,
        "nn": nn,
        "ninter": ninter,
        "npi": npi,
        "ng": ng,
        "phys_mode": phys_mode,
        "nsrc": nsrc,
        "k_diff": k_diff,
        "reservoir": res,
        "times": times,
        "boundary_coords": b_coords,
        "conec": conec,
        "kode": kode,
        "bcvals": bcvals,
        "src_coords": src_coords,
        "qsrc": qsrc,
        "internal_coords": int_coords,
    }


def detect_problem_id(cli_problem: str | None, job_title: str) -> str:
    """Determina o problema via argumento CLI ou marcador [P#] no titulo."""
    if cli_problem is not None:
        return normalize_problem_id(cli_problem)
    match = re.search(r"\[P([0-9]+[a-zA-Z]?)\]", job_title)
    if match:
        return normalize_problem_id(match.group(1))
    return get_problem_config()["problem_id"]


def read_fortran_metadata(out_path: Path) -> dict[str, str]:
    """Extrai diagnosticos de execucao de dcc_modern.out."""
    meta = {}
    if not out_path.exists():
        return meta
    text = out_path.read_text(encoding="utf-8", errors="ignore")
    patterns = {
        "threads": r"(?:OpenMP Threads|Threads OpenMP)\s*:\s*(\d+)",
        "elapsed": r"(?:Wall Elapsed Time|Tempo total \(wall-clock\))\s*:\s*([\d.E+-]+)\s*s",
        "strategy": r"Time-Marching Strategy\s*:\s*(.+)",
        "lu_factors": r"LU Factorizations \(DGETRF\)\s*:\s*(\d+)",
    }
    for key, pat in patterns.items():
        m = re.search(pat, text)
        if m:
            meta[key] = m.group(1).strip()
    return meta


def load_table_2d(path: Path) -> np.ndarray:
    """Le arquivo tabular (X Y val_1 ... val_NINTER) garantindo shape 2D."""
    arr = np.loadtxt(path, dtype=float)
    if arr.ndim == 1:
        arr = arr[None, :]
    return arr


def reconstruct_nodal_field_gmsh(
    mesh: meshio.Mesh,
    bou_vals: np.ndarray,
    kode: np.ndarray,
    int_coords: np.ndarray,
    int_vals: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Projeta valores de elementos de contorno e nos internos nos vertices Gmsh."""
    points = mesh.points[:, :2].copy()
    line_blocks = [cb.data.astype(int) for cb in mesh.cells if cb.type == "line"]
    tri_blocks = [cb.data.astype(int) for cb in mesh.cells if cb.type == "triangle"]
    lines = np.vstack(line_blocks)
    triangles = np.vstack(tri_blocks)

    boundary_orig_ids = np.unique(lines.ravel())
    boundary_set = set(int(i) for i in boundary_orig_ids)
    domain_orig_ids = np.unique(triangles.ravel())
    internal_orig_ids = np.array(
        [int(idx) for idx in domain_orig_ids if int(idx) not in boundary_set],
        dtype=int,
    )

    if len(internal_orig_ids) != len(int_coords):
        raise RuntimeError(
            f"Numero de nos internos diverge: malha={len(internal_orig_ids)} vs tabela={len(int_coords)}"
        )

    n_pts = len(points)
    ninter = bou_vals.shape[1]
    field_nodes = np.zeros((n_pts, ninter), dtype=float)

    for k_step in range(ninter):
        d_accum = np.zeros(n_pts, dtype=float)
        d_counts = np.zeros(n_pts, dtype=float)
        b_accum = np.zeros(n_pts, dtype=float)
        b_counts = np.zeros(n_pts, dtype=float)

        for e_idx, (n1, n2) in enumerate(lines):
            if kode[e_idx, k_step] == 0:
                d_accum[n1] += bou_vals[e_idx, k_step]
                d_accum[n2] += bou_vals[e_idx, k_step]
                d_counts[n1] += 1.0
                d_counts[n2] += 1.0
            b_accum[n1] += bou_vals[e_idx, k_step]
            b_accum[n2] += bou_vals[e_idx, k_step]
            b_counts[n1] += 1.0
            b_counts[n2] += 1.0

        mask_d = d_counts > 0
        mask_n = (b_counts > 0) & (~mask_d)
        field_nodes[mask_d, k_step] = d_accum[mask_d] / d_counts[mask_d]
        field_nodes[mask_n, k_step] = b_accum[mask_n] / b_counts[mask_n]
        field_nodes[internal_orig_ids, k_step] = int_vals[:, k_step]

    return points, triangles, field_nodes


def reconstruct_nodal_field_exterior(
    npz_path: Path,
    bou_vals: np.ndarray,
    int_vals: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Projeta valores de contorno do poco e pontos internos na malha exterior auxiliar."""
    data = np.load(npz_path)
    points = data["points"]
    triangles = data["triangles"]
    conec = data["conec"]
    nn_b = len(data["boundary_coords"])
    ninter = bou_vals.shape[1]

    field_nodes = np.zeros((len(points), ninter), dtype=float)
    b_accum = np.zeros((nn_b, ninter), dtype=float)
    b_counts = np.zeros(nn_b, dtype=float)
    for e_idx, (n1, n2) in enumerate(conec):
        b_accum[n1 - 1] += bou_vals[e_idx]
        b_accum[n2 - 1] += bou_vals[e_idx]
        b_counts[n1 - 1] += 1.0
        b_counts[n2 - 1] += 1.0

    field_nodes[:nn_b] = b_accum / b_counts[:, None]
    if len(int_vals) > 0:
        field_nodes[nn_b:] = int_vals

    return points, triangles, field_nodes


def triangle_area_weighted_mean(
    points: np.ndarray, triangles: np.ndarray, nodal_values: np.ndarray
) -> np.ndarray:
    """Calcula a media espacial ponderada pela area dos triangulos para cada passo de tempo."""
    p0 = points[triangles[:, 0]]
    p1 = points[triangles[:, 1]]
    p2 = points[triangles[:, 2]]
    areas = 0.5 * np.abs(
        (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1])
        - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])
    )
    total_area = float(np.sum(areas))
    tri_avg = (
        nodal_values[triangles[:, 0]]
        + nodal_values[triangles[:, 1]]
        + nodal_values[triangles[:, 2]]
    ) / 3.0
    return np.sum(areas[:, None] * tri_avg, axis=0) / total_area


def find_nearest_point(xi: np.ndarray, yi: np.ndarray, target: tuple[float, float]) -> int:
    """Encontra o indice do ponto mais proximo de target=(xt, yt)."""
    return int(np.argmin(np.hypot(xi - target[0], yi - target[1])))


# ---------------------------------------------------------------------------
# Graficos de validacao e mapas 2D
# ---------------------------------------------------------------------------

def plot_validation_heat(
    out_png: Path,
    problem_id: str,
    cfg: dict,
    times: np.ndarray,
    xi: np.ndarray,
    yi: np.ndarray,
    uint_vals: np.ndarray,
    points: np.ndarray,
    triangles: np.ndarray,
    u_nodes: np.ndarray,
    k_diff: float,
    anal_fn,
) -> None:
    """Gera result_plot.png para problemas termicos (1, 2, 3, 5a)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.5))
    colors = ["#1f77b4", "#d62728", "#2ca02c"]
    markers = ["o", "s", "^"]

    t_dense = np.linspace(0.0, times[-1], 300)
    for idx, pt in enumerate(cfg["monitor_points"]):
        p_idx = find_nearest_point(xi, yi, pt)
        px, py = xi[p_idx], yi[p_idx]
        c = colors[idx % len(colors)]
        m = markers[idx % len(markers)]

        u_exact_dense = np.array(
            [anal_fn(np.array([px]), np.array([py]), float(t), k_diff)[0] for t in t_dense]
        )
        label_base = f"({px:.2g}, {py:.2g})"
        ax1.plot(t_dense, u_exact_dense, color=c, linewidth=1.8, label=f"Analitico {label_base}")
        step_skip = 1 if len(times) <= 30 else 2
        ax1.plot(
            times[::step_skip],
            uint_vals[p_idx, ::step_skip],
            linestyle="none",
            marker=m,
            markersize=5.0,
            color=c,
            markerfacecolor="white",
            markeredgewidth=1.3,
            label=f"BEM {label_base}",
        )

    if problem_id == "1":
        ax1.plot(
            THESIS_TABLE_3_1["t"],
            THESIS_TABLE_3_1["dcc_28"],
            linestyle="none",
            marker="x",
            markersize=6.5,
            color="#444444",
            markeredgewidth=1.5,
            label="DCC Tese (28 elem., Tabela 3.1)",
        )
    elif problem_id == "5a":
        t_sw = float(cfg["t_switch"])
        mean_bem = triangle_area_weighted_mean(points, triangles, u_nodes)
        a0_ex = exact_mean_5a(k_diff=k_diff, u0=300.0, t_switch=t_sw)
        ax1.axvline(t_sw, color="#555555", linestyle="--", linewidth=1.3, label=f"Troca CC ($t_s={t_sw:.0f}$ s)")
        ax1.axhline(a0_ex, color="#9467bd", linestyle=":", linewidth=1.5, label=f"Media exata $A_0={a0_ex:.2f}$")
        ax1.plot(times, mean_bem, "--", color="#9467bd", linewidth=1.4, alpha=0.85, label="Media espacial BEM")

    ax1.set_xlabel("Tempo $t$ (s)")
    ax1.set_ylabel("Temperatura $u(x, y, t)$")
    ax1.set_title("Historico Temporal nos Pontos de Validacao")
    ax1.grid(True, linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=7.8, framealpha=0.92)

    ninter = len(times)
    if problem_id == "1":
        snap_indices = sorted({1, max(2, ninter // 4), max(3, (3 * ninter) // 5), ninter - 1})
        triang = mtri.Triangulation(points[:, 0], points[:, 1], triangles)
        x_line = np.linspace(-5.0, 5.0, 120)
        y_line = np.zeros_like(x_line)
        x_samp = np.linspace(-4.7, 4.7, 17)
        y_samp = np.zeros_like(x_samp)
        for s_i, k_step in enumerate(snap_indices):
            c = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"][s_i % 4]
            t_val = float(times[k_step])
            u_ex = anal_fn(x_line, y_line, t_val, k_diff)
            interp = mtri.LinearTriInterpolator(triang, u_nodes[:, k_step])
            u_bem = np.asarray(interp(x_samp, y_samp), dtype=float)
            ax2.plot(x_line, u_ex, color=c, linewidth=1.8, label=f"$t={t_val:.3g}$ s (Analitico)")
            ax2.plot(x_samp, u_bem, "o", color=c, markersize=4.5, markerfacecolor="white", markeredgewidth=1.3)
        ax2.set_xlabel("Coordenada $x$ em $y = 0$")
        ax2.set_ylabel("Temperatura $u(x, 0, t)$")
        ax2.set_title("Perfil Espacial ao Longo de $y = 0$ (simbolos: BEM)")

    elif problem_id in ("2", "5a"):
        if problem_id == "2":
            snap_indices = sorted({max(1, ninter // 12), max(2, ninter // 4), ninter // 2, ninter - 1})
        else:
            targets_t = [1.2, 4.0, 5.65, 10.5, 20.0]
            snap_indices = sorted({int(np.argmin(np.abs(times - tt))) for tt in targets_t})
        x_line = np.linspace(0.0, 6.0, 150)
        y_line = np.zeros_like(x_line)
        mask_mid = np.abs(yi - 3.0) < 0.7
        palette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#d62728"]
        for s_i, k_step in enumerate(snap_indices):
            c = palette[s_i % len(palette)]
            t_val = float(times[k_step])
            u_ex = anal_fn(x_line, y_line, t_val, k_diff)
            ax2.plot(x_line, u_ex, color=c, linewidth=1.8, label=f"$t={t_val:.3g}$ s")
            ax2.plot(
                xi[mask_mid],
                uint_vals[mask_mid, k_step],
                "o",
                color=c,
                markersize=4.2,
                markerfacecolor="white",
                markeredgewidth=1.2,
            )
        ax2.set_xlabel("Coordenada $x$")
        ax2.set_ylabel("Temperatura $u(x, t)$")
        ax2.set_title("Perfil 1D ao Longo de $x$ (simbolos: BEM)")

    else:
        snap_indices = sorted({
            max(1, ninter // 10),
            max(2, (3 * ninter) // 10),
            ninter // 2,
            (7 * ninter) // 10,
            ninter - 1,
        })
        r_vals = np.hypot(xi, yi)
        r_grid = np.linspace(0.0, 1.0, 150)
        palette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#d62728"]
        for s_i, k_step in enumerate(snap_indices):
            c = palette[s_i % len(palette)]
            t_val = float(times[k_step])
            u_ex = anal_fn(r_grid, np.zeros_like(r_grid), t_val, k_diff)
            ax2.plot(r_grid, u_ex, color=c, linewidth=1.8, label=f"$t={t_val:.3f}$ s")
            ax2.plot(
                r_vals[::2],
                uint_vals[::2, k_step],
                "o",
                color=c,
                markersize=3.8,
                alpha=0.85,
                markerfacecolor="white",
                markeredgewidth=1.0,
            )
        ax2.set_xlabel("Raio $r = \\sqrt{x^2 + y^2}$")
        ax2.set_ylabel("Temperatura $u(r, t)$")
        ax2.set_title("Perfil Radial nos Pontos Internos (simbolos: BEM)")

    ax2.grid(True, linestyle="--", alpha=0.35)
    ax2.legend(loc="best", fontsize=8.0, framealpha=0.92)
    fig.suptitle(f"Validacao BEM 2D — {cfg['description']}", fontsize=11.5, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_validation_p4(
    out_png: Path,
    cfg: dict,
    dat_info: dict,
    times: np.ndarray,
    xm: np.ndarray,
    ym: np.ndarray,
    p_bou: np.ndarray,
    xi: np.ndarray,
    yi: np.ndarray,
    p_int: np.ndarray,
) -> None:
    """Gera result_plot.png para o Problema 4 (FLOW2DB Cap. 13 + Theis)."""
    res = dat_info["reservoir"]
    rw = float(cfg["rw"])
    qface_mass = float(dat_info["bcvals"][0, 0])
    qline_mass = float(dat_info["qsrc"][0, 0]) if dat_info["nsrc"] > 0 else 0.0
    xs = float(dat_info["src_coords"][0, 0]) if dat_info["nsrc"] > 0 else 30.0
    ys = float(dat_info["src_coords"][0, 1]) if dat_info["nsrc"] > 0 else 0.0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))

    # Painel esquerdo: historico da pressao no poco vs Theis e FLOW2DB.FOR Cap. 13
    t_dense = np.geomspace(12.0, 2400.0, 300)
    p_theis_hist = np.array([
        analytical_theis_p4(np.array([rw]), np.array([0.0]), float(t), res, rw, qface_mass, qline_mass, xs, ys, 12.0, True)[0]
        for t in t_dense
    ])
    p_theis_single = np.array([
        analytical_theis_p4(np.array([rw]), np.array([0.0]), float(t), res, rw, qface_mass, 0.0, xs, ys, 12.0, False)[0]
        for t in t_dense
    ])

    p_bou_mean = np.mean(p_bou, axis=0)
    p_bou_min = np.min(p_bou, axis=0)
    p_bou_max = np.max(p_bou, axis=0)

    ax1.semilogx(t_dense, p_theis_hist, "-", color="#1f77b4", linewidth=2.0,
                 label="Theis exato (com historico do QLINE)")
    ax1.semilogx(t_dense, p_theis_single, "--", color="#7f7f7f", linewidth=1.4,
                 label="Theis poco isolado (sem historico em $t>12$ h)")
    ax1.errorbar(
        times,
        p_bou_mean,
        yerr=[p_bou_mean - p_bou_min, p_bou_max - p_bou_mean],
        fmt="o",
        color="#d62728",
        markerfacecolor="white",
        markeredgewidth=1.6,
        markersize=6.5,
        capsize=4,
        label=f"BEM Constante (NE={dat_info['ne']})",
    )
    ax1.plot(
        FLOW2DB_BOOK_P4["times"],
        0.5 * (FLOW2DB_BOOK_P4["p_min"] + FLOW2DB_BOOK_P4["p_max"]),
        "x",
        color="#2ca02c",
        markersize=8.0,
        markeredgewidth=2.0,
        label="FLOW2DB.FOR Cap. 13 (livro)",
    )
    ax1.set_xlabel("Tempo $t$ (h) [escala log]")
    ax1.set_ylabel("Pressao na parede do poco $p_w$ (psi)")
    ax1.set_title("Evolucao da Pressao no Poco ($r_w = 0.2539$ ft)")
    ax1.grid(True, which="both", linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=8.0, framealpha=0.92)

    # Painel direito: perfil azimutal assimetrico em t = 12 h (BEM vs FLOW2DB.FOR)
    theta_bem = np.degrees(np.arctan2(ym, xm)) % 360.0
    order = np.argsort(theta_bem)
    ax2.plot(
        theta_bem[order],
        p_bou[order, 0],
        "o-",
        color="#d62728",
        markerfacecolor="white",
        markersize=4.5,
        linewidth=1.6,
        label=f"BEM Constante (NE={dat_info['ne']}, $t=12$ h)",
    )
    # Nos do livro (30 nos quadraticos em sentido horario a partir de 90 deg)
    # Na tabela do Cap. 13: no 8 fica em (rw, 0) [theta=0], no 23 em (-rw, 0) [theta=180]
    theta_book = (90.0 - (np.arange(30) + 0.5) * 12.0) % 360.0
    order_b = np.argsort(theta_book)
    ax2.plot(
        theta_book[order_b],
        FLOW2DB_BOOK_P4["t12_nodes_p"][order_b],
        "s",
        color="#2ca02c",
        markersize=5.0,
        alpha=0.85,
        label="FLOW2DB.FOR Cap. 13 (10 elem. quad., 30 nos)",
    )
    ax2.axvline(0.0, color="#9467bd", linestyle=":", linewidth=1.2)
    ax2.axvline(180.0, color="#9467bd", linestyle=":", linewidth=1.2)
    ax2.text(8, np.min(p_bou[:, 0]) + 1.0, "Lado voltado\nao QLINE (30,0)", fontsize=8, color="#555555")
    ax2.text(186, np.max(p_bou[:, 0]) - 3.5, "Lado oposto\n($-r_w, 0$)", fontsize=8, color="#555555")
    ax2.set_xlabel("Angulo azimutal $\\theta$ (graus, $0^\\circ$ aponta para QLINE em $x=30$ ft)")
    ax2.set_ylabel("Pressao na parede do poco $p(\\theta, 12\\,\\mathrm{h})$ (psi)")
    ax2.set_title("Assimetria Azimutal em $t = 12$ h (Dipolo na Cavidade)")
    ax2.grid(True, linestyle="--", alpha=0.35)
    ax2.legend(loc="best", fontsize=8.0, framealpha=0.92)

    fig.suptitle(f"Validacao Problema 4 — {cfg['description']}", fontsize=11.5, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_validation_p5b(
    out_png: Path,
    cfg: dict,
    dat_info: dict,
    times: np.ndarray,
    p_bou: np.ndarray,
    xi: np.ndarray,
    yi: np.ndarray,
    p_int: np.ndarray,
) -> None:
    """Gera result_plot.png para o Problema 5b: Drawdown semilog + grafico de Horner."""
    res = dat_info["reservoir"]
    rw = float(cfg["rw"])
    t_prod = float(cfg["t_prod"])
    qface_mass = float(dat_info["bcvals"][0, 0])

    p_well = np.mean(p_bou, axis=0)
    mask_dd = times <= t_prod + 1.0e-12
    mask_bu = times > t_prod + 1.0e-12

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))

    # Painel esquerdo: Drawdown semilog (BHP + pontos de monitoramento)
    t_dd_dense = np.geomspace(times[0], t_prod, 250)
    p_dd_exact = np.array([
        analytical_theis_p5b(np.array([rw]), np.array([0.0]), float(t), res, rw, qface_mass, t_prod)[0]
        for t in t_dd_dense
    ])
    ax1.semilogx(t_dd_dense, p_dd_exact, "-", color="#1f77b4", linewidth=2.0, label="Theis exato ($r = r_w$)")
    ax1.semilogx(
        times[mask_dd],
        p_well[mask_dd],
        "o",
        color="#d62728",
        markerfacecolor="white",
        markeredgewidth=1.4,
        markersize=5.5,
        label=f"BEM ($r_w={rw}$ ft)",
    )
    mon_colors = ["#2ca02c", "#ff7f0e", "#9467bd"]
    for idx, pt in enumerate(cfg["monitor_points"]):
        p_idx = find_nearest_point(xi, yi, pt)
        px, py = xi[p_idx], yi[p_idx]
        r_pt = np.hypot(px, py)
        p_mon_ex = np.array([
            analytical_theis_p5b(np.array([px]), np.array([py]), float(t), res, rw, qface_mass, t_prod)[0]
            for t in t_dd_dense
        ])
        c = mon_colors[idx % len(mon_colors)]
        ax1.semilogx(t_dd_dense, p_mon_ex, "-", color=c, linewidth=1.4, alpha=0.85, label=f"Theis ($r={r_pt:.0f}$ ft)")
        ax1.semilogx(
            times[mask_dd][::2],
            p_int[p_idx, mask_dd][::2],
            "^",
            color=c,
            markerfacecolor="white",
            markersize=4.5,
        )

    ax1.set_xlabel("Tempo de producao $t$ (h) [escala log]")
    ax1.set_ylabel("Pressao $p(r, t)$ (psi)")
    ax1.set_title(f"Drawdown Semilog ($t \\in [10^{{-2}}, {t_prod:.0f}]$ h)")
    ax1.grid(True, which="both", linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=7.8, framealpha=0.92)

    # Painel direito: Grafico de Horner para Buildup (p_ws vs (t_p + dt) / dt)
    dt_ws = times[mask_bu] - t_prod
    horner_x = (t_prod + dt_ws) / dt_ws

    dt_dense = np.geomspace(dt_ws[0], dt_ws[-1], 300)
    horner_dense = (t_prod + dt_dense) / dt_dense
    p_bu_exact = np.array([
        analytical_theis_p5b(np.array([rw]), np.array([0.0]), float(t_prod + d), res, rw, qface_mass, t_prod)[0]
        for d in dt_dense
    ])

    ax2.semilogx(horner_dense, p_bu_exact, "-", color="#1f77b4", linewidth=2.0, label="Superposicao de Theis exata")
    ax2.semilogx(
        horner_x,
        p_well[mask_bu],
        "o",
        color="#d62728",
        markerfacecolor="white",
        markeredgewidth=1.4,
        markersize=5.5,
        label="BEM Constante (Buildup)",
    )
    ax2.axhline(res["p_ini"], color="#444444", linestyle="--", linewidth=1.2,
                label=f"$p^* = p_{{\\mathrm{{ini}}}} = {res['p_ini']:.0f}$ psi")
    ax2.invert_xaxis()  # Convencao padrao de Horner: tempo cresce para a direita (razao -> 1)
    ax2.set_xlabel("Razao de Horner $(t_p + \\Delta t) / \\Delta t$  [tempo cresce $\\rightarrow$]")
    ax2.set_ylabel("Pressao estatica de fundo $p_{ws}$ (psi)")
    ax2.set_title("Grafico Semilog de Horner — Buildup ($\\Delta t \\in [10^{-2}, 900]$ h)")
    ax2.grid(True, which="both", linestyle="--", alpha=0.35)
    ax2.legend(loc="best", fontsize=8.0, framealpha=0.92)

    fig.suptitle(f"Validacao Problema 5b — {cfg['description']}", fontsize=11.5, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_validation_p6(
    out_png: Path,
    cfg: dict,
    dat_info: dict,
    times: np.ndarray,
    xi: np.ndarray,
    yi: np.ndarray,
    p_int: np.ndarray,
    points: np.ndarray,
    triangles: np.ndarray,
    p_nodes: np.ndarray,
    dden_nodes: np.ndarray,
) -> dict:
    """Gera result_plot.png para o Problema 6 e retorna metricas de balanco de massa e PSS."""
    res = dat_info["reservoir"]
    lx, ly = float(cfg["Lx"]), float(cfg["Ly"])
    xs, ys = float(dat_info["src_coords"][0, 0]), float(dat_info["src_coords"][0, 1])
    q_line_mass = float(dat_info["qsrc"][0, 0])
    vp = lx * ly * res["thick"] * res["poro"]

    mean_p_bem = triangle_area_weighted_mean(points, triangles, p_nodes)
    mean_dden_bem = triangle_area_weighted_mean(points, triangles, dden_nodes)
    mean_dden_exact = -q_line_mass * times / vp
    mean_p_exact = dden_to_pressure(mean_dden_exact, res)

    # Taxa de declinio PSS para t >= pss_start_t (regressao linear)
    t_pss = float(cfg.get("pss_start_t", 0.4 * times[-1]))
    mask_pss = times >= t_pss - 1.0e-12
    dpdt_bem = float(np.polyfit(times[mask_pss], mean_p_bem[mask_pss], 1)[0])
    dddt_bem = float(np.polyfit(times[mask_pss], mean_dden_bem[mask_pss], 1)[0])
    dddt_exact = -q_line_mass / vp
    rho_mid = float(np.mean(res["den_ini"] + mean_dden_exact[mask_pss]))
    q_vol_res = q_line_mass / rho_mid
    dpdt_exact = -q_vol_res / (vp * res["comp"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))

    # Painel esquerdo: pressoes nos pontos de monitoramento + pressao media vs analitico (imagens)
    colors = ["#1f77b4", "#d62728", "#2ca02c"]
    markers = ["o", "s", "^"]
    for idx, pt in enumerate(cfg["monitor_points"]):
        p_idx = find_nearest_point(xi, yi, pt)
        px, py = xi[p_idx], yi[p_idx]
        r_dist = np.hypot(px - xs, py - ys)
        p_ex = np.array([
            analytical_closed_rect_p6(np.array([px]), np.array([py]), float(t), res, lx, ly, xs, ys, q_line_mass)[0][0]
            for t in times
        ])
        c = colors[idx % len(colors)]
        m = markers[idx % len(markers)]
        ax1.plot(times, p_ex, "-", color=c, linewidth=1.7, label=f"Imagens exato ($r={r_dist:.0f}$ ft)")
        ax1.plot(
            times[::2],
            p_int[p_idx, ::2],
            linestyle="none",
            marker=m,
            markersize=4.8,
            color=c,
            markerfacecolor="white",
            markeredgewidth=1.3,
            label=f"BEM ($r={r_dist:.0f}$ ft)",
        )

    ax1.plot(times, mean_p_exact, "--", color="#111111", linewidth=1.6, label="Media teorica $\\bar{p}(t)$ (balanco de massa)")
    ax1.plot(times[::2], mean_p_bem[::2], "D", color="#111111", markersize=4.0, markerfacecolor="yellow", label="Media espacial BEM")
    ax1.set_xlabel("Tempo $t$ (h)")
    ax1.set_ylabel("Pressao $p$ (psi)")
    ax1.set_title("Historico de Pressao e Regime Pseudo-Permanente (PSS)")
    ax1.grid(True, linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=7.5, framealpha=0.92)

    # Painel direito: balanco de massa global e derivada dp/dt convergindo ao plato PSS
    ax2.plot(times, -mean_dden_exact, "-", color="#1f77b4", linewidth=2.0,
             label="Teorico $-\\overline{\\Delta\\rho} = Q_{\\mathrm{mass}} t / V_p$")
    ax2.plot(times, -mean_dden_bem, "o", color="#d62728", markerfacecolor="white",
             markersize=4.8, markeredgewidth=1.3, label="Integracao espacial BEM")
    ax2.set_xlabel("Tempo $t$ (h)")
    ax2.set_ylabel("Deplecao media de densidade $-\\overline{\\Delta\\rho}$ ($\\mathrm{lb/ft^3}$)")
    ax2.set_title(
        f"Balanco de Massa Global | PSS $d\\bar{{p}}/dt$: BEM={dpdt_bem:.2f} vs Teor.={dpdt_exact:.2f} psi/h"
    )
    ax2.grid(True, linestyle="--", alpha=0.35)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    # Eixo secundario: taxa instantanea dp/dt nos pontos de monitoramento -> plato PSS
    ax2_r = ax2.twinx()
    t_mid = 0.5 * (times[1:] + times[:-1])
    dpdt_inst = np.diff(mean_p_bem) / np.diff(times)
    ax2_r.plot(t_mid, dpdt_inst, "s--", color="#2ca02c", markersize=3.4, alpha=0.8, label="$d\\bar{p}/dt$ instantaneo (BEM)")
    ax2_r.axhline(dpdt_exact, color="#2ca02c", linestyle=":", linewidth=1.6, label="Plato PSS teorico $-Q_{\\mathrm{vol}}/(V_p c)$")
    ax2_r.set_ylim(dpdt_exact * 1.12, dpdt_exact * 0.88)
    ax2_r.set_ylabel("Taxa de declinio $d\\bar{p}/dt$ (psi/h)", color="#2ca02c")
    ax2_r.tick_params(axis="y", labelcolor="#2ca02c")
    ax2_r.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    fig.suptitle(f"Validacao Problema 6 — {cfg['description']}", fontsize=11.5, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(out_png, dpi=200)
    plt.close(fig)

    mass_rel_err = float(
        np.linalg.norm(mean_dden_bem - mean_dden_exact) / np.linalg.norm(mean_dden_exact)
    )
    pss_rel_err = abs(dpdt_bem - dpdt_exact) / abs(dpdt_exact)
    dddt_rel_err = abs(dddt_bem - dddt_exact) / abs(dddt_exact)
    return {
        "mass_rel_err": mass_rel_err,
        "dpdt_bem": dpdt_bem,
        "dpdt_exact": dpdt_exact,
        "pss_rel_err": pss_rel_err,
        "dddt_bem": dddt_bem,
        "dddt_exact": dddt_exact,
        "dddt_rel_err": dddt_rel_err,
    }


def plot_2d_field_maps(
    out_png: Path,
    cfg: dict,
    times: np.ndarray,
    points: np.ndarray,
    triangles: np.ndarray,
    field_nodes: np.ndarray,
    phys_mode: int,
    src_coords: np.ndarray | None = None,
) -> None:
    """Gera mapa de contorno 2D em 4 instantes (temperatura ou pressao)."""
    ninter = len(times)
    if ninter <= 4:
        snap_indices = list(range(ninter))
    else:
        snap_indices = sorted(
            {
                0,
                max(1, int(round(0.30 * (ninter - 1)))),
                max(2, int(round(0.65 * (ninter - 1)))),
                ninter - 1,
            }
        )[:4]

    triang = mtri.Triangulation(points[:, 0], points[:, 1], triangles)
    vmin = float(np.min(field_nodes[:, snap_indices]))
    vmax = float(np.max(field_nodes[:, snap_indices]))
    if np.isclose(vmin, vmax):
        vmax = vmin + 1.0
    levels = np.linspace(vmin, vmax, 25)

    n_plots = len(snap_indices)
    nrows, ncols = (2, 2) if n_plots > 2 else (1, n_plots)
    fig, axes = plt.subplots(nrows, ncols, figsize=(11.5, 9.0), constrained_layout=True)
    axes_flat = np.atleast_1d(axes).ravel()

    cmap = "viridis" if phys_mode == 1 else "inferno"
    t_unit = cfg.get("reservoir", {}).get("time_unit", "s") if phys_mode == 1 else "s"
    l_unit = cfg.get("reservoir", {}).get("length_unit", "") if phys_mode == 1 else ""
    l_sfx = f" ({l_unit})" if l_unit else ""

    cf = None
    for ax, k_step in zip(axes_flat, snap_indices):
        field = field_nodes[:, k_step]
        cf = ax.tricontourf(triang, field, levels=levels, cmap=cmap, extend="neither")
        ax.tricontour(triang, field, levels=10, colors="white", linewidths=0.45, alpha=0.55)
        ax.triplot(triang, color="#000000", linewidth=0.18, alpha=0.15)
        if src_coords is not None and len(src_coords) > 0:
            ax.scatter(
                src_coords[:, 0],
                src_coords[:, 1],
                s=75,
                marker="D",
                color="#ff4444",
                edgecolors="white",
                linewidths=1.0,
                zorder=5,
            )
        ax.set_aspect("equal")
        ax.set_title(f"$t = {times[k_step]:.4g}$ {t_unit}  (passo {k_step + 1}/{ninter})", fontsize=10)
        ax.set_xlabel(f"$x${l_sfx}")
        ax.set_ylabel(f"$y${l_sfx}")

    cbar = fig.colorbar(cf, ax=axes_flat.tolist(), orientation="vertical", shrink=0.88, pad=0.02)
    if phys_mode == 1:
        p_unit = cfg.get("reservoir", {}).get("pressure_unit", "psi")
        cbar.set_label(f"Pressao $p(x, y, t)$ ({p_unit})")
        fig.suptitle(f"Evolucao do Campo de Pressao 2D — {cfg['title']}", fontsize=12, fontweight="bold")
    else:
        cbar.set_label("Temperatura $u(x, y, t)$")
        fig.suptitle(f"Evolucao do Campo de Temperatura 2D — {cfg['title']}", fontsize=12, fontweight="bold")
    plt.savefig(out_png, dpi=200)
    plt.close(fig)


def export_vtk(
    out_vtk: Path,
    times: np.ndarray,
    points: np.ndarray,
    triangles: np.ndarray,
    field_nodes: np.ndarray,
    anal_final: np.ndarray | None,
    phys_mode: int,
    res: dict | None = None,
    dden_nodes: np.ndarray | None = None,
) -> None:
    """Exporta snapshots transientes (Temperatura ou Pressao) em formato VTK para ParaView."""
    ninter = len(times)
    n_snaps = min(12, ninter)
    snap_indices = np.unique(np.linspace(0, ninter - 1, n_snaps, dtype=int))

    pts_3d = np.column_stack([points, np.zeros(len(points))])
    point_data = {}
    prefix = "P" if phys_mode == 1 else "T"
    t_unit = "h" if phys_mode == 1 else "s"

    for k_step in snap_indices:
        label = f"{prefix}_step_{k_step + 1:03d}_t_{times[k_step]:.3g}{t_unit}".replace(".", "p")
        point_data[label] = field_nodes[:, k_step]

    point_data[f"{prefix}_final"] = field_nodes[:, -1]
    if phys_mode == 1 and res is not None:
        point_data["Drawdown_final"] = res["p_ini"] - field_nodes[:, -1]
        if dden_nodes is not None:
            point_data["dRho_final"] = dden_nodes[:, -1]
    if anal_final is not None:
        point_data[f"abs_error_{prefix}_final"] = np.abs(field_nodes[:, -1] - anal_final)

    vtk_mesh = meshio.Mesh(
        points=pts_3d,
        cells=[("triangle", triangles)],
        point_data=point_data,
    )
    meshio.write(str(out_vtk), vtk_mesh, file_format="vtk")


# ---------------------------------------------------------------------------
# Rotina principal
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description="Pos-processamento e validacao BEM 2D")
    parser.add_argument(
        "--problem",
        type=str,
        default=None,
        help="Identificador do problema (1, 2, 3, 4, 5a, 5b, 6)",
    )
    args = parser.parse_args()

    work_dir = Path(__file__).resolve().parent
    dat_info = read_solver_input(work_dir / "dcc_modern.dat")
    problem_id = detect_problem_id(args.problem, dat_info["title"])
    cfg = get_problem_config(problem_id)

    phys_mode = dat_info["phys_mode"]
    times = dat_info["times"]
    k_diff = dat_info["k_diff"]
    res = dat_info["reservoir"]

    ubou_raw = load_table_2d(work_dir / "ubou.dat")
    xm, ym = ubou_raw[:, 0], ubou_raw[:, 1]
    ubou_vals = ubou_raw[:, 2:]

    uint_raw = load_table_2d(work_dir / "uint.dat") if dat_info["npi"] > 0 else np.zeros((0, 2 + len(times)))
    xi, yi = uint_raw[:, 0], uint_raw[:, 1]
    uint_vals = uint_raw[:, 2:]

    if phys_mode == 1:
        pbou_phys_raw = load_table_2d(work_dir / "pres_bou.dat")
        p_bou = pbou_phys_raw[:, 2:]
        qmass_bou = load_table_2d(work_dir / "qmass_bou.dat")[:, 2:]
        qvol_bou = load_table_2d(work_dir / "qvol_bou.dat")[:, 2:]
        p_int = (
            load_table_2d(work_dir / "pres_int.dat")[:, 2:]
            if dat_info["npi"] > 0
            else np.zeros((0, len(times)))
        )
    else:
        p_bou = ubou_vals
        p_int = uint_vals
        qmass_bou = None
        qvol_bou = None

    # Reconstrucao de campos nos nos da malha (Gmsh ou exterior)
    if cfg["domain_type"] == "gmsh":
        msh_path = (work_dir / cfg["file_name"]).with_suffix(".msh")
        mesh = meshio.read(msh_path)
        points, triangles, field_nodes = reconstruct_nodal_field_gmsh(
            mesh, p_bou, dat_info["kode"], uint_raw[:, :2], p_int
        )
        dden_nodes = (
            reconstruct_nodal_field_gmsh(mesh, ubou_vals, dat_info["kode"], uint_raw[:, :2], uint_vals)[2]
            if phys_mode == 1
            else None
        )
    else:
        npz_path = work_dir / f"{cfg['file_name']}_mesh.npz"
        points, triangles, field_nodes = reconstruct_nodal_field_exterior(npz_path, p_bou, p_int)
        dden_nodes = (
            reconstruct_nodal_field_exterior(npz_path, ubou_vals, uint_vals)[2]
            if phys_mode == 1
            else None
        )

    meta = read_fortran_metadata(work_dir / "dcc_modern.out")
    print(f"[posproc] Problema {problem_id}: {dat_info['title']}")
    if meta:
        print(
            f"[posproc] Execucao Fortran: {meta.get('threads', '?')} threads OpenMP, "
            f"tempo = {meta.get('elapsed', '?')} s, LU = {meta.get('lu_factors', '?')}, "
            f"estrategia = {meta.get('strategy', '?')}"
        )

    anal_final_nodes = None

    # --- Validacao especifica por problema ---
    if problem_id in ("1", "2", "3", "5a"):
        anal_map = {
            "1": analytical_rect_10x8,
            "2": analytical_placa_6x6,
            "3": analytical_disco_r1,
            "5a": analytical_placa_switch_5a,
        }
        anal_fn = anal_map[problem_id]
        u_anal_int = np.column_stack([anal_fn(xi, yi, float(t), k_diff) for t in times])
        anal_final_nodes = anal_fn(points[:, 0], points[:, 1], float(times[-1]), k_diff)

        global_l2 = np.linalg.norm(uint_vals - u_anal_int) / np.linalg.norm(u_anal_int)
        final_l2 = np.linalg.norm(uint_vals[:, -1] - u_anal_int[:, -1]) / np.linalg.norm(u_anal_int[:, -1])
        max_abs = float(np.max(np.abs(uint_vals - u_anal_int)))

        print(f"[posproc] Erro L2 relativo global (todos os nos internos x passos): {global_l2 * 100:.4f}%")
        print(f"[posproc] Erro L2 relativo no instante final (t={times[-1]:.4g} s): {final_l2 * 100:.4f}%")
        print(f"[posproc] Erro absoluto maximo interno: {max_abs:.6f}")

        if problem_id == "1":
            p0 = find_nearest_point(xi, yi, (0.0, 0.0))
            tab_indices = [int(np.argmin(np.abs(times - tt))) for tt in THESIS_TABLE_3_1["t"]]
            if np.allclose(times[tab_indices], THESIS_TABLE_3_1["t"], atol=1e-6):
                u_bem_tab = uint_vals[p0, tab_indices]
                max_tab_diff = float(np.max(np.abs(u_bem_tab - THESIS_TABLE_3_1["anal"])))
                print(f"[posproc] Centro A(0,0) vs Tabela 3.1 (analitico) max diff = {max_tab_diff:.6f}")
                print("   t(s)   Anal.(Tese)   DCC(Tese 28)   DCC Moderno")
                for ti, ua, ut, um in zip(
                    THESIS_TABLE_3_1["t"],
                    THESIS_TABLE_3_1["anal"],
                    THESIS_TABLE_3_1["dcc_28"],
                    u_bem_tab,
                ):
                    print(f"  {ti:4.0f}     {ua:8.3f}      {ut:8.3f}      {um:8.4f}")

        if problem_id == "5a":
            t_sw = float(cfg["t_switch"])
            mean_bem = triangle_area_weighted_mean(points, triangles, field_nodes)
            a0_ex = exact_mean_5a(k_diff=k_diff, u0=300.0, t_switch=t_sw)
            mask_post = times >= t_sw - 1.0e-12
            max_mean_drift = float(np.max(np.abs(mean_bem[mask_post] - a0_ex)))
            rel_mean_err = max_mean_drift / a0_ex * 100.0
            print(
                f"[posproc] Conservacao da media espacial (t >= {t_sw} s): "
                f"A0_exato = {a0_ex:.4f}, BEM = [{mean_bem[mask_post].min():.4f}, {mean_bem[mask_post].max():.4f}], "
                f"desvio max = {rel_mean_err:.4f}%"
            )

        plot_validation_heat(
            out_png=work_dir / "result_plot.png",
            problem_id=problem_id,
            cfg=cfg,
            times=times,
            xi=xi,
            yi=yi,
            uint_vals=uint_vals,
            points=points,
            triangles=triangles,
            u_nodes=field_nodes,
            k_diff=k_diff,
            anal_fn=anal_fn,
        )

    elif problem_id == "4":
        rw = float(cfg["rw"])
        qface_mass = float(dat_info["bcvals"][0, 0])
        qline_mass = float(dat_info["qsrc"][0, 0]) if dat_info["nsrc"] > 0 else 0.0
        xs = float(dat_info["src_coords"][0, 0]) if dat_info["nsrc"] > 0 else 30.0
        ys = float(dat_info["src_coords"][0, 1]) if dat_info["nsrc"] > 0 else 0.0

        p_theis_int = np.column_stack([
            analytical_theis_p4(xi, yi, float(t), res, rw, qface_mass, qline_mass, xs, ys, 12.0, True)
            for t in times
        ])
        anal_final_nodes = analytical_theis_p4(
            points[:, 0], points[:, 1], float(times[-1]), res, rw, qface_mass, qline_mass, xs, ys, 12.0, True
        )
        int_l2 = np.linalg.norm(p_int - p_theis_int) / np.linalg.norm(p_theis_int)
        int_final_l2 = np.linalg.norm(p_int[:, -1] - p_theis_int[:, -1]) / np.linalg.norm(p_theis_int[:, -1])

        print(f"[posproc] Erro L2 relativo interno vs Theis (todos os passos): {int_l2 * 100:.4f}%")
        print(f"[posproc] Erro L2 relativo interno no instante final (t={times[-1]:.0f} h): {int_final_l2 * 100:.4f}%")
        print(
            f"[posproc] Fluxo prescrito verificado: Q_mass={qmass_bou[0, 0]:.3f} lb/h/ft^2, "
            f"Q_vol_std={qvol_bou[0, 0]:.4f} ft^3/h/ft^2"
        )
        print("   t(h)   BEM_min   BEM_med   BEM_max   Theis(hist)   Theis(1-poco)   FLOW2DB(livro)")
        for k_step, t_val in enumerate(times):
            p_th_h = analytical_theis_p4(
                np.array([rw]), np.array([0.0]), float(t_val), res, rw, qface_mass, qline_mass, xs, ys, 12.0, True
            )[0]
            p_th_1 = analytical_theis_p4(
                np.array([rw]), np.array([0.0]), float(t_val), res, rw, qface_mass, 0.0, xs, ys, 12.0, False
            )[0]
            bk_str = (
                f"{FLOW2DB_BOOK_P4['p_min'][k_step]:.0f}-{FLOW2DB_BOOK_P4['p_max'][k_step]:.0f}"
                if k_step == 0
                else f"{FLOW2DB_BOOK_P4['p_min'][k_step]:.0f}"
            )
            print(
                f"  {t_val:6.1f}  {p_bou[:, k_step].min():8.2f}  {p_bou[:, k_step].mean():8.2f}  "
                f"{p_bou[:, k_step].max():8.2f}    {p_th_h:10.2f}      {p_th_1:10.2f}      {bk_str:>10s}"
            )
        if dat_info["nsrc"] > 0:
            print(
                "[posproc] Nota: No FLOW2DB.FOR (Apendice C, LOAD2D), IF(NQLINE.LE.0) GO TO 200 "
                "pula a convolucao historica do QLINE quando NQLINE=0 nos passos 2-5, gerando os "
                "valores de poco isolado (3967, 3858, 3811, 3654 psi). Nosso solver retem a memoria "
                "fisica exata do pulso em t<=12 h (concordando com a superposicao de Theis)."
            )

        plot_validation_p4(
            out_png=work_dir / "result_plot.png",
            cfg=cfg,
            dat_info=dat_info,
            times=times,
            xm=xm,
            ym=ym,
            p_bou=p_bou,
            xi=xi,
            yi=yi,
            p_int=p_int,
        )

    elif problem_id == "5b":
        rw = float(cfg["rw"])
        t_prod = float(cfg["t_prod"])
        qface_mass = float(dat_info["bcvals"][0, 0])

        p_well_bem = np.mean(p_bou, axis=0)
        p_well_ex = np.array([
            analytical_theis_p5b(np.array([rw]), np.array([0.0]), float(t), res, rw, qface_mass, t_prod)[0]
            for t in times
        ])
        p_int_ex = np.column_stack([
            analytical_theis_p5b(xi, yi, float(t), res, rw, qface_mass, t_prod) for t in times
        ])
        anal_final_nodes = analytical_theis_p5b(
            points[:, 0], points[:, 1], float(times[-1]), res, rw, qface_mass, t_prod
        )

        well_l2 = np.linalg.norm(p_well_bem - p_well_ex) / np.linalg.norm(p_well_ex)
        well_max = float(np.max(np.abs(p_well_bem - p_well_ex)))
        int_l2 = np.linalg.norm(p_int - p_int_ex) / np.linalg.norm(p_int_ex)
        final_l2 = np.linalg.norm(p_int[:, -1] - p_int_ex[:, -1]) / np.linalg.norm(p_int_ex[:, -1])

        print(f"[posproc] BHP (r=rw) vs Theis (50 passos log, 5 decadas): Erro L2 = {well_l2 * 100:.4f}%, max diff = {well_max:.3f} psi")
        print(f"[posproc] Campo interno vs Theis: Erro L2 global = {int_l2 * 100:.4f}%, final = {final_l2 * 100:.4f}%")
        print(
            f"[posproc] Drawdown final (t={t_prod:.0f} h): BEM={p_well_bem[24]:.2f} psi vs Theis={p_well_ex[24]:.2f} psi"
        )
        print(
            f"[posproc] Buildup final  (t={times[-1]:.0f} h): BEM={p_well_bem[-1]:.2f} psi vs Theis={p_well_ex[-1]:.2f} psi"
        )

        plot_validation_p5b(
            out_png=work_dir / "result_plot.png",
            cfg=cfg,
            dat_info=dat_info,
            times=times,
            p_bou=p_bou,
            xi=xi,
            yi=yi,
            p_int=p_int,
        )

    elif problem_id == "6":
        lx, ly = float(cfg["Lx"]), float(cfg["Ly"])
        xs, ys = float(dat_info["src_coords"][0, 0]), float(dat_info["src_coords"][0, 1])
        q_line_mass = float(dat_info["qsrc"][0, 0])

        p_anal_int = np.column_stack([
            analytical_closed_rect_p6(xi, yi, float(t), res, lx, ly, xs, ys, q_line_mass)[0]
            for t in times
        ])
        anal_final_nodes = analytical_closed_rect_p6(
            points[:, 0], points[:, 1], float(times[-1]), res, lx, ly, xs, ys, q_line_mass
        )[0]

        global_l2 = np.linalg.norm(p_int - p_anal_int) / np.linalg.norm(p_anal_int)
        final_l2 = np.linalg.norm(p_int[:, -1] - p_anal_int[:, -1]) / np.linalg.norm(p_anal_int[:, -1])
        max_abs = float(np.max(np.abs(p_int - p_anal_int)))

        metrics = plot_validation_p6(
            out_png=work_dir / "result_plot.png",
            cfg=cfg,
            dat_info=dat_info,
            times=times,
            xi=xi,
            yi=yi,
            p_int=p_int,
            points=points,
            triangles=triangles,
            p_nodes=field_nodes,
            dden_nodes=dden_nodes,
        )
        print(f"[posproc] Erro L2 relativo global vs Metodo das Imagens: {global_l2 * 100:.4f}%")
        print(f"[posproc] Erro L2 relativo no instante final (t={times[-1]:.3g} h): {final_l2 * 100:.4f}%")
        print(f"[posproc] Erro absoluto maximo de pressao interno: {max_abs:.4f} psi")
        print(f"[posproc] Erro relativo do balanco de massa global (drho medio): {metrics['mass_rel_err'] * 100:.4f}%")
        print(
            f"[posproc] Taxa PSS d(drho)/dt: BEM = {metrics['dddt_bem']:.6f} vs "
            f"Exato = {metrics['dddt_exact']:.6f} lb/ft^3/h (erro = {metrics['dddt_rel_err'] * 100:.4f}%)"
        )
        print(
            f"[posproc] Taxa PSS d(p_bar)/dt: BEM = {metrics['dpdt_bem']:.3f} vs "
            f"Teorico -Q_vol/(Vp*c) = {metrics['dpdt_exact']:.3f} psi/h (erro = {metrics['pss_rel_err'] * 100:.4f}%)"
        )

    # Mapa 2D e exportacao ParaView (.vtk)
    map_png = work_dir / ("pressure_map.png" if phys_mode == 1 else "temperature_map.png")
    plot_2d_field_maps(
        out_png=map_png,
        cfg=cfg,
        times=times,
        points=points,
        triangles=triangles,
        field_nodes=field_nodes,
        phys_mode=phys_mode,
        src_coords=dat_info["src_coords"] if dat_info["nsrc"] > 0 else None,
    )
    export_vtk(
        out_vtk=work_dir / "resultado_dcc.vtk",
        times=times,
        points=points,
        triangles=triangles,
        field_nodes=field_nodes,
        anal_final=anal_final_nodes,
        phys_mode=phys_mode,
        res=res,
        dden_nodes=dden_nodes,
    )
    print(f"[posproc] Gerados: result_plot.png, {map_png.name}, resultado_dcc.vtk")


if __name__ == "__main__":
    main()
