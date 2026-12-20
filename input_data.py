"""Configuracao dos problemas benchmark para o solver BEM 2D Transiente
(DCC Moderno + extensoes fisicas/numericas do FLOW2DB).

Problemas disponiveis (--problem):
  1  -> Retangulo 10x8 [-5,5]x[-4,4], u=1 no contorno (Tese Ex. 2 / Tabela 3.1)
  2  -> Placa 6x6 [0,6]x[0,6], conducao 1D mista (Tese Ex. 1)
  3  -> Disco R=1 com choque termico duplo u=50->100 (Tese Ex. 3)
  4  -> Benchmark oficial FLOW2DB.FOR (Cap. 13): poco em reservatorio infinito
        + sumidouro vizinho QLINE + dt variavel + rho <-> p
  5a -> Validacao analitica de troca dinamica de CC (KODE: 0 -> 1):
        placa 1D passando de Dirichlet para adiabatica em t_s = 4 s
  5b -> Teste de poco Drawdown + Buildup em reservatorio infinito com passos
        logaritmicos (1e-2 a 1e3 h) + grafico semilog de Horner
  6  -> Reservatorio fechado 200x200 ft^2 com poco produtor interno QLINE
        (balanco de massa, regime pseudo-permanente e mapa 2D ParaView)
"""

import numpy as np

# Problema padrao quando --problem nao e informado na linha de comando
problem = "1"

# Parametros de campo de petroleo padrao do FLOW2DB.FOR (Cap. 13)
FLOW2DB_RES_PROPS = {
    "perm": 50.0,          # permeabilidade k [md]
    "poro": 0.25,          # porosidade phi [-]
    "thick": 30.0,         # espessura h [ft]
    "comp": 1.0e-5,        # compressibilidade total c [1/psi]
    "visc": 1.0,           # viscosidade mu [cP]
    "dens_s": 62.428,      # densidade de referencia rho_s [lb/ft^3]
    "p_s": 14.696,         # pressao de referencia p_s [psi]
    "p_ini": 5000.0,       # pressao inicial p_ini [psi]
    "c1_unit": 2.6368e-4,  # constante de unidades praticas (md, cP, psi, ft, h)
    "time_unit": "h",
    "length_unit": "ft",
    "pressure_unit": "psi",
}


def rho_of_p(p: float, res: dict) -> float:
    """Equacao de estado exponencial rho(p) = rho_s * exp(c * (p - p_s))."""
    return float(res["dens_s"] * np.exp(res["comp"] * (p - res["p_s"])))


def _make_problem_4_times() -> np.ndarray:
    return np.array([12.0, 24.0, 120.0, 240.0, 2400.0], dtype=float)


def _make_problem_5a_times() -> np.ndarray:
    """Grade nao uniforme com refinamento apos t=0 e apos troca de CC em t_s=4 s."""
    t_phase1 = np.array(
        [0.05, 0.15, 0.30, 0.50, 0.75, 1.0, 1.3, 1.6, 2.0, 2.4, 2.8, 3.2, 3.6, 4.0],
        dtype=float,
    )
    dt_after = np.concatenate(
        [
            np.array([0.04, 0.10, 0.20, 0.35, 0.55, 0.80, 1.10, 1.50, 2.00]),
            np.linspace(2.50, 16.0, 28),
        ]
    )
    return np.concatenate([t_phase1, 4.0 + dt_after])


def _make_problem_5b_times() -> np.ndarray:
    """Passos logaritmicos abrangendo 5 decadas (1e-2 a 1e3 h):
    Drawdown em (0, 100 h] e Buildup (fechamento) em (100, 1000 h].
    """
    t_p = 100.0
    t_dd = np.geomspace(1.0e-2, t_p, 25)
    t_dd[-1] = t_p
    dt_ws = np.geomspace(1.0e-2, 900.0, 25)
    dt_ws[-1] = 900.0
    return np.concatenate([t_dd, t_p + dt_ws])


def _make_problem_6_times() -> np.ndarray:
    """Grade uniforme em fast path (dt = 0.25 h, 0..20 h) para regime transiente -> PSS."""
    return np.linspace(0.25, 20.0, 80, dtype=float)


PROBLEMS = {
    "1": {
        "name": "retangulo_10x8",
        "domain_type": "gmsh",
        "file_name": "rect_10x8.geo",
        "title": "Ex. 2 (Tese Sec. 3.3a): Retangulo 10x8 u=1 no contorno [P1]",
        "phys_mode": 0,
        "K_diff": 1.0,
        "tf": 20.0,
        "ninter": 20,  # delta_t = 1.0 s -> coincide com t = 2, 4, ..., 20 s da Tabela 3.1
        "times_nonuniform": np.array(
            [0.4, 0.8, 1.4, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0,
             10.0, 12.0, 14.0, 16.0, 18.0, 20.0],
            dtype=float,
        ),
        "ng": 8,
        "bcs": {
            "bottom": ("temp", 1.0),
            "right": ("temp", 1.0),
            "top": ("temp", 1.0),
            "left": ("temp", 1.0),
        },
        "sources": [],
        "monitor_points": [(0.0, 0.0)],
        "description": "Retangulo [-5,5]x[-4,4], u_contorno = 1.0, K = 1.0, dt = 1.0 s",
    },
    "2": {
        "name": "placa_6x6",
        "domain_type": "gmsh",
        "file_name": "placa_6x6.geo",
        "title": "Ex. 1 (Tese Sec. 3.2): Placa 6x6 conducao 1D [P2]",
        "phys_mode": 0,
        "K_diff": 1.0,
        "tf": 20.0,
        "ninter": 40,  # delta_t = 0.5 s
        "times_nonuniform": np.concatenate(
            [np.geomspace(0.15, 2.0, 8), np.linspace(2.5, 20.0, 22)]
        ),
        "ng": 8,
        "bcs": {
            "left": ("temp", 300.0),
            "right": ("temp", 0.0),
            "bottom": ("flux", 0.0),
            "top": ("flux", 0.0),
        },
        "sources": [],
        "monitor_points": [(1.5, 3.0), (3.0, 3.0), (4.5, 3.0)],
        "description": "Placa [0,6]x[0,6], u(0,y)=300, u(6,y)=0, p(x,0)=p(x,6)=0, K=1.0",
    },
    "3": {
        "name": "disco_r1",
        "domain_type": "gmsh",
        "file_name": "disco_r1.geo",
        "title": "Ex. 3 (Tese Sec. 3.4): Disco R=1 choque termico [P3]",
        "phys_mode": 0,
        "K_diff": 1.0,
        "tf": 1.0,
        "ninter": 40,  # delta_t = 0.025 s
        "times_nonuniform": np.concatenate(
            [
                np.array([0.008, 0.02, 0.04, 0.07, 0.11, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]),
                0.50 + np.array([
                    0.008, 0.02, 0.04, 0.065, 0.095, 0.13, 0.17, 0.21,
                    0.25, 0.29, 0.33, 0.37, 0.41, 0.44, 0.47, 0.50,
                ]),
            ]
        ),
        "ng": 8,
        "bcs": {
            # Choque termico duplo: u = 50 para 0 < t <= 0.5 s; u = 100 para t > 0.5 s
            "boundary": ("temp", lambda t: 50.0 if t <= 0.5 + 1.0e-12 else 100.0),
        },
        "sources": [],
        "monitor_points": [(0.0, 0.0), (0.0, 0.5), (0.0, 0.8)],
        "description": "Disco R=1, u(R,t)=50 (t<=0.5) e 100 (t>0.5), K=1.0, dt=0.025 s",
    },
    "4": {
        "name": "flow2db_cap13",
        "domain_type": "exterior_well",
        "file_name": "exterior_well_p4",
        "title": "FLOW2DB Cap. 13: Poco em reservatorio infinito + QLINE [P4]",
        "phys_mode": 1,
        "reservoir": dict(FLOW2DB_RES_PROPS),
        "rw": 0.2539,
        "ne_well": 64,
        "viz_r_min": 0.5,
        "viz_r_max": 60.0,
        "viz_nr": 14,
        "viz_ntheta": 32,
        "times": _make_problem_4_times(),
        "ng": 8,
        "bcs": {
            # Fluxo volumetrico de 7.3321 ft^3/h/ft^2 referido a 14.7 psi (Q_mass ~ 457.73 lb/h/ft^2)
            "well": ("qvol", 7.3321, 14.7),
        },
        "sources": [
            {
                "name": "poco_vizinho",
                "x": 30.0,
                "y": 0.0,
                "unit": "qvol",
                "p_ref": 14.7,
                # Ativo somente no passo 1 (0 < t <= 12 h), desligado nos passos 2..5
                "rate": lambda t: 1500.0 if t <= 12.0 + 1.0e-12 else 0.0,
            }
        ],
        "monitor_points": [(2.0, 0.0), (10.0, 0.0), (-10.0, 0.0), (0.0, 15.0)],
        "description": "Poco rw=0.2539 ft + QLINE(30,0) em t<=12h, t=[12,24,120,240,2400] h",
    },
    "5a": {
        "name": "troca_cc_placa",
        "domain_type": "gmsh",
        "file_name": "placa_6x6.geo",
        "title": "Validacao troca dinamica CC (KODE 0->1): Placa 1D [P5a]",
        "phys_mode": 0,
        "K_diff": 1.0,
        "t_switch": 4.0,
        "times": _make_problem_5a_times(),
        "ng": 8,
        "bcs": {
            # 0 < t <= 4 s: Dirichlet (u=300 e u=0); t > 4 s: adiabatica (q=0, KODE=1)
            "left": lambda t: ("temp", 300.0) if t <= 4.0 + 1.0e-12 else ("flux", 0.0),
            "right": lambda t: ("temp", 0.0) if t <= 4.0 + 1.0e-12 else ("flux", 0.0),
            "bottom": ("flux", 0.0),
            "top": ("flux", 0.0),
        },
        "sources": [],
        "monitor_points": [(1.5, 3.0), (3.0, 3.0), (4.5, 3.0)],
        "description": "Placa 6x6: Dirichlet (t<=4s) -> Adiabatica q=0 (t>4s), KODE 0->1 + dt variavel",
    },
    "5b": {
        "name": "drawdown_buildup_horner",
        "domain_type": "exterior_well",
        "file_name": "exterior_well_p5b",
        "title": "Poco infinito: Drawdown + Buildup log-dt (1e-2..1e3 h) [P5b]",
        "phys_mode": 1,
        "reservoir": dict(FLOW2DB_RES_PROPS),
        "rw": 0.2539,
        "ne_well": 64,
        "viz_r_min": 0.5,
        "viz_r_max": 300.0,
        "viz_nr": 10,
        "viz_ntheta": 24,
        "t_prod": 100.0,
        "qvol_dd": 7.3321,
        "p_ref_dd": 14.7,
        "times": _make_problem_5b_times(),
        "ng": 8,
        "bcs": {
            # Drawdown em t <= 100 h (7.3321 ft^3/h/ft^2 @ 14.7 psi); Buildup (q=0) para t > 100 h
            "well": lambda t: ("qvol", 7.3321, 14.7) if t <= 100.0 + 1.0e-12 else ("qmass", 0.0),
        },
        "sources": [],
        "monitor_points": [(1.0, 0.0), (10.0, 0.0), (50.0, 0.0)],
        "description": "Drawdown (0..100 h) + Buildup (100..1000 h), passos logaritmicos (5 decadas)",
    },
    "6": {
        "name": "reservatorio_fechado_qline",
        "domain_type": "gmsh",
        "file_name": "reservatorio_500x500.geo",
        "title": "Reservatorio fechado 500x500 ft^2 com poco produtor QLINE [P6]",
        "phys_mode": 1,
        "reservoir": dict(FLOW2DB_RES_PROPS),
        "Lx": 500.0,
        "Ly": 500.0,
        "pss_start_t": 8.0,
        "times": _make_problem_6_times(),
        "ng": 8,
        "bcs": {
            "bottom": ("qmass", 0.0),
            "right": ("qmass", 0.0),
            "top": ("qmass", 0.0),
            "left": ("qmass", 0.0),
        },
        "sources": [
            {
                "name": "produtor_1",
                "x": 190.0,
                "y": 250.0,
                "unit": "qvol",
                "p_ref": FLOW2DB_RES_PROPS["p_s"],
                "rate": 600.0,  # 600 ft^3/h @ p_s -> 37456.8 lb/h
            }
        ],
        "monitor_points": [(240.0, 250.0), (315.0, 250.0), (440.0, 250.0)],
        "description": "Reservatorio fechado [0,500]^2 ft^2, produtor QLINE em (190,250), regime PSS",
    },
}


def normalize_problem_id(problem_id) -> str:
    """Normaliza o identificador do problema (int ou str) para chave de PROBLEMS."""
    if problem_id is None:
        return str(problem).strip().lower()
    pid = str(problem_id).strip().lower()
    if pid == "5":
        return "5b"
    return pid


def get_problem_config(problem_id=None, nonuniform: bool = False) -> dict:
    """Retorna o dicionario de configuracao completo para o problema selecionado."""
    pid = normalize_problem_id(problem_id)
    if pid not in PROBLEMS:
        valid = ", ".join(PROBLEMS.keys())
        raise ValueError(f"Problema invalido: '{problem_id}'. Opcoes validas: {valid}")

    cfg = dict(PROBLEMS[pid])
    cfg["problem_id"] = pid

    # Resolve vetor explicito de instantes de tempo TF(1:NINTER)
    if nonuniform and "times_nonuniform" in cfg:
        times = np.array(cfg["times_nonuniform"], dtype=float)
        cfg["nonuniform_override"] = True
    elif "times" in cfg:
        times = np.array(cfg["times"], dtype=float)
        cfg["nonuniform_override"] = False
    else:
        times = np.linspace(cfg["tf"] / cfg["ninter"], cfg["tf"], cfg["ninter"], dtype=float)
        cfg["nonuniform_override"] = False

    cfg["times"] = times
    cfg["ninter"] = int(len(times))
    cfg["tf"] = float(times[-1])
    cfg["delta_t"] = float(times[0]) if len(times) > 0 else 0.0

    # Calcula difusividade efetiva K_diff / eta no modo reservatorio
    if cfg["phys_mode"] == 1:
        res = dict(cfg["reservoir"])
        res["akvisc"] = res["c1_unit"] * res["perm"] / (res["visc"] * res["comp"])
        res["eta"] = res["akvisc"] / res["poro"]
        res["den_ini"] = rho_of_p(res["p_ini"], res)
        cfg["reservoir"] = res
        cfg["K_diff"] = res["eta"]

    return cfg


# Campos no nivel do modulo para compatibilidade com scripts legados
_default_cfg = get_problem_config(problem)
file_name = _default_cfg["file_name"]
title = _default_cfg["title"]
K_diff = _default_cfg["K_diff"]
tf = _default_cfg["tf"]
ninter = _default_cfg["ninter"]
delta_t = _default_cfg["delta_t"]
ng = _default_cfg["ng"]
bcs = _default_cfg["bcs"]
