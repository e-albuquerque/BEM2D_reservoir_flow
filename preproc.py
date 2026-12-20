"""Pre-processamento para o solver BEM 2D Transiente estendido (DCC + FLOW2DB).

Suporta:
- Dominios finitos gerados via Gmsh (.geo -> .msh) com orientacao automatica
  de normais externas;
- Dominios exteriores infinitos ao redor de pocos circulares (conectividade
  horaria -> normal externa apontando radialmente para o centro do poco) com
  geracao de malha polar auxiliar de pontos internos para mapas 2D e ParaView;
- Grade temporal variavel TF(1:NINTER);
- Troca dinamica de tipo de condicao de contorno KODE(NE, NINTER);
- Fontes/sumidouros de linha internos (QLINE);
- Modos fisicos 0 (Potencial/Calor) e 1 (Reservatorio FLOW2DB rho <-> p).
"""

import argparse
from pathlib import Path

import gmsh
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import meshio
import numpy as np
from scipy.spatial import Delaunay

from input_data import get_problem_config, rho_of_p


# ---------------------------------------------------------------------------
# Malha Gmsh (dominios finitos)
# ---------------------------------------------------------------------------

def generate_gmsh_mesh(geo_path: Path, msh_path: Path) -> None:
    """Executa a API Python do Gmsh para gerar malha 2D linear no formato MSH 2.2."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(geo_path))
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.model.mesh.generate(2)
        gmsh.write(str(msh_path))
    finally:
        gmsh.finalize()


def build_edge_to_triangle_map(triangles: np.ndarray) -> dict[tuple[int, int], tuple[int, int, int]]:
    """Mapeia cada aresta (a, b) ordenada para o triangulo (v0, v1, v2) que a contem."""
    edge_map: dict[tuple[int, int], tuple[int, int, int]] = {}
    for tri in triangles:
        v0, v1, v2 = int(tri[0]), int(tri[1]), int(tri[2])
        for a, b in ((v0, v1), (v1, v2), (v2, v0)):
            key = (min(a, b), max(a, b))
            edge_map[key] = (v0, v1, v2)
    return edge_map


def orient_boundary_elements(
    points: np.ndarray,
    line_cells: np.ndarray,
    triangles: np.ndarray,
) -> np.ndarray:
    """Garante orientacao consistente para normal externa n = (dy, -dx)/L."""
    edge_map = build_edge_to_triangle_map(triangles)
    oriented = np.empty_like(line_cells)

    for idx, (n1, n2) in enumerate(line_cells):
        a, b = int(n1), int(n2)
        key = (min(a, b), max(a, b))
        if key not in edge_map:
            raise RuntimeError(
                f"Aresta de contorno ({a}, {b}) nao pertence a nenhum triangulo do dominio."
            )
        tri = edge_map[key]
        opp_nodes = [v for v in tri if v not in key]
        if len(opp_nodes) != 1:
            raise RuntimeError(f"Triangulo degenerado {tri} adjacente a aresta {key}.")
        v_opp = opp_nodes[0]

        p1 = points[a]
        p2 = points[b]
        p_opp = points[v_opp]
        mid = 0.5 * (p1 + p2)

        dx = p2[0] - p1[0]
        dy = p2[1] - p1[1]
        dot = dy * (p_opp[0] - mid[0]) - dx * (p_opp[1] - mid[1])
        if dot > 0.0:
            oriented[idx] = (b, a)
        else:
            oriented[idx] = (a, b)

    return oriented


def extract_boundary_data(mesh: meshio.Mesh, bcs: dict) -> tuple:
    """Extrai elementos de contorno, grupos fisicos e triangulos da malha Gmsh."""
    points = mesh.points[:, :2].copy()

    line_blocks = []
    line_phys_blocks = []
    tri_blocks = []

    line_phys_all = mesh.cell_data_dict.get("gmsh:physical", {}).get("line", [])
    line_offset = 0

    for cell_block in mesh.cells:
        if cell_block.type == "line":
            n_cells = len(cell_block.data)
            line_blocks.append(cell_block.data.astype(int))
            if len(line_phys_all) >= line_offset + n_cells:
                line_phys_blocks.append(line_phys_all[line_offset : line_offset + n_cells])
            line_offset += n_cells
        elif cell_block.type == "triangle":
            tri_blocks.append(cell_block.data.astype(int))

    if not line_blocks:
        raise RuntimeError("Nenhum elemento linear de contorno ('line') encontrado na malha.")
    if not tri_blocks:
        raise RuntimeError("Nenhum triangulo ('triangle') encontrado na malha.")

    lines = np.vstack(line_blocks)
    triangles = np.vstack(tri_blocks)

    if len(line_phys_blocks) != len(line_blocks):
        raise RuntimeError("Malha sem tags fisicas ('gmsh:physical') para curvas de contorno.")
    line_phys_tags = np.concatenate(line_phys_blocks)

    tag_to_name = {
        int(tag_info[0]): name
        for name, tag_info in mesh.field_data.items()
        if int(tag_info[1]) == 1
    }

    elem_names = []
    for tag in line_phys_tags:
        name = tag_to_name.get(int(tag))
        if name is None or name not in bcs:
            raise RuntimeError(
                f"Tag fisica {tag} ('{name}') nao encontrada em bcs ({list(bcs.keys())})."
            )
        elem_names.append(name)

    oriented_lines = orient_boundary_elements(points, lines, triangles)
    return points, oriented_lines, triangles, elem_names


def build_compact_numbering(
    points: np.ndarray,
    oriented_lines: np.ndarray,
    triangles: np.ndarray,
) -> tuple:
    """Renumera nos de contorno (1..NN) e extrai nos internos estritos (1..NPI)."""
    boundary_orig_ids = np.unique(oriented_lines.ravel())
    orig_to_boundary_idx = {int(orig): i + 1 for i, orig in enumerate(boundary_orig_ids)}

    boundary_coords = points[boundary_orig_ids]
    conec = np.array(
        [[orig_to_boundary_idx[int(a)], orig_to_boundary_idx[int(b)]] for a, b in oriented_lines],
        dtype=int,
    )

    domain_orig_ids = np.unique(triangles.ravel())
    boundary_set = set(int(i) for i in boundary_orig_ids)
    internal_orig_ids = np.array(
        [int(idx) for idx in domain_orig_ids if int(idx) not in boundary_set],
        dtype=int,
    )
    internal_coords = points[internal_orig_ids] if len(internal_orig_ids) > 0 else np.zeros((0, 2))
    return boundary_coords, conec, internal_coords


# ---------------------------------------------------------------------------
# Malha exterior para poco circular em reservatorio infinito
# ---------------------------------------------------------------------------

def build_exterior_well_mesh(
    rw: float,
    ne_well: int,
    viz_r_min: float,
    viz_r_max: float,
    viz_nr: int,
    viz_ntheta: int,
    monitor_points: list[tuple[float, float]],
    sources: list[dict],
) -> tuple:
    """Gera discretizacao no sentido horario da parede de um poco circular
    (normal externa apontando radialmente para o centro do poco) mais uma
    grade polar auxiliar de pontos internos e triangulacao para mapas/ParaView.
    """
    # Nos do contorno em sentido horario a partir de (0, +rw), como no FLOW2DB.FOR
    angles = 0.5 * np.pi - 2.0 * np.pi * np.arange(ne_well, dtype=float) / ne_well
    boundary_coords = np.column_stack([rw * np.cos(angles), rw * np.sin(angles)])
    conec = np.array(
        [[k + 1, ((k + 1) % ne_well) + 1] for k in range(ne_well)],
        dtype=int,
    )
    elem_names = ["well"] * ne_well

    # Grade polar logaritmica de pontos internos para campo de pressao e VTK
    radii = np.geomspace(max(viz_r_min, 1.5 * rw), viz_r_max, viz_nr)
    theta_ring = np.linspace(0.0, 2.0 * np.pi, viz_ntheta, endpoint=False)

    int_list = []
    # Primeiro incluir os pontos de monitoramento exatos
    for mx, my in monitor_points:
        if np.hypot(mx, my) > rw * 1.05:
            int_list.append((float(mx), float(my)))

    # Aneis polares evitando coincidencia com pontos de monitoramento ou fontes QLINE
    src_xy = [(float(s["x"]), float(s["y"])) for s in sources]
    for r in radii:
        for th in theta_ring:
            x = float(r * np.cos(th))
            y = float(r * np.sin(th))
            too_close_src = any(np.hypot(x - sx, y - sy) < 1.5 for sx, sy in src_xy)
            if too_close_src:
                continue
            too_close_mon = any(np.hypot(x - mx, y - my) < 0.05 * r for mx, my in monitor_points)
            if too_close_mon:
                continue
            int_list.append((x, y))

    internal_coords = np.array(int_list, dtype=float) if int_list else np.zeros((0, 2), dtype=float)

    # Triangulacao Delaunay da coroa circular (contorno + pontos internos) para mapas e VTK
    all_points = np.vstack([boundary_coords, internal_coords]) if len(internal_coords) > 0 else boundary_coords.copy()
    tri = Delaunay(all_points)
    simplices = tri.simplices
    # Remove triangulos cujo baricentro cai dentro do furo do poco (r < rw * 0.999)
    centroids = all_points[simplices].mean(axis=1)
    r_cent = np.hypot(centroids[:, 0], centroids[:, 1])
    triangles = simplices[r_cent >= rw * 0.999].astype(int)

    return all_points, triangles, boundary_coords, conec, internal_coords, elem_names


# ---------------------------------------------------------------------------
# Avaliacao de CCs dinamicas KODE(NE, NINTER) e fontes QLINE
# ---------------------------------------------------------------------------

def _parse_bc_entry(entry, phys_mode: int, res: dict | None) -> tuple[int, float]:
    """Converte uma especificacao de CC em (kode, valor_para_solver)."""
    bc_type = str(entry[0]).strip().lower()
    if bc_type in ("temp", "u", "dirichlet", "pres", "pressure", "p", "0"):
        return 0, float(entry[1])
    if bc_type in ("flux", "du_dn", "neumann", "qmass", "1"):
        return 1, float(entry[1])
    if bc_type == "qvol":
        if phys_mode != 1 or res is None:
            raise ValueError("Tipo de CC 'qvol' so e valido no modo reservatorio (phys_mode=1).")
        q_vol = float(entry[1])
        p_ref = float(entry[2]) if len(entry) >= 3 else float(res["p_s"])
        q_mass = q_vol * rho_of_p(p_ref, res)
        return 1, q_mass
    raise ValueError(f"Tipo de condicao de contorno desconhecido: {bc_type}")


def evaluate_bc_matrix(
    elem_names: list[str],
    bcs: dict,
    times: np.ndarray,
    phys_mode: int,
    res: dict | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Monta matrizes KODE(NE, NINTER) e VAL(NE, NINTER) com suporte a troca dinamica de CC."""
    ne = len(elem_names)
    ninter = len(times)
    kode = np.zeros((ne, ninter), dtype=int)
    vals = np.zeros((ne, ninter), dtype=float)

    for i, name in enumerate(elem_names):
        spec = bcs[name]
        if callable(spec):
            # Callable dinamico: spec(t) -> (bc_type, val[, p_ref])
            for k, t in enumerate(times):
                entry = spec(float(t))
                kd, val = _parse_bc_entry(entry, phys_mode, res)
                kode[i, k] = kd
                vals[i, k] = val
        else:
            bc_type = spec[0]
            bc_val_spec = spec[1]
            p_ref = spec[2] if len(spec) >= 3 else None
            if callable(bc_val_spec):
                for k, t in enumerate(times):
                    v_t = float(bc_val_spec(float(t)))
                    entry = (bc_type, v_t) if p_ref is None else (bc_type, v_t, p_ref)
                    kd, val = _parse_bc_entry(entry, phys_mode, res)
                    kode[i, k] = kd
                    vals[i, k] = val
            else:
                kd, val = _parse_bc_entry(spec, phys_mode, res)
                kode[i, :] = kd
                vals[i, :] = val

    return kode, vals


def evaluate_sources(
    sources: list[dict],
    times: np.ndarray,
    phys_mode: int,
    res: dict | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Avalia coordenadas (NSRC, 2) e vazoes/forcantes QSRC(NSRC, NINTER)."""
    nsrc = len(sources)
    ninter = len(times)
    if nsrc == 0:
        return np.zeros((0, 2), dtype=float), np.zeros((0, ninter), dtype=float)

    coords = np.zeros((nsrc, 2), dtype=float)
    qsrc = np.zeros((nsrc, ninter), dtype=float)

    for s_idx, src in enumerate(sources):
        coords[s_idx, 0] = float(src["x"])
        coords[s_idx, 1] = float(src["y"])
        unit = str(src.get("unit", "qmass" if phys_mode == 1 else "raw")).strip().lower()
        rate_spec = src["rate"]
        p_ref = float(src.get("p_ref", res["p_s"] if res is not None else 0.0))

        for k, t in enumerate(times):
            raw_val = float(rate_spec(float(t))) if callable(rate_spec) else float(rate_spec)
            if phys_mode == 1 and unit == "qvol":
                qsrc[s_idx, k] = raw_val * rho_of_p(p_ref, res)
            else:
                qsrc[s_idx, k] = raw_val

    return coords, qsrc


# ---------------------------------------------------------------------------
# Escrita de dcc_modern.dat e visualizacao da geometria
# ---------------------------------------------------------------------------

def write_solver_input(
    dat_path: Path,
    cfg: dict,
    boundary_coords: np.ndarray,
    conec: np.ndarray,
    kode: np.ndarray,
    vals: np.ndarray,
    src_coords: np.ndarray,
    qsrc: np.ndarray,
    internal_coords: np.ndarray,
) -> None:
    """Escreve dcc_modern.dat no formato estendido lido por io_mod.f90 (INPUT_DIFF)."""
    nn = len(boundary_coords)
    ne = len(conec)
    times = cfg["times"]
    ninter = len(times)
    npi = len(internal_coords)
    ng = int(cfg["ng"])
    phys_mode = int(cfg["phys_mode"])
    nsrc = len(src_coords)

    with dat_path.open("w", encoding="utf-8") as f:
        f.write(f"{cfg['title'][:80]}\n")
        f.write(f"{ne:6d} {nn:6d} {ninter:6d} {npi:6d} {ng:4d} {phys_mode:2d} {nsrc:4d}\n")

        if phys_mode == 0:
            f.write(f"{cfg['K_diff']:20.12e}\n")
        else:
            res = cfg["reservoir"]
            f.write(
                f"{res['perm']:18.10e} {res['poro']:18.10e} {res['thick']:18.10e} "
                f"{res['comp']:18.10e} {res['visc']:18.10e} {res['dens_s']:18.10e} "
                f"{res['p_s']:18.10e} {res['p_ini']:18.10e} {res['c1_unit']:18.10e}\n"
            )

        # Vetor explicito de instantes TF(1:NINTER)
        f.write(" ".join(f"{t:23.15e}" for t in times) + "\n")

        # Coordenadas dos nos geometricos do contorno (1..NN)
        for idx, (x, y) in enumerate(boundary_coords, start=1):
            f.write(f"{idx:6d} {x:20.12e} {y:20.12e}\n")

        # Conectividade dos elementos de contorno (1..NE)
        for idx, (n1, n2) in enumerate(conec, start=1):
            f.write(f"{idx:6d} {n1:6d} {n2:6d}\n")

        # Matriz dinamica KODE(NE, NINTER)
        for row in kode:
            f.write(" ".join(f"{int(kd):2d}" for kd in row) + "\n")

        # Matriz de valores prescritos BCVAL(NE, NINTER)
        for row in vals:
            f.write(" ".join(f"{v:20.12e}" for v in row) + "\n")

        # Fontes / sumidouros de linha internos (QLINE)
        for idx in range(nsrc):
            f.write(f"{idx + 1:6d} {src_coords[idx, 0]:20.12e} {src_coords[idx, 1]:20.12e}\n")
            f.write(" ".join(f"{q:20.12e}" for q in qsrc[idx]) + "\n")

        # Pontos internos (1..NPI)
        for idx, (x, y) in enumerate(internal_coords, start=1):
            f.write(f"{idx:6d} {x:20.12e} {y:20.12e}\n")


def plot_geometry(
    out_png: Path,
    cfg: dict,
    points: np.ndarray,
    triangles: np.ndarray,
    boundary_coords: np.ndarray,
    conec: np.ndarray,
    kode: np.ndarray,
    internal_coords: np.ndarray,
    src_coords: np.ndarray,
    monitor_points: list[tuple[float, float]],
) -> None:
    """Plota malha, CCs (incluindo destaque para troca dinamica), normais, fontes e pontos."""
    is_exterior = cfg["domain_type"] == "exterior_well"

    if is_exterior:
        fig, (ax_zoom, ax_full) = plt.subplots(1, 2, figsize=(13.5, 6.2))
        axes_to_draw = [(ax_zoom, True), (ax_full, False)]
    else:
        fig, ax_single = plt.subplots(figsize=(9.0, 7.0))
        axes_to_draw = [(ax_single, False)]

    triang = mtri.Triangulation(points[:, 0], points[:, 1], triangles)

    for ax, zoom_well in axes_to_draw:
        ax.triplot(triang, color="#cccccc", linewidth=0.55, alpha=0.75, zorder=1, label="Malha auxiliar")

        if zoom_well:
            rw = float(cfg["rw"])
            scale = 2.6 * rw
            normal_len = 0.22 * rw
        else:
            xmin, ymin = points.min(axis=0)
            xmax, ymax = points.max(axis=0)
            scale = max(xmax - xmin, ymax - ymin)
            normal_len = 0.045 * scale

        dir_lbl = neu_lbl = dyn_lbl = False
        normal_x, normal_y, normal_u, normal_v = [], [], [], []
        stride = max(1, len(conec) // 32) if zoom_well else 1

        for idx, ((n1, n2), kd_row) in enumerate(zip(conec, kode)):
            p1 = boundary_coords[n1 - 1]
            p2 = boundary_coords[n2 - 1]
            dx = p2[0] - p1[0]
            dy = p2[1] - p1[1]
            seg_len = np.hypot(dx, dy)
            mid = 0.5 * (p1 + p2)

            if idx % stride == 0:
                normal_x.append(mid[0])
                normal_y.append(mid[1])
                normal_u.append(normal_len * dy / seg_len)
                normal_v.append(-normal_len * dx / seg_len)

            is_dyn = np.any(kd_row != kd_row[0])
            if is_dyn:
                lbl = "CC dinamica (Dirichlet <-> Neumann)" if not dyn_lbl else None
                dyn_lbl = True
                color = "#9467bd"
            elif kd_row[0] == 0:
                lbl = "Dirichlet ($u$ ou $p$ prescrito)" if not dir_lbl else None
                dir_lbl = True
                color = "#d62728"
            else:
                lbl = "Neumann (fluxo prescrito)" if not neu_lbl else None
                neu_lbl = True
                color = "#1f77b4"
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=color, linewidth=2.3, zorder=3, label=lbl)

        if not is_exterior or zoom_well:
            ax.quiver(
                normal_x,
                normal_y,
                normal_u,
                normal_v,
                angles="xy",
                scale_units="xy",
                scale=1.0,
                color="#222222",
                width=0.004 if zoom_well else 0.003,
                headwidth=3.5,
                zorder=4,
                label="Normais externas ao dominio",
            )

        if len(internal_coords) > 0 and not zoom_well:
            ax.scatter(
                internal_coords[:, 0],
                internal_coords[:, 1],
                s=12,
                color="#2ca02c",
                alpha=0.75,
                zorder=5,
                label=f"Pontos internos ({len(internal_coords)})",
            )

        if len(src_coords) > 0 and not zoom_well:
            ax.scatter(
                src_coords[:, 0],
                src_coords[:, 1],
                s=110,
                marker="D",
                color="#e377c2",
                edgecolors="black",
                linewidths=0.9,
                zorder=7,
                label=f"Poco interno QLINE ({len(src_coords)})",
            )

        if monitor_points and not zoom_well:
            mx = [p[0] for p in monitor_points]
            my = [p[1] for p in monitor_points]
            ax.scatter(
                mx,
                my,
                s=90,
                marker="*",
                color="#ff7f0e",
                edgecolors="black",
                linewidths=0.7,
                zorder=6,
                label="Pontos de validacao",
            )

        ax.set_aspect("equal")
        if zoom_well:
            lim = 1.6 * float(cfg["rw"])
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_title(f"Zoom na parede do poco ($r_w = {cfg['rw']}$ ft, NE={len(conec)})")
        else:
            xmin, ymin = points.min(axis=0)
            xmax, ymax = points.max(axis=0)
            pad = 0.10 * max(xmax - xmin, ymax - ymin)
            ax.set_xlim(xmin - pad, xmax + pad)
            ax.set_ylim(ymin - pad, ymax + pad)
            ax.set_title(
                f"Dominio completo (NE={len(conec)}, NPI={len(internal_coords)}, NSRC={len(src_coords)})"
            )

        unit = cfg.get("reservoir", {}).get("length_unit", "")
        u_sfx = f" ({unit})" if unit else ""
        ax.set_xlabel(f"$x${u_sfx}")
        ax.set_ylabel(f"$y${u_sfx}")
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.legend(loc="best", fontsize=8.0, framealpha=0.92)

    fig.suptitle(cfg["title"], fontsize=11.5, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(out_png, dpi=200)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Pre-processamento BEM 2D -> dcc_modern.dat")
    parser.add_argument(
        "--problem",
        type=str,
        default=None,
        help="Identificador do problema (1, 2, 3, 4, 5a, 5b, 6)",
    )
    parser.add_argument(
        "--nonuniform",
        action="store_true",
        help="Usa grade temporal nao uniforme nos benchmarks 1, 2 ou 3",
    )
    parser.add_argument(
        "--ne",
        type=int,
        default=None,
        help="Sobrescreve NE no contorno do poco (problemas exteriores 4 e 5b)",
    )
    parser.add_argument(
        "--no-src",
        action="store_true",
        help="Desativa fontes/sumidouros QLINE (util para comparar P4 sem historico do vizinho)",
    )
    args = parser.parse_args()

    work_dir = Path(__file__).resolve().parent
    cfg = get_problem_config(args.problem, nonuniform=args.nonuniform)
    if args.ne is not None and cfg["domain_type"] == "exterior_well":
        cfg["ne_well"] = int(args.ne)
    if args.no_src:
        cfg["sources"] = []

    dat_path = work_dir / "dcc_modern.dat"
    png_path = work_dir / "geometry.png"

    print(f"[preproc] Problema {cfg['problem_id']}: {cfg['description']}")

    if cfg["domain_type"] == "gmsh":
        geo_path = work_dir / cfg["file_name"]
        msh_path = geo_path.with_suffix(".msh")
        print(f"[preproc] Gerando malha Gmsh a partir de {geo_path.name} -> {msh_path.name}...")
        generate_gmsh_mesh(geo_path, msh_path)

        mesh = meshio.read(msh_path)
        points, oriented_lines, triangles, elem_names = extract_boundary_data(mesh, cfg["bcs"])
        boundary_coords, conec, internal_coords = build_compact_numbering(
            points, oriented_lines, triangles
        )
    elif cfg["domain_type"] == "exterior_well":
        print(
            f"[preproc] Gerando malha exterior do poco (rw={cfg['rw']}, NE={cfg['ne_well']})..."
        )
        points, triangles, boundary_coords, conec, internal_coords, elem_names = (
            build_exterior_well_mesh(
                rw=float(cfg["rw"]),
                ne_well=int(cfg["ne_well"]),
                viz_r_min=float(cfg["viz_r_min"]),
                viz_r_max=float(cfg["viz_r_max"]),
                viz_nr=int(cfg["viz_nr"]),
                viz_ntheta=int(cfg["viz_ntheta"]),
                monitor_points=cfg["monitor_points"],
                sources=cfg["sources"],
            )
        )
        # Salva malha auxiliar exterior para posproc.py (mapas 2D e ParaView VTK)
        np.savez(
            work_dir / f"{cfg['file_name']}_mesh.npz",
            points=points,
            triangles=triangles,
            boundary_coords=boundary_coords,
            conec=conec,
            internal_coords=internal_coords,
        )
    else:
        raise ValueError(f"domain_type desconhecido: {cfg['domain_type']}")

    res = cfg.get("reservoir")
    kode, vals = evaluate_bc_matrix(elem_names, cfg["bcs"], cfg["times"], cfg["phys_mode"], res)
    src_coords, qsrc = evaluate_sources(cfg["sources"], cfg["times"], cfg["phys_mode"], res)

    write_solver_input(
        dat_path=dat_path,
        cfg=cfg,
        boundary_coords=boundary_coords,
        conec=conec,
        kode=kode,
        vals=vals,
        src_coords=src_coords,
        qsrc=qsrc,
        internal_coords=internal_coords,
    )

    plot_geometry(
        out_png=png_path,
        cfg=cfg,
        points=points,
        triangles=triangles,
        boundary_coords=boundary_coords,
        conec=conec,
        kode=kode,
        internal_coords=internal_coords,
        src_coords=src_coords,
        monitor_points=cfg["monitor_points"],
    )

    dt_arr = np.diff(np.concatenate([[0.0], cfg["times"]]))
    dt_desc = (
        f"dt={dt_arr[0]:.4g} (uniforme)"
        if np.allclose(dt_arr, dt_arr[0], rtol=1e-10)
        else f"dt=[{dt_arr.min():.3g}..{dt_arr.max():.3g}] (variavel)"
    )
    print(
        f"[preproc] Concluido: PHYS_MODE={cfg['phys_mode']}, NE={len(conec)}, "
        f"NN={len(boundary_coords)}, NPI={len(internal_coords)}, NSRC={len(src_coords)}, "
        f"NINTER={cfg['ninter']}, {dt_desc}"
    )
    print(f"[preproc] Arquivos gerados: {dat_path.name}, {png_path.name}")


if __name__ == "__main__":
    main()
