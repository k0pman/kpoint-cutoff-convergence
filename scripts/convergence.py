#!/usr/bin/env python3
"""
Universal plane-wave cutoff and k-point convergence driver for CASTEP.

Subcommands
-----------
  setup     Generate <seed>.cell + <seed>.param for every sweep point.
  run       Execute CASTEP for every generated job (serial or MPI, N parallel).
  collect   Parse every <seed>.castep into results.csv.
  analyze   Compute DeltaE/atom against the reference and recommend settings.
  plot      Draw publication-quality convergence curves (PNG + PDF).
  all       setup -> run -> collect -> analyze -> plot.

The geometry is held fixed for every point (single-point / Energy task). This is
deliberate: re-relaxing at each parameter mixes relaxation error into the
convergence signal. Relax once at tight settings, then run this tool.

Only the Python standard library is required. PyYAML is used if a .yaml/.yml
config is supplied; matplotlib is used only by `plot`.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import re
import shlex
import subprocess
import sys
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #

DEFAULTS: Dict[str, Any] = {
    "structure": None,          # .cell (native) | .cif (needs ASE) | .xsd (export first)
    "workdir": "convergence",
    "castep_command": "castep.serial",
    "functional": "PBE",
    "task": "Energy",
    "spin_polarized": False,
    "elec_energy_tol": 1.0e-6,
    "max_scf_cycles": 200,
    "extra_param": {},          # raw CASTEP param keywords, e.g. smearing_width
    "cutoff": {
        "values": [400, 500, 600, 700, 800, 900, 1000],
        "fixed_kpoints": [6, 6, 6],
    },
    "kpoints": {
        "mode": "grid",         # grid | spacing
        "values": [[2, 2, 2], [3, 3, 3], [4, 4, 4], [5, 5, 5], [6, 6, 6], [8, 8, 8]],
        "fixed_cutoff": 900,
        # for mode=spacing: values are k-point separations in 1/Angstrom
    },
    "tolerance_mev_per_atom": 1.0,
    "run": {"parallel_jobs": 1, "timeout_seconds": 0},
    "reference": {"cutoff": "max", "kpoints": "densest"},
}


def deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = dict(base)
    for key, val in override.items():
        if isinstance(val, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], val)
        else:
            out[key] = val
    return out


def load_config(path: str) -> Dict[str, Any]:
    p = Path(path)
    text = p.read_text(encoding="utf-8")
    if p.suffix.lower() in (".yaml", ".yml"):
        try:
            import yaml  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise SystemExit(
                "PyYAML is required for YAML configs. "
                "Install it (pip install pyyaml) or use a JSON config."
            ) from exc
        data = yaml.safe_load(text)
    else:
        data = json.loads(text)
    if not isinstance(data, dict):
        raise SystemExit("Config root must be a mapping/object.")
    cfg = deep_merge(DEFAULTS, data)
    # Resolve relative paths against the config file, not the process CWD.
    base = p.resolve().parent
    for key in ("structure", "workdir"):
        val = cfg.get(key)
        if val and not Path(str(val)).is_absolute():
            cfg[key] = str((base / str(val)).resolve())
    return cfg


# --------------------------------------------------------------------------- #
# Structure I/O
# --------------------------------------------------------------------------- #

@dataclass
class Structure:
    lattice: List[List[float]]                 # rows = a, b, c vectors (Angstrom)
    atoms: List[Tuple[str, List[float]]]       # (element, fractional xyz)
    species_pot: Dict[str, str] = field(default_factory=dict)


def _floats(tokens: Sequence[str]) -> Optional[List[float]]:
    try:
        return [float(t) for t in tokens]
    except ValueError:
        return None


def _lattice_from_abc(a: float, b: float, c: float,
                      alpha: float, beta: float, gamma: float) -> List[List[float]]:
    al, be, ga = map(math.radians, (alpha, beta, gamma))
    va = [a, 0.0, 0.0]
    vb = [b * math.cos(ga), b * math.sin(ga), 0.0]
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz2 = c * c - cx * cx - cy * cy
    cz = math.sqrt(max(cz2, 0.0))
    vc = [cx, cy, cz]
    return [va, vb, vc]


def _frac_to_cart(lattice: List[List[float]], frac: Sequence[float]) -> List[float]:
    return [sum(frac[k] * lattice[k][i] for k in range(3)) for i in range(3)]


def _cart_to_frac(lattice: List[List[float]], cart: Sequence[float]) -> List[float]:
    # Solve lattice^T * f = cart
    a, b, c = lattice
    m = [
        [a[0], b[0], c[0]],
        [a[1], b[1], c[1]],
        [a[2], b[2], c[2]],
    ]
    det = (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )
    if abs(det) < 1e-12:
        raise ValueError("Singular lattice matrix.")
    inv = [
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) / det,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / det,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / det,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) / det,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / det,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) / det,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) / det,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) / det,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / det,
        ],
    ]
    return [sum(inv[i][j] * cart[j] for j in range(3)) for i in range(3)]


def _read_blocks(path: Path) -> Dict[str, List[str]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    blocks: Dict[str, List[str]] = {}
    i = 0
    while i < len(lines):
        stripped = lines[i].strip()
        if stripped.lower().startswith("%block"):
            name = stripped.split(maxsplit=1)[1].strip().upper()
            content: List[str] = []
            i += 1
            while i < len(lines) and not lines[i].strip().lower().startswith("%endblock"):
                raw = lines[i].strip()
                if raw and not raw.startswith("#") and not raw.startswith("!"):
                    content.append(raw)
                i += 1
            blocks[name] = content
        i += 1
    return blocks


def read_cell(path: Path) -> Structure:
    blocks = _read_blocks(path)

    lattice: Optional[List[List[float]]] = None
    if "LATTICE_CART" in blocks:
        vecs: List[List[float]] = []
        for raw in blocks["LATTICE_CART"]:
            vals = _floats(raw.split())
            if vals and len(vals) >= 3:
                vecs.append(vals[:3])
        if len(vecs) < 3:
            raise ValueError(f"{path}: LATTICE_CART needs 3 vectors.")
        lattice = vecs[:3]
    elif "LATTICE_ABC" in blocks:
        vals = _floats(blocks["LATTICE_ABC"][0].split())
        if not vals or len(vals) < 6:
            raise ValueError(f"{path}: LATTICE_ABC needs a b c alpha beta gamma.")
        lattice = _lattice_from_abc(*vals[:6])
    else:
        raise ValueError(f"{path}: no LATTICE_CART or LATTICE_ABC block.")

    atoms: List[Tuple[str, List[float]]] = []
    if "POSITIONS_FRAC" in blocks:
        for raw in blocks["POSITIONS_FRAC"]:
            tok = raw.split()
            if len(tok) < 4:
                continue
            vals = _floats(tok[1:4])
            if vals:
                atoms.append((tok[0], vals))
    elif "POSITIONS_ABS" in blocks:
        for raw in blocks["POSITIONS_ABS"]:
            tok = raw.split()
            if len(tok) < 4:
                continue
            vals = _floats(tok[1:4])
            if vals:
                atoms.append((tok[0], _cart_to_frac(lattice, vals)))
    else:
        raise ValueError(f"{path}: no POSITIONS_FRAC or POSITIONS_ABS block.")

    species_pot: Dict[str, str] = {}
    if "SPECIES_POT" in blocks:
        for raw in blocks["SPECIES_POT"]:
            tok = raw.split()
            if len(tok) >= 2:
                species_pot[tok[0]] = tok[1]

    return Structure(lattice=lattice, atoms=atoms, species_pot=species_pot)


# --------------------------------------------------------------------------- #
# CIF (native, no ASE required)
# --------------------------------------------------------------------------- #

ELEMENTS = {
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si",
    "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni",
    "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb",
    "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np",
    "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg",
    "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
}


def _cif_num(value: str) -> float:
    """Parse a CIF number: decimals, 1/3 fractions, and 0.1234(5) uncertainties."""
    v = value.strip().strip("'\"")
    v = re.sub(r"\([^)]*\)$", "", v)   # drop standard uncertainty suffix
    if "/" in v:
        num, den = v.split("/", 1)
        return float(num) / float(den)
    try:
        return float(v)
    except ValueError:
        m = re.match(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", v)
        if not m:
            raise ValueError(f"Not a CIF number: {value!r}")
        return float(m.group(0))


def _cif_frac(value: str) -> float:
    """Parse a simple CIF fraction or decimal (e.g. 1/2, -0.25, 2)."""
    v = value.strip().replace("−", "-")
    if "/" in v:
        num, den = v.split("/", 1)
        return float(num) / float(den)
    return float(v)


def _cif_tokens(text: str) -> List[str]:
    """Tokenise CIF text: handles quotes, comments and ';' text fields."""
    tokens: List[str] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            tokens.append("\n".join(buf))
            i += 1
            continue
        # strip a '#' comment that is outside quotes
        out: List[str] = []
        quote: Optional[str] = None
        for ch in line:
            if quote:
                out.append(ch)
                if ch == quote:
                    quote = None
            elif ch in ("'", '"'):
                quote = ch
                out.append(ch)
            elif ch == "#":
                break
            else:
                out.append(ch)
        cleaned = "".join(out).strip()
        if cleaned:
            for m in re.finditer(r"'[^']*'|\"[^\"]*\"|\S+", cleaned):
                tok = m.group(0)
                if len(tok) >= 2 and tok[0] in ("'", '"') and tok[-1] == tok[0]:
                    tok = tok[1:-1]
                tokens.append(tok)
        i += 1
    return tokens


def _parse_cif_blocks(tokens: List[str]) -> List[Dict[str, Any]]:
    blocks: List[Dict[str, Any]] = []
    cur: Optional[Dict[str, Any]] = None
    i = 0
    n = len(tokens)
    while i < n:
        tok = tokens[i]
        low = tok.lower()
        if low.startswith("data_"):
            cur = {"name": tok[5:], "tags": {}, "loops": []}
            blocks.append(cur)
            i += 1
            continue
        if cur is None:
            cur = {"name": "", "tags": {}, "loops": []}
            blocks.append(cur)
        if low == "loop_":
            i += 1
            headers: List[str] = []
            while i < n and tokens[i].startswith("_"):
                headers.append(tokens[i].lower())
                i += 1
            values: List[str] = []
            while i < n:
                t = tokens[i]
                tl = t.lower()
                if t.startswith("_") or tl in ("loop_", "stop_", "global_") or tl.startswith("data_"):
                    break
                values.append(t)
                i += 1
            ncols = max(1, len(headers))
            rows = [values[k:k + ncols] for k in range(0, len(values), ncols)]
            cur["loops"].append({"headers": headers, "rows": rows})
            continue
        if tok.startswith("_"):
            if i + 1 < n and not tokens[i + 1].startswith("_"):
                cur["tags"][low] = tokens[i + 1]
                i += 2
            else:
                i += 1
            continue
        i += 1
    return blocks


def _cif_column(block: Dict[str, Any], *names: str) -> Optional[List[str]]:
    """Return a column from the first loop containing any of the tags."""
    for loop in block["loops"]:
        headers = loop["headers"]
        for name in names:
            if name in headers:
                idx = headers.index(name)
                return [row[idx] if idx < len(row) else "?" for row in loop["rows"]]
    for name in names:
        if name in block["tags"]:
            return [block["tags"][name]]
    return None


def _cif_element(symbol: str, label: str) -> str:
    raw = symbol if symbol and symbol not in ("?", ".") else label
    raw = raw.strip().strip("'\"")
    letters = re.match(r"[A-Za-z]+", raw)
    if not letters:
        raise ValueError(f"Cannot determine element from {raw!r}")
    sym = letters.group(0)
    if len(sym) >= 2 and sym[0].upper() + sym[1].lower() in ELEMENTS:
        return sym[0].upper() + sym[1].lower()
    if sym[0].upper() in ELEMENTS:
        return sym[0].upper()
    return sym[:2].capitalize()


def _parse_symop(op: str) -> List[List[float]]:
    """Parse 'x,y,z' / '-x+1/2,y,z' into 3 linear rows [cx, cy, cz, const]."""
    parts = op.replace(" ", "").replace("−", "-").lower().split(",")
    if len(parts) != 3:
        raise ValueError(f"Bad symmetry operation: {op!r}")
    rows: List[List[float]] = []
    for part in parts:
        vec = [0.0, 0.0, 0.0, 0.0]
        for term in re.findall(r"[+-]?[^+-]+", part):
            if not term:
                continue
            sign = -1.0 if term.startswith("-") else 1.0
            body = term.lstrip("+-")
            if not body:
                continue
            var = next((v for v in ("x", "y", "z") if v in body), None)
            if var is not None:
                idx = "xyz".index(var)
                coeff = body.replace(var, "").replace("*", "")
                c = 1.0 if coeff in ("", "+") else (-1.0 if coeff == "-" else _cif_frac(coeff))
                vec[idx] += sign * c
            else:
                vec[3] += sign * _cif_frac(body)
        rows.append(vec)
    return rows


def _apply_symop(rows: List[List[float]], frac: Sequence[float]) -> List[float]:
    return [
        r[0] * frac[0] + r[1] * frac[1] + r[2] * frac[2] + r[3]
        for r in rows
    ]


def read_cif(path: Path) -> Structure:
    """Read any CIF: cell, symmetry expansion of the asymmetric unit, all sites."""
    tokens = _cif_tokens(path.read_text(encoding="utf-8", errors="replace"))
    blocks = _parse_cif_blocks(tokens)

    candidates = [
        b for b in blocks
        if "_cell_length_a" in b["tags"] and _cif_column(b, "_atom_site_fract_x") is not None
    ]
    if not candidates:
        raise ValueError(f"{path}: no CIF data block with a cell and fractional atom sites.")
    if len(candidates) > 1:
        print(
            f"[convergence] {path.name}: {len(candidates)} structures found; using "
            f"the first block {candidates[0]['name']!r}.",
            file=sys.stderr,
        )
    block = candidates[0]
    tags = block["tags"]

    a = _cif_num(tags["_cell_length_a"])
    b = _cif_num(tags["_cell_length_b"])
    c = _cif_num(tags["_cell_length_c"])
    alpha = _cif_num(tags.get("_cell_angle_alpha", "90"))
    beta = _cif_num(tags.get("_cell_angle_beta", "90"))
    gamma = _cif_num(tags.get("_cell_angle_gamma", "90"))
    lattice = _lattice_from_abc(a, b, c, alpha, beta, gamma)

    asym: List[Tuple[str, List[float]]] = []
    symbols = _cif_column(block, "_atom_site_type_symbol") or []
    labels = _cif_column(block, "_atom_site_label") or []
    xs = _cif_column(block, "_atom_site_fract_x") or []
    ys = _cif_column(block, "_atom_site_fract_y") or []
    zs = _cif_column(block, "_atom_site_fract_z") or []
    occs = _cif_column(block, "_atom_site_occupancy") or []
    # cartesian fallback
    cxs = _cif_column(block, "_atom_site_cartn_x") or []
    cys = _cif_column(block, "_atom_site_cartn_y") or []
    czs = _cif_column(block, "_atom_site_cartn_z") or []

    n_rows = max(len(xs), len(cxs))
    partial_seen = False
    for i in range(n_rows):
        symbol = symbols[i] if i < len(symbols) else ""
        label = labels[i] if i < len(labels) else ""
        if not symbol and not label:
            continue
        try:
            element = _cif_element(symbol, label)
            if i < len(xs) and xs[i] not in ("?", "."):
                frac = [_cif_num(xs[i]), _cif_num(ys[i]), _cif_num(zs[i])]
            else:
                cart = [_cif_num(cxs[i]), _cif_num(cys[i]), _cif_num(czs[i])]
                frac = _cart_to_frac(lattice, cart)
        except (ValueError, IndexError):
            continue
        if i < len(occs) and occs[i] not in ("?", "."):
            try:
                occ = _cif_num(occs[i])
            except ValueError:
                occ = 1.0
            if occ <= 1e-6:
                continue
            if occ < 0.999 and not partial_seen:
                partial_seen = True
                print(
                    f"[convergence] {path.name}: partial occupancies present; "
                    "CASTEP needs an ordered cell — treating them as full occupancy.",
                    file=sys.stderr,
                )
        asym.append((element, frac))

    if not asym:
        raise ValueError(f"{path}: no usable atom sites found.")

    symops = _cif_column(
        block, "_symmetry_equiv_pos_as_xyz", "_space_group_symop_operation_xyz"
    ) or ["x,y,z"]
    parsed_ops = [_parse_symop(op) for op in symops]

    expanded: List[Tuple[str, List[float]]] = []
    for element, frac in asym:
        for op in parsed_ops:
            pos = _apply_symop(op, frac)
            pos = [p - math.floor(p) for p in pos]
            pos = [0.0 if abs(p - 1.0) < 1e-8 else p for p in pos]
            duplicate = False
            for e2, p2 in expanded:
                if e2 != element:
                    continue
                diff = max(abs((pos[k] - p2[k]) - round(pos[k] - p2[k])) for k in range(3))
                if diff < 1e-3:
                    duplicate = True
                    break
            if not duplicate:
                expanded.append((element, pos))

    return Structure(lattice=lattice, atoms=expanded)


def read_structure(path: str) -> Structure:
    p = Path(path)
    if not p.exists():
        raise SystemExit(f"Structure file not found: {p}")
    suffix = p.suffix.lower()
    if suffix == ".cell":
        return read_cell(p)
    if suffix == ".cif":
        try:
            return read_cif(p)
        except Exception as exc:  # noqa: BLE001
            # Optional ASE fallback for exotic CIF variants.
            try:
                from ase.io import read as ase_read  # type: ignore
            except ImportError:
                raise SystemExit(f"Native CIF parse failed: {exc}") from exc
            print(f"[convergence] native CIF parse failed ({exc}); trying ASE.", file=sys.stderr)
            atoms = ase_read(str(p), index=0)
            return Structure(
                lattice=[list(v) for v in atoms.get_cell()],
                atoms=[(s, list(f)) for s, f in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions())],
            )
    if suffix == ".xsd":
        raise SystemExit(
            "Cannot parse .xsd directly. Export it to .cell first:\n"
            "  Materials Studio -> File > Export > CASTEP cell (*.cell)\n"
            "or use the Materials Studio / MCP path described in SKILL.md."
        )
    raise SystemExit(f"Unsupported structure format: {suffix}")


def write_cell(struct: Structure, path: Path) -> None:
    lines: List[str] = ["%BLOCK LATTICE_CART"]
    for vec in struct.lattice:
        lines.append("  " + " ".join(f"{v: .10f}" for v in vec))
    lines.append("%ENDBLOCK LATTICE_CART")
    lines.append("")
    lines.append("%BLOCK POSITIONS_FRAC")
    for element, frac in struct.atoms:
        lines.append("  " + " ".join([element] + [f"{v: .10f}" for v in frac]))
    lines.append("%ENDBLOCK POSITIONS_FRAC")
    lines.append("")
    if struct.species_pot:
        lines.append("%BLOCK SPECIES_POT")
        for element, pot in struct.species_pot.items():
            lines.append(f"  {element} {pot}")
        lines.append("%ENDBLOCK SPECIES_POT")
    else:
        elements = sorted({e for e, _ in struct.atoms})
        lines.append("# No SPECIES_POT was present in the source structure.")
        lines.append("# CASTEP will use its default pseudopotentials for:")
        lines.append("#   " + " ".join(elements))
        lines.append("# Supply %BLOCK SPECIES_POT if your build requires explicit files.")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def write_param(
    path: Path,
    cfg: Dict[str, Any],
    cutoff: Optional[float],
    kgrid: Optional[Sequence[int]],
    kspacing: Optional[float],
) -> None:
    lines = [
        "task : " + str(cfg.get("task", "Energy")),
        "xc_functional : " + str(cfg.get("functional", "PBE")),
        "spin_polarized : " + ("true" if cfg.get("spin_polarized") else "false"),
        f"elec_energy_tol : {float(cfg.get('elec_energy_tol', 1e-6)):.3e}",
        f"max_scf_cycles : {int(cfg.get('max_scf_cycles', 200))}",
        "num_dump_cycles : 0",
    ]
    if cutoff is not None:
        lines.append(f"cut_off_energy : {float(cutoff):.6f} eV")
    if kgrid is not None:
        lines.append("kpoint_mp_grid : " + " ".join(str(int(n)) for n in kgrid))
    elif kspacing is not None:
        lines.append(f"kpoint_mp_spacing : {float(kspacing):.6f} 1/ang")
    for key, val in (cfg.get("extra_param") or {}).items():
        lines.append(f"{key} : {val}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# --------------------------------------------------------------------------- #
# Sweep generation
# --------------------------------------------------------------------------- #

def _seed_cutoff(cutoff: float, kgrid: Optional[Sequence[int]], kspacing: Optional[float]) -> str:
    if kgrid is not None:
        kpart = "k" + "x".join(str(int(n)) for n in kgrid)
    else:
        kpart = f"ksep{float(kspacing):.3f}".replace(".", "p")
    return f"c{float(cutoff):.0f}_{kpart}"


def _seed_kpoint(cutoff: float, kgrid: Optional[Sequence[int]], kspacing: Optional[float]) -> str:
    if kgrid is not None:
        kpart = "k" + "x".join(str(int(n)) for n in kgrid)
    else:
        kpart = f"ksep{float(kspacing):.3f}".replace(".", "p")
    return f"c{float(cutoff):.0f}_{kpart}"


def build_manifest(cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    struct = read_structure(cfg["structure"])
    workdir = Path(cfg["workdir"]).resolve()
    workdir.mkdir(parents=True, exist_ok=True)

    cutoff_cfg = cfg["cutoff"]
    k_cfg = cfg["kpoints"]
    entries: Dict[str, Dict[str, Any]] = {}

    def add(kind: str, cutoff: float, kgrid, kspacing, label: str) -> None:
        seed = _seed_cutoff(cutoff, kgrid, kspacing) if kind == "cutoff" else _seed_kpoint(cutoff, kgrid, kspacing)
        if seed in entries:
            entries[seed]["kinds"].add(kind)
            entries[seed]["labels"].append(label)
            return
        entries[seed] = {
            "seed": seed,
            "kinds": {kind},
            "labels": [label],
            "cutoff": float(cutoff),
            "kgrid": list(kgrid) if kgrid is not None else None,
            "kspacing": float(kspacing) if kspacing is not None else None,
            "dir": str(workdir / seed),
        }

    fixed_k = cutoff_cfg.get("fixed_kpoints")
    if fixed_k is None:
        raise SystemExit("cutoff.fixed_kpoints is required (e.g. [6,6,6]).")
    for c in cutoff_cfg["values"]:
        add("cutoff", c, fixed_k, None, f"cutoff {c} eV")

    mode = str(k_cfg.get("mode", "grid")).lower()
    fixed_c = float(k_cfg["fixed_cutoff"])
    if mode == "grid":
        for grid in k_cfg["values"]:
            add("kpoints", fixed_c, grid, None, "k " + "x".join(str(int(n)) for n in grid))
    elif mode == "spacing":
        for sep in k_cfg["values"]:
            add("kpoints", fixed_c, None, sep, f"ksep {sep} 1/A")
    else:
        raise SystemExit("kpoints.mode must be 'grid' or 'spacing'.")

    manifest: List[Dict[str, Any]] = []
    for entry in entries.values():
        entry["kinds"] = sorted(entry["kinds"])
        d = Path(entry["dir"])
        d.mkdir(parents=True, exist_ok=True)
        cell_path = d / f"{entry['seed']}.cell"
        param_path = d / f"{entry['seed']}.param"
        write_cell(struct, cell_path)
        write_param(
            param_path,
            cfg,
            entry["cutoff"],
            entry["kgrid"],
            entry["kspacing"],
        )
        entry["cell"] = str(cell_path)
        entry["param"] = str(param_path)
        manifest.append(entry)

    (workdir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


# --------------------------------------------------------------------------- #
# Running
# --------------------------------------------------------------------------- #

def _run_one(entry: Dict[str, Any], cfg: Dict[str, Any]) -> Dict[str, Any]:
    jobdir = Path(entry["dir"])
    seed = entry["seed"]
    command = cfg.get("castep_command", "castep.serial")
    if isinstance(command, (list, tuple)):
        argv = [str(x) for x in command]
    else:
        argv = shlex.split(str(command))
    if not argv:
        raise SystemExit("castep_command is empty.")
    argv = argv + [seed]
    timeout = int((cfg.get("run") or {}).get("timeout_seconds", 0) or 0) or None

    stdout_path = jobdir / f"{seed}.stdout"
    stderr_path = jobdir / f"{seed}.stderr"
    try:
        with open(stdout_path, "w", encoding="utf-8") as out, open(stderr_path, "w", encoding="utf-8") as err:
            proc = subprocess.run(
                argv,
                cwd=str(jobdir),
                stdout=out,
                stderr=err,
                timeout=timeout,
                check=False,
            )
        return {
            "seed": seed,
            "returncode": proc.returncode,
            "ok": proc.returncode == 0,
            "castep": str(jobdir / f"{seed}.castep"),
        }
    except subprocess.TimeoutExpired:
        return {"seed": seed, "returncode": None, "ok": False, "error": "timeout"}
    except FileNotFoundError as exc:
        return {"seed": seed, "returncode": None, "ok": False, "error": str(exc)}


def run_jobs(cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    workdir = Path(cfg["workdir"]).resolve()
    manifest_path = workdir / "manifest.json"
    if not manifest_path.exists():
        raise SystemExit("manifest.json not found; run `setup` first.")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    parallel = max(1, int((cfg.get("run") or {}).get("parallel_jobs", 1)))

    results: List[Dict[str, Any]] = []
    if parallel == 1:
        for entry in manifest:
            results.append(_run_one(entry, cfg))
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=parallel) as pool:
            futures = {pool.submit(_run_one, e, cfg): e for e in manifest}
            for fut in concurrent.futures.as_completed(futures):
                results.append(fut.result())

    (workdir / "run_log.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    return results


# --------------------------------------------------------------------------- #
# Parsing
# --------------------------------------------------------------------------- #

ENERGY_RE = re.compile(r"Final energy, E\s*=\s*(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*eV")
FB_ENERGY_RE = re.compile(
    r"Total energy corrected for finite basis set\s*=\s*(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*eV"
)
IONS_RE = re.compile(r"Total number of ions in cell\s*=\s*(\d+)")
KGRID_RE = re.compile(r"MP grid size for SCF calculation is\s+(\d+)\s+(\d+)\s+(\d+)")
CUTOFF_RE = re.compile(r"Plane wave basis set cut-off\s*=\s*(-?\d+(?:\.\d+)?)\s*eV")
SCF_FAIL_RE = re.compile(r"SCF did not converge|Warning:.*not converged", re.IGNORECASE)


def parse_castep(path: Path) -> Dict[str, Any]:
    if not path.exists():
        return {"exists": False}
    text = path.read_text(encoding="utf-8", errors="replace")
    energies = [float(m.group(1)) for m in ENERGY_RE.finditer(text)]
    fb = [float(m.group(1)) for m in FB_ENERGY_RE.finditer(text)]
    ions = [int(m.group(1)) for m in IONS_RE.finditer(text)]
    kgrids = [tuple(int(x) for x in m.groups()) for m in KGRID_RE.finditer(text)]
    cutoffs = [float(m.group(1)) for m in CUTOFF_RE.finditer(text)]
    return {
        "exists": True,
        "energy_eV": energies[-1] if energies else None,
        "energy_fb_eV": fb[-1] if fb else None,
        "n_ions": ions[-1] if ions else None,
        "kgrid": kgrids[-1] if kgrids else None,
        "cutoff_eV": cutoffs[-1] if cutoffs else None,
        "scf_ok": not bool(SCF_FAIL_RE.search(text)),
        "n_energy_records": len(energies),
    }


# --------------------------------------------------------------------------- #
# Collect
# --------------------------------------------------------------------------- #

def collect(cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    workdir = Path(cfg["workdir"]).resolve()
    manifest = json.loads((workdir / "manifest.json").read_text(encoding="utf-8"))
    rows: List[Dict[str, Any]] = []
    for entry in manifest:
        parsed = parse_castep(Path(entry["dir"]) / f"{entry['seed']}.castep")
        n_ions = parsed.get("n_ions")
        energy = parsed.get("energy_eV")
        rows.append(
            {
                "kind": "+".join(entry["kinds"]),
                "label": "; ".join(entry["labels"]),
                "seed": entry["seed"],
                "cutoff_eV": entry["cutoff"],
                "kgrid": "x".join(str(n) for n in entry["kgrid"]) if entry["kgrid"] else None,
                "kspacing": entry["kspacing"],
                "n_ions": n_ions,
                "energy_eV": energy,
                "energy_per_atom_eV": (energy / n_ions) if (energy is not None and n_ions) else None,
                "scf_ok": parsed.get("scf_ok"),
                "n_energy_records": parsed.get("n_energy_records"),
                "exists": parsed.get("exists"),
            }
        )

    csv_path = workdir / "results.csv"
    fields = [
        "kind", "label", "seed", "cutoff_eV", "kgrid", "kspacing", "n_ions",
        "energy_eV", "energy_per_atom_eV", "scf_ok", "n_energy_records", "exists",
    ]
    with open(csv_path, "w", encoding="utf-8", newline="") as fh:
        fh.write(",".join(fields) + "\n")
        for row in rows:
            fh.write(",".join("" if row[f] is None else str(row[f]) for f in fields) + "\n")

    (workdir / "results.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return rows


# --------------------------------------------------------------------------- #
# Analysis
# --------------------------------------------------------------------------- #

def _k_strength(row: Dict[str, Any]) -> float:
    if row.get("kgrid"):
        prod = 1
        for n in str(row["kgrid"]).split("x"):
            prod *= int(n)
        return float(prod)
    if row.get("kspacing"):
        return 1.0 / float(row["kspacing"])
    return 0.0


def _recommend(rows: List[Dict[str, Any]], tol: float) -> Optional[Dict[str, Any]]:
    """Smallest parameter whose every finer point is within tol of the reference."""
    if not rows:
        return None
    deltas = [abs(r["delta_meV_atom"]) for r in rows if r.get("delta_meV_atom") is not None]
    if len(deltas) != len(rows):
        return None
    i = len(rows) - 1
    while i >= 0 and deltas[i] <= tol:
        i -= 1
    return rows[min(i + 1, len(rows) - 1)]


def analyze(cfg: Dict[str, Any]) -> Dict[str, Any]:
    workdir = Path(cfg["workdir"]).resolve()
    rows = json.loads((workdir / "results.json").read_text(encoding="utf-8"))
    tol = float(cfg.get("tolerance_mev_per_atom", 1.0))

    report: Dict[str, Any] = {"tolerance_mev_per_atom": tol, "sweeps": {}}
    for kind in ("cutoff", "kpoints"):
        # Copy rows: a shared point (cutoff+kpoints) belongs to both sweeps and
        # must not have its derived metric overwritten by the other sweep.
        subset = [dict(r) for r in rows if kind in str(r["kind"]).split("+")]
        subset = [r for r in subset if r.get("energy_eV") is not None]
        if not subset:
            continue
        if kind == "cutoff":
            subset.sort(key=lambda r: float(r["cutoff_eV"]))
        else:
            subset.sort(key=_k_strength)
        ref = subset[-1]
        e_ref = ref["energy_eV"]
        for row in subset:
            n = row["n_ions"] or 1
            row["delta_meV_atom"] = (row["energy_eV"] - e_ref) / n * 1000.0
        for prev, cur in zip(subset, subset[1:]):
            n = cur["n_ions"] or 1
            cur["step_meV_atom"] = (cur["energy_eV"] - prev["energy_eV"]) / n * 1000.0
        subset[0].setdefault("step_meV_atom", None)
        rec = _recommend(subset, tol)
        report["sweeps"][kind] = {
            "reference": {
                "seed": ref["seed"],
                "cutoff_eV": ref["cutoff_eV"],
                "kgrid": ref["kgrid"],
                "kspacing": ref["kspacing"],
                "energy_eV": e_ref,
            },
            "rows": subset,
            "recommended": None if rec is None else {
                "seed": rec["seed"],
                "cutoff_eV": rec["cutoff_eV"],
                "kgrid": rec["kgrid"],
                "kspacing": rec["kspacing"],
                "delta_meV_atom": rec.get("delta_meV_atom"),
            },
        }

    (workdir / "analysis.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


# --------------------------------------------------------------------------- #
# Plot
# --------------------------------------------------------------------------- #

def plot(cfg: Dict[str, Any]) -> List[str]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping plots.", file=sys.stderr)
        return []

    workdir = Path(cfg["workdir"]).resolve()
    report = json.loads((workdir / "analysis.json").read_text(encoding="utf-8"))
    tol = float(report["tolerance_mev_per_atom"])

    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))
    written: List[str] = []

    specs = [
        ("cutoff", axes[0], "Cut-off energy (eV)", "Plane-wave cut-off convergence"),
        ("kpoints", axes[1], "k-point density", "k-point convergence"),
    ]
    for kind, ax, xlabel, title in specs:
        sweep = report["sweeps"].get(kind)
        if not sweep:
            ax.axis("off")
            continue
        rows = sweep["rows"]
        if kind == "cutoff":
            xs = [float(r["cutoff_eV"]) for r in rows]
        else:
            if all(r.get("kgrid") for r in rows):
                xs = []
                for r in rows:
                    dims = [int(n) for n in str(r["kgrid"]).split("x")]
                    xs.append(float(min(dims)) if len(set(dims)) == 1 else float(sum(dims)) / 3.0)
                xlabel = "MP grid divisions (n for n x n x n)"
            elif all(r.get("kspacing") for r in rows):
                xs = [1.0 / float(r["kspacing"]) for r in rows]
                xlabel = "k-point density (1 / spacing, 1/Angstrom)"
            else:
                xs = list(range(len(rows)))
        ys = [float(r["delta_meV_atom"]) for r in rows]
        ax.plot(xs, ys, "o-", color="#1f4e79", lw=1.8, ms=5)
        ax.axhline(0.0, color="0.4", lw=0.8)
        ax.axhspan(-tol, tol, color="#ffd966", alpha=0.35, lw=0)
        ax.axhline(tol, color="#bf9000", ls="--", lw=0.9)
        ax.axhline(-tol, color="#bf9000", ls="--", lw=0.9)
        rec = sweep.get("recommended")
        if rec:
            rx = None
            if kind == "cutoff":
                rx = float(rec["cutoff_eV"])
            elif rec.get("kgrid"):
                dims = [int(n) for n in str(rec["kgrid"]).split("x")]
                rx = float(min(dims)) if len(set(dims)) == 1 else float(sum(dims)) / 3.0
            elif rec.get("kspacing"):
                rx = 1.0 / float(rec["kspacing"])
            if rx is not None:
                ax.axvline(rx, color="#c00000", ls=":", lw=1.2)
                xmid = (min(xs) + max(xs)) / 2.0 if xs else rx
                on_right = rx > xmid
                ax.annotate(
                    f"recommended\n{rx:g}",
                    xy=(rx, max(ys) if ys else 0.0),
                    xytext=(-4 if on_right else 4, -12),
                    textcoords="offset points",
                    ha="right" if on_right else "left",
                    color="#c00000",
                    fontsize=8,
                )
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"$\Delta E$ (meV atom$^{-1}$)")
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.25)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        path = workdir / f"convergence.{ext}"
        fig.savefig(path, dpi=300)
        written.append(str(path))
    plt.close(fig)
    return written


# --------------------------------------------------------------------------- #
# Markdown report
# --------------------------------------------------------------------------- #

def write_markdown(cfg: Dict[str, Any]) -> str:
    workdir = Path(cfg["workdir"]).resolve()
    report = json.loads((workdir / "analysis.json").read_text(encoding="utf-8"))
    tol = report["tolerance_mev_per_atom"]
    lines = [
        "# Convergence report",
        "",
        f"Acceptance tolerance: **{tol:g} meV atom^-1** relative to the reference.",
        "",
    ]
    for kind, title, unit in (
        ("cutoff", "Plane-wave cut-off", "eV"),
        ("kpoints", "k-point sampling", ""),
    ):
        sweep = report["sweeps"].get(kind)
        if not sweep:
            continue
        ref = sweep["reference"]
        lines.append(f"## {title}")
        lines.append("")
        lines.append(
            f"Reference: seed `{ref['seed']}` "
            f"(cut-off {ref['cutoff_eV']} eV, k-grid {ref['kgrid'] or ref['kspacing']})."
        )
        lines.append("")
        lines.append("| seed | cut-off (eV) | k-grid | E (eV) | dE (meV/atom) | step (meV/atom) | SCF |")
        lines.append("| --- | --- | --- | --- | --- | --- | --- |")
        for row in sweep["rows"]:
            d = row.get("delta_meV_atom")
            s = row.get("step_meV_atom")
            lines.append(
                "| {seed} | {c} | {k} | {e} | {d} | {s} | {scf} |".format(
                    seed=row["seed"],
                    c=row["cutoff_eV"],
                    k=row.get("kgrid") or row.get("kspacing"),
                    e=f"{row['energy_eV']:.6f}" if row.get("energy_eV") is not None else "",
                    d=f"{d:.3f}" if d is not None else "",
                    s=f"{s:.3f}" if s is not None else "",
                    scf=row.get("scf_ok"),
                )
            )
        rec = sweep.get("recommended")
        lines.append("")
        if rec:
            lines.append(
                f"**Recommended:** cut-off **{rec['cutoff_eV']} eV**, "
                f"k-grid **{rec.get('kgrid') or rec.get('kspacing')}** "
                f"(dE = {rec.get('delta_meV_atom'):.3f} meV/atom)."
            )
        else:
            lines.append("**Recommended:** none of the tested points met the tolerance.")
        lines.append("")
    path = workdir / "convergence_report.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return str(path)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def _print_report(report: Dict[str, Any]) -> None:
    tol = report["tolerance_mev_per_atom"]
    print(f"Tolerance: {tol:g} meV/atom")
    for kind, sweep in report["sweeps"].items():
        print(f"\n[{kind}]  reference = {sweep['reference']['seed']}")
        for row in sweep["rows"]:
            print(
                f"  {row['seed']:>22s}  E={row['energy_eV']:.6f} eV  "
                f"dE={row.get('delta_meV_atom', float('nan')):8.3f} meV/atom"
            )
        rec = sweep.get("recommended")
        print("  -> recommended:", "none" if not rec else rec)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", "-c", required=True, help="Path to JSON or YAML config.")
    parser.add_argument(
        "command",
        choices=["setup", "run", "collect", "analyze", "plot", "all"],
        help="Stage to execute.",
    )
    args = parser.parse_args(argv)
    cfg = load_config(args.config)

    try:
        if args.command in ("setup", "all"):
            manifest = build_manifest(cfg)
            print(f"setup: wrote {len(manifest)} jobs to {Path(cfg['workdir']).resolve()}")
        if args.command in ("run", "all"):
            results = run_jobs(cfg)
            failed = [r for r in results if not r.get("ok")]
            print(f"run: {len(results) - len(failed)}/{len(results)} jobs returned 0")
            for r in failed:
                print(f"  FAILED {r['seed']}: {r.get('error') or r.get('returncode')}", file=sys.stderr)
        if args.command in ("collect", "all"):
            rows = collect(cfg)
            missing = [r["seed"] for r in rows if r.get("energy_eV") is None]
            print(f"collect: parsed {len(rows) - len(missing)}/{len(rows)} energies")
            for seed in missing:
                print(f"  no energy: {seed}", file=sys.stderr)
        if args.command in ("analyze", "all"):
            report = analyze(cfg)
            _print_report(report)
            print("report:", write_markdown(cfg))
        if args.command in ("plot", "all"):
            for p in plot(cfg):
                print("plot:", p)
    except Exception as exc:  # noqa: BLE001
        traceback.print_exc()
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
