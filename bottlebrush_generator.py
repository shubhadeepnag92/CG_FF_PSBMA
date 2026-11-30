#!/usr/bin/env python3

from __future__ import annotations
from typing import Dict, List, Tuple


Coord = Tuple[str, Tuple[float, float, float]]
Bond = Tuple[str, str]


# =========================================================
# UTILITIES
# =========================================================

def _id3(i: int) -> str:

    if not (0 <= i <= 999):
        raise ValueError(f"Index {i} out of 0..999.")

    return f"{i:03d}"


def backbone_name(n: int) -> str:
    return f"C{_id3(n)}"


def side_id(n: int, k: int, Nsc: int) -> int:
    return (n - 1) * Nsc + k


# =========================================================
# LINKER
# =========================================================

def linker_coh1_name(n: int) -> str:
    return f"L{_id3(n)}"


def linker_c2m_name(n: int) -> str:
    return f"M{_id3(n)}"


def linker_coh2_name(n: int) -> str:
    return f"T{_id3(n)}"


# =========================================================
# SIDECHAIN BACKBONE
# =========================================================

def side_c3m_name(n: int, k: int, Nsc: int) -> str:
    return f"G{_id3(side_id(n, k, Nsc))}"


# =========================================================
# ZWITTERION SIDECHAIN
# G -- H -- M -- O -- N -- S
# =========================================================

def coh_name(n: int, k: int, Nsc: int) -> str:
    return f"H{_id3(side_id(n, k, Nsc))}"


def c2m1_name(n: int, k: int, Nsc: int) -> str:
    return f"R{_id3(side_id(n, k, Nsc))}"


def cho_name(n: int, k: int, Nsc: int) -> str:
    return f"O{_id3(side_id(n, k, Nsc))}"


def c2m2_name(n: int, k: int, Nsc: int) -> str:
    return f"N{_id3(side_id(n, k, Nsc))}"


def so3_name(n: int, k: int, Nsc: int) -> str:
    return f"S{_id3(side_id(n, k, Nsc))}"


# =========================================================
# BUILD
# =========================================================

def build_bottlebrush(Nbb: int, Nsc: int = 4):

    coords: List[Coord] = []
    bonds: List[Bond] = []
    atom_props: Dict[str, Tuple[str, float]] = {}

    dx = 4.0
    y_zig = 1.0
    dy_unit = 4.0

    for n in range(1, Nbb + 1):

        # =================================================
        # MAIN BACKBONE
        # =================================================

        xC = dx * n
        yC = ((-1) ** n) * y_zig

        Cn = backbone_name(n)

        coords.append((Cn, (xC, yC, 0.0)))
        atom_props[Cn] = ("CSM", 0.0)

        # =================================================
        # LINKER
        # =================================================

        direction = -1.0 if n % 2 == 1 else 1.0

        L = linker_coh1_name(n)
        M = linker_c2m_name(n)
        T = linker_coh2_name(n)

        coords.append((L, (xC, yC + direction * 4.0,  0.0)))
        coords.append((M, (xC, yC + direction * 8.0,  0.0)))
        coords.append((T, (xC, yC + direction * 12.0, 0.0)))

        atom_props[L] = ("COH", 0.0)
        atom_props[M] = ("C2M", 0.0)
        atom_props[T] = ("COH", 0.0)

        bonds.append((Cn, L))
        bonds.append((L, M))
        bonds.append((M, T))

        previous_G = None

        # =================================================
        # SIDECHAIN
        # =================================================

        for k in range(1, Nsc + 1):

            sidey = yC + direction * (16.0 + dy_unit * (k - 1))

            # sidechain backbone
            G = side_c3m_name(n, k, Nsc)

            # zwitterionic chain
            H = coh_name(n, k, Nsc)
            R = c2m1_name(n, k, Nsc)
            O = cho_name(n, k, Nsc)
            N = c2m2_name(n, k, Nsc)
            S = so3_name(n, k, Nsc)

            # =============================================
            # COORDINATES
            # =============================================

            coords.append((G, (xC+0.0, sidey,  0.0)))

            coords.append((H, (xC+2.0, sidey,  2.0)))
            coords.append((R, (xC+4.0, sidey,  4.0)))
            coords.append((O, (xC+6.0, sidey,  6.0)))
            coords.append((N, (xC+8.0, sidey,  8.0)))
            coords.append((S, (xC+10.0, sidey, 10.0)))

            # =============================================
            # TYPES + CHARGES
            # =============================================

            atom_props[G] = ("C3M", 0.0)

            atom_props[H] = ("COH", 0.0)
            atom_props[R] = ("C2M", 0.0)

            atom_props[O] = ("CHO", 0.0)

            atom_props[N] = ("C2M", 0.0)
            atom_props[S] = ("SO3", 0.0)

            # =============================================
            # BONDS
            # =============================================

            # first sidechain bead connected to linker
            if k == 1:

                bonds.append((T, G))

            # sidechain propagation
            else:

                bonds.append((previous_G, G))

            # zwitterionic arm
            bonds.append((G, H))
            bonds.append((H, R))
            bonds.append((R, O))
            bonds.append((O, N))
            bonds.append((N, S))

            previous_G = G

        # =================================================
        # BACKBONE CONNECTIVITY
        # =================================================

        if n < Nbb:

            bonds.append((Cn, backbone_name(n + 1)))

    return coords, bonds, atom_props


# =========================================================
# WRITE PDB
# =========================================================

def write_pdb(coords, filename):

    lines = ["REMARK generated bottlebrush"]

    for i, (atom, (x, y, z)) in enumerate(coords, 1):

        lines.append(
            f"ATOM  {i:5d} {atom:<4s} LIG A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"{1.00:6.2f}{0.00:6.2f}          C"
        )

    lines.append("END")

    with open(filename, "w") as f:
        f.write("\n".join(lines))


# =========================================================
# TOPOLOGY
# =========================================================

def split_bond_pairs(bonds, max_pairs_per_line=10):

    pair_strs = [f"{a} {b}" for a, b in bonds]

    return [
        "BOND  " + "  ".join(pair_strs[i:i + max_pairs_per_line])
        for i in range(0, len(pair_strs), max_pairs_per_line)
    ]


def write_topology(coords, bonds, atom_props, filename):

    lines = []

    lines.append("MASS 1 CSM 42.09")
    lines.append("MASS 6 C3M 42.09")
    lines.append("MASS 2 COH 30.04")
    lines.append("MASS 3 C2M 28.05")
    lines.append("MASS 4 CHO 59.11")
    lines.append("MASS 5 SO3 80.00")

    lines.append("")
    lines.append("RESI LIG 0")
    lines.append("GROUP")

    for atom, _ in coords:

        atype, charge = atom_props[atom]

        lines.append(
            f"ATOM {atom:<4s} {atype:<4s} {charge:6.1f}"
        )

    lines.append("")
    lines.extend(split_bond_pairs(bonds))
    lines.append("")

    with open(filename, "w") as f:
        f.write("\n".join(lines))


# =========================================================
# MAIN
# =========================================================

if __name__ == "__main__":

    Nbb = 4
    Nsc = 4

    coords, bonds, atom_props = build_bottlebrush(
        Nbb=Nbb,
        Nsc=Nsc
    )

    write_pdb(
        coords,
        f"BB_SO3_Nbb{Nbb}_Nsc{Nsc}.pdb"
    )

    write_topology(
        coords,
        bonds,
        atom_props,
        f"BB_SO3_Nbb{Nbb}_Nsc{Nsc}.top"
    )

    print(f"atoms = {len(coords)}")
    print(f"bonds = {len(bonds)}")
