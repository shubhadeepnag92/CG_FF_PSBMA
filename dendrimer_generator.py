#!/usr/bin/env python3

import math
from collections import deque


# =========================================================
# MASS MAP
# =========================================================
def mass_for_type(bead_type):

    mass_map = {
        "NCC2": 43.08,
        "C2M": 28.06,
        "CS": 47.0,
        "CCO": 44.07,
        "NC2": 30.06,
        "C3M": 42.09,
        "COH": 31.04,
        "CHO": 59.11,
        "SO3": 80.0,
    }

    return mass_map.get(bead_type, 72.0)


# =========================================================
# GENERATE DENDRIMER
# =========================================================
def generate_dendrimer_coordinates(generation):

    coordinates = []

    bonds = []

    atom_counter = 1

    # -----------------------------------------------------
    # GEOMETRY
    # -----------------------------------------------------
    BOND = 4.0

    INITIAL_ANGLE = math.radians(40)

    RECURSIVE_ANGLE = math.radians(32)

    TERMINAL_ANGLE = math.radians(25)

    # -----------------------------------------------------
    # OVERLAP CONTROL
    # -----------------------------------------------------
    MIN_DIST = 3.0

    SHIFT_Z = 3.5

    MAX_Z_SHIFT = 200

    # -----------------------------------------------------
    # STORAGE
    # -----------------------------------------------------
    coord_map = {}

    id_to_name = {}

    # -----------------------------------------------------
    # POSITION VALIDATION
    # -----------------------------------------------------
    def position_is_valid(x, y, z):

        for _, _, (xx, yy, zz), _, _ in coordinates:

            dx = x - xx
            dy = y - yy
            dz = z - zz

            d2 = dx * dx + dy * dy + dz * dz

            if d2 < MIN_DIST * MIN_DIST:
                return False

        return True

    # -----------------------------------------------------
    # RESOLVE OVERLAP
    # -----------------------------------------------------
    def resolve_overlap(x, y, z=0.0):

        if position_is_valid(x, y, z):
            return x, y, z

        for n in range(1, MAX_Z_SHIFT + 1):

            zp = z + n * SHIFT_Z

            if position_is_valid(x, y, zp):
                return x, y, zp

            zm = z - n * SHIFT_Z

            if position_is_valid(x, y, zm):
                return x, y, zm

        raise RuntimeError("Could not resolve overlap")

    # -----------------------------------------------------
    # ADD ATOM
    # -----------------------------------------------------
    def add_atom(prefix, bead_type, x, y, z=0.0, charge=0.0):

        nonlocal atom_counter

        x, y, z = resolve_overlap(x, y, z)

        atom_name = f"{prefix}{atom_counter}"

        atom_id = atom_counter

        coordinates.append(
            (
                atom_name,
                atom_id,
                (x, y, z),
                bead_type,
                charge,
            )
        )

        coord_map[atom_id] = (x, y, z)

        id_to_name[atom_id] = atom_name

        atom_counter += 1

        return atom_id

    # =====================================================
    # BACKBONE
    # =====================================================
    backbone_types = [
        ("C", "NCC2"),
        ("C", "C2M"),
        ("C", "C2M"),
        ("C", "COH"),
        ("C", "C2M"),
        ("C", "CS"),
        ("C", "CCO"),
    ]

    backbone_ids = []

    x = 0.0
    y = 0.0

    for prefix, bead_type in backbone_types:

        rid = add_atom(
            prefix,
            bead_type,
            x,
            y,
            0.0,
            0.0,
        )

        backbone_ids.append(rid)

        if len(backbone_ids) > 1:

            bonds.append(
                (
                    backbone_ids[-2],
                    backbone_ids[-1],
                )
            )

        x += BOND

    root_id = backbone_ids[-1]

    # =====================================================
    # ROOT NC2
    # =====================================================
    x0, y0, z0 = coord_map[root_id]

    root_nc2 = add_atom(
        "N",
        "NC2",
        x0 + BOND,
        y0,
        z0,
        0.0,
    )

    bonds.append((root_id, root_nc2))

    # =====================================================
    # RECURSIVE GROWTH
    # =====================================================
    q = deque()

    q.append((root_nc2, 1, +INITIAL_ANGLE))
    q.append((root_nc2, 1, -INITIAL_ANGLE))

    terminal_nodes = []

    while q:

        parent_id, level, theta = q.popleft()

        px, py, pz = coord_map[parent_id]

        # -------------------------------------------------
        # NC2
        # -------------------------------------------------
        cx = px + BOND * math.cos(theta)

        cy = py + BOND * math.sin(theta)

        child_nc2 = add_atom(
            "N",
            "NC2",
            cx,
            cy,
            pz,
            0.0,
        )

        bonds.append((parent_id, child_nc2))

        # -------------------------------------------------
        # LINEAR EXTENSION
        # -------------------------------------------------
        linear_seq = [
            ("O", "CCO"),
            ("S", "CS"),
            ("M", "C3M"),
        ]

        prev = child_nc2

        lx = cx
        ly = cy
        lz = pz

        for prefix, bead_type in linear_seq:

            lx += BOND * math.cos(theta)

            ly += BOND * math.sin(theta)

            rid = add_atom(
                prefix,
                bead_type,
                lx,
                ly,
                lz,
                0.0,
            )

            bonds.append((prev, rid))

            prev = rid

        c3m_terminal = prev

        # -------------------------------------------------
        # RECURSION
        # -------------------------------------------------
        if level < generation:

            q.append(
                (
                    c3m_terminal,
                    level + 1,
                    theta + RECURSIVE_ANGLE,
                )
            )

            q.append(
                (
                    c3m_terminal,
                    level + 1,
                    theta - RECURSIVE_ANGLE,
                )
            )

        else:

            terminal_nodes.append(
                (
                    c3m_terminal,
                    theta,
                )
            )

    # =====================================================
    # TERMINAL GROUPS
    # =====================================================
    terminal_seq = [
        ("T", "COH", 0.0),
        ("T", "C2M", 0.0),
        ("T", "C2M", 0.0),
        ("T", "CS",  0.0),
        ("T", "C2M", 0.0),
        ("T", "CHO", 0.0),
        ("T", "C2M", 0.0),
        ("T", "SO3", 0.0),
    ]

    def add_terminal_chain(parent_id, theta, sign):

        theta_new = theta + sign * TERMINAL_ANGLE

        px, py, pz = coord_map[parent_id]

        prev = parent_id

        for prefix, bead_type, charge in terminal_seq:

            px += BOND * math.cos(theta_new)

            py += BOND * math.sin(theta_new)

            rid = add_atom(
                prefix,
                bead_type,
                px,
                py,
                pz,
                charge,
            )

            bonds.append((prev, rid))

            prev = rid

    # =====================================================
    # ATTACH TERMINAL CHAINS
    # =====================================================
    for parent_id, theta in terminal_nodes:

        add_terminal_chain(parent_id, theta, +1)

        add_terminal_chain(parent_id, theta, -1)

    return coordinates, bonds, id_to_name


# =========================================================
# SAVE PDB
# =========================================================
def save_pdb_format(coordinates, filename):

    lines = ["REMARK generated dendrimer"]

    for atom_id, (
        atom_name,
        res_id,
        (x, y, z),
        bead_type,
        charge,
    ) in enumerate(coordinates, start=1):

        line = (
            f"ATOM  "
            f"{atom_id:5d} "
            f"{atom_name:<4s}"
            f" LIG "
            f"{1:4d}"
            f"    "
            f"{x:8.3f}"
            f"{y:8.3f}"
            f"{z:8.3f}"
            f"{1.00:6.2f}"
            f"{0.00:6.2f}"
        )

        lines.append(line)

    lines.append("END")

    with open(filename, "w") as f:

        f.write("\n".join(lines))


# =========================================================
# SAVE TOPOLOGY
# =========================================================
def save_topology_format(coordinates, bonds, id_to_name, filename):

    unique_types = []

    for _, _, _, bead_type, _ in coordinates:

        if bead_type not in unique_types:
            unique_types.append(bead_type)

    ordered_types = [
        "NCC2",
        "C2M",

        "CS",
        "CCO",
        "NC2",
        "C3M",
        "COH",
        "CHO",
        "SO3",
    ]

    lines = [
        "* dendrimer topology",
        "*",
        "",
    ]

    mass_id = 1

    for t in ordered_types:

        if t in unique_types:

            lines.append(
                f"MASS "
                f"{mass_id:4d} "
                f"{t:<6s} "
                f"{mass_for_type(t):6.2f}"
            )

            mass_id += 1

    lines.extend([
        "",
        "",
        "RESI LIG 0.0",
        "GROUP",
    ])

    for atom_name, _, _, bead_type, charge in coordinates:

        lines.append(
            f"ATOM "
            f"{atom_name:<6s} "
            f"{bead_type:<6s} "
            f"{charge:6.1f}"
        )

    lines.append("")

    pair_strs = []

    for a, b in bonds:

        pair_strs.append(
            f"{id_to_name[a]} {id_to_name[b]}"
        )

    max_pairs = 8

    for i in range(0, len(pair_strs), max_pairs):

        lines.append(
            "BOND "
            + " ".join(pair_strs[i:i + max_pairs])
        )

    lines.extend([
        "",
        "END",
    ])

    with open(filename, "w") as f:

        f.write("\n".join(lines))


# =========================================================
# SAVE TCL
# =========================================================
def save_psfgen_script(
    pdb_file,
    top_file,
    output_prefix,
    filename,
):

    lines = [

        "package require psfgen",
        "",

        "resetpsf",
        "",

        f"topology {top_file}",
        "",

        "segment SEG1 {",
        f"    pdb {pdb_file}",
        "}",
        "",

        f"coordpdb {pdb_file} SEG1",
        "",

        "guesscoord",

        "",

        f"writepdb {output_prefix}.pdb",
        f"writepsf {output_prefix}.psf",
    ]

    with open(filename, "w") as f:

        f.write("\n".join(lines))


# =========================================================
# MAIN
# =========================================================
if __name__ == "__main__":

    for gen in [1, 2, 3, 4, 5]:

        coords, bonds, id_to_name = generate_dendrimer_coordinates(gen)

        pdb_file = f"TIF_G{gen}.pdb"

        top_file = f"TIF_G{gen}.top"

        tcl_file = f"run_psfgen_G{gen}.tcl"

        output_prefix = f"TIF_G{gen}_final"

        save_pdb_format(
            coords,
            pdb_file,
        )

        save_topology_format(
            coords,
            bonds,
            id_to_name,
            top_file,
        )

        save_psfgen_script(
            pdb_file,
            top_file,
            output_prefix,
            tcl_file,
        )

        print(
            f"Generated Gen{gen}: "
            f"atoms={len(coords)} "
            f"bonds={len(bonds)}"
        )

        print(f"  -> {pdb_file}")
        print(f"  -> {top_file}")
        print(f"  -> {tcl_file}")
