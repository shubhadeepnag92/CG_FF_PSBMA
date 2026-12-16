#!/usr/bin/env python3

# -----------------------------------------
# Generate coordinates
# -----------------------------------------
def generate_polymer_coordinates(input_list):
    coordinates = []

    for i, (carbon, side_chain) in enumerate(input_list):
        n = i + 1

        # backbone (C3M)
        coordinates.append((f'C{n}', (4 * n, (-1)**n * 1, 0)))

        # Q-type side chain
        if side_chain.upper().startswith('Q'):

            base_y = -4 if n % 2 == 1 else 4

            # sequence: C3M(backbone)–COH–C2M–CHO–C3M–SO3
            coordinates.append((f'COH{n}',  (4*n + 1, base_y, 0)))
            coordinates.append((f'C2M{n}',  (4*n,     base_y, 4)))
            coordinates.append((f'CHO{n}',  (4*n,     base_y, 8)))
            coordinates.append((f'C3Mb{n}', (4*n,     base_y, 12)))
            coordinates.append((f'SO3{n}',  (4*n,     base_y, 16)))

    return coordinates


# -----------------------------------------
# Save PDB
# -----------------------------------------
def save_pdb_format(coordinates, filename="output.pdb"):
    pdb_lines = []
    atom_counter = 1

    pdb_lines.append("REMARK generated polymer")

    for _, coord in coordinates:
        x, y, z = coord

        atom_name = f"C{atom_counter}"
        res_name = "LIG"
        res_seq = 1

        pdb_line = (
            f"{'ATOM':<6}"
            f"{atom_counter:>5} "
            f"{atom_name:<4}"
            f"{res_name:>4}"
            f"{res_seq:>5}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"{1.00:6.2f}{0.00:6.2f}"
        )

        pdb_lines.append(pdb_line)
        atom_counter += 1

    pdb_lines.append("END")

    with open(filename, 'w') as file:
        file.write("\n".join(pdb_lines))


# -----------------------------------------
# Generate bonds
# -----------------------------------------
def generate_bonds(n, label):
    bond_lines = []

    if label.upper().startswith('Q'):

        bonds = [
            f"C{n} COH{n}",
            f"COH{n} C2M{n}",
            f"C2M{n} CHO{n}",
            f"CHO{n} C3Mb{n}",
            f"C3Mb{n} SO3{n}"
        ]

        bond_lines.extend(split_bonds(bonds))

    return bond_lines


def split_bonds(bonds):
    max_pairs_per_line = 10
    return [
        "BOND  " + "  ".join(bonds[i:i + max_pairs_per_line])
        for i in range(0, len(bonds), max_pairs_per_line)
    ]


# -----------------------------------------
# Backbone + sidechain bonds
# -----------------------------------------
def process_bond_list(input_list):
    all_bond_lines = []

    for label in input_list:
        carbon_index = label[0]
        sidechain_label = label[1]
        bond_lines = generate_bonds(carbon_index, sidechain_label)
        all_bond_lines.extend(bond_lines)

    # backbone connections
    backbone_connections = [
        f"C{input_list[k][0]} C{input_list[k + 1][0]}"
        for k in range(len(input_list) - 1)
    ]

    all_bond_lines.extend(split_bonds(backbone_connections))

    return all_bond_lines


def generate_sequential_bonds(coordinates, dp):
    bonds = []

    atoms_per_monomer = 6  # C(backbone) + 5 sidechain beads

    for i in range(dp):
        base = i * atoms_per_monomer + 1

        # sidechain bonds
        bonds.append(f"C{base} C{base+1}")  # backbone -> COH
        bonds.append(f"C{base+1} C{base+2}")  # COH -> C2M
        bonds.append(f"C{base+2} C{base+3}")  # C2M -> CHO
        bonds.append(f"C{base+3} C{base+4}")  # CHO -> C3Mb
        bonds.append(f"C{base+4} C{base+5}")  # C3Mb -> SO3

        # backbone connection
        if i < dp - 1:
            next_base = (i + 1) * atoms_per_monomer + 1
            bonds.append(f"C{base} C{next_base}")

    return split_bonds(bonds)
    
# -----------------------------------------
# Topology
# -----------------------------------------
def save_topology_format(coordinates, input_list, filename="topology.top"):
    lines = []

    lines.append("MASS    1    C3M     42")
    lines.append("MASS    2    COH     30.04")
    lines.append("MASS    3    C2M     28")
    lines.append("MASS    4    CHO     59")
    lines.append("MASS    5    SO3     80")
    lines.append("")

    lines.append("RESI LIG 0")
    lines.append("GROUP")

    atom_counter = 1

    for original_atom, _ in coordinates:

        atom_name = f"C{atom_counter}"

        if original_atom.startswith("C") and original_atom[1:].isdigit():
            atom_type = "C3M"

        elif original_atom.startswith("COH"):
            atom_type = "COH"

        elif original_atom.startswith("C2M"):
            atom_type = "C2M"

        elif original_atom.startswith("CHO"):
            atom_type = "CHO"

        elif original_atom.startswith("SO3"):
            atom_type = "SO3"

        elif original_atom.startswith("C3Mb"):
            atom_type = "C2M"

        else:
            atom_type = "UNK"

        # charges
        if atom_type == "CHO":
            charge = 0.0
        elif atom_type == "SO3":
            charge = 0.0
        else:
            charge = 0.0

        lines.append(f"ATOM {atom_name:<4} {atom_type:<6} {charge:6.1f}")

        atom_counter += 1

    #bond_lines = process_bond_list(input_list)
    bond_lines = generate_sequential_bonds(coordinates, len(input_list))
    lines.extend(bond_lines)

    with open(filename, "w") as f:
        f.write("\n".join(lines))


# -----------------------------------------
# Main
# -----------------------------------------
if __name__ == "__main__":
    while True:
        try:
            dp = int(input("Enter the number of backbone beads (DP): "))
            if dp < 1:
                raise ValueError
            break
        except ValueError:
            print("Please enter a positive integer.")

    input_list = [(i, 'Q1') for i in range(1, dp + 1)]
    coordinates = generate_polymer_coordinates(input_list)
    save_pdb_format(coordinates, filename=f"polymer_DP{dp}.pdb")
    save_topology_format(coordinates, input_list, filename=f"polymer_DP{dp}.top")
    print(f"Generated polymer_DP{dp}.pdb and polymer_DP{dp}.top")
