#!/usr/bin/env python3
#
# LAMMPS -> GROMACS converter
#
# Input: LAMMPS data file with force field parameters (coeff sections).
# Output: GROMACS topology and coordinate files (forcefield.itp, <molecule>.itp, topol.top, system.gro).
# See README.md for detailed usage/examples.
#

import argparse
import json
import logging
import math
import os
import re
import sys
import tempfile
from collections import deque

# ============================================================================
# MODULE-LEVEL CONSTANTS
# ============================================================================

# Atomic numbers for element symbols
ATOMIC_NUMBERS = {
    "H": 1, "C": 6, "N": 7, "O": 8,
    "F": 9, "P": 15, "S": 16,
    "CL": 17, "BR": 35, "I": 53, "SI": 14, "ZN": 30
}

# Narrow windows avoid interpreting united-atom CH2/CH4 masses as N/O.
MASS_TO_ELEMENT = [
    (1.00, 1.02, "H"),
    (12.00, 12.02, "C"),
    (13.99, 14.02, "N"),
    (15.98, 16.02, "O"),
    (18.98, 19.02, "F"),
    (30.96, 30.99, "P"),
    (32.04, 32.08, "S"),
    (35.43, 35.47, "CL"),
    (79.88, 79.93, "BR"),
    (126.88, 126.93, "I"),
    (28.06, 28.11, "SI"),
    (65.35, 65.41, "ZN"),
]


def detect_element_from_mass(mass):
    """Detect element symbol from atomic mass."""
    matches = [
        element
        for low, high, element in MASS_TO_ELEMENT
        if low <= mass <= high
    ]

    if len(matches) == 1:
        return matches[0]

    if not matches:
        raise ValueError(
            f"Cannot infer an element from mass {mass}. No entries in MASS_TO_ELEMENT match this mass. "
            "Provide explicit type_name_map and element_map to "
            "build_gromacs_itps_and_gro_from_lammps() instead of relying on mass inference, "
            "or add a MASS_TO_ELEMENT entry."
        )

    raise ValueError(
        f"Ambiguous element inference for mass {mass}. Matching elements: {', '.join(matches)}. "
        "Provide explicit type_name_map and element_map to "
        "build_gromacs_itps_and_gro_from_lammps() instead of relying on mass inference."
    )


def auto_generate_type_maps(masses):
    """Auto-generate type_name_map and element_map from masses.
    
    Creates unique atomtype names like C1, C2, H1, H2 based on element and type ID.
    """
    type_name_map = {}
    element_map = {}
    element_counts = {}
    
    for tid in sorted(masses.keys()):
        mass = masses[tid]
        try:
            element = detect_element_from_mass(mass)
        except ValueError as exc:
            raise ValueError(
                f"Unable to infer element for atom type {tid} with mass {mass}. {exc}"
            ) from exc
        
        # Count occurrences of each element to create unique names
        if element not in element_counts:
            element_counts[element] = 0
        element_counts[element] += 1
        
        # Create atomtype name like C1, C2, H1, H2
        atomtype_name = f"{element.lower()}{element_counts[element]}"
        type_name_map[tid] = atomtype_name
        element_map[atomtype_name] = element
    
    return type_name_map, element_map

# Default GROMACS atom type name -> element symbol mapping (used when type_name_map is provided but element_map is not)
DEFAULT_ELEMENT_MAP = {
    "c3": "C", "c6": "C",
    "hc": "H", "h1": "H", "h2": "H",
    "oh": "O", "ho": "H", "os": "O",
}

# Unit conversion factors
ANGSTROM_TO_NM = 0.1
KCAL_TO_KJ = 4.184
ANGLE_OFFSET_WARNING = 0.01  # kJ/mol for the whole system

# Nonbonded compatibility profiles. The remaining parameters still come from
# the LAMMPS data file; these values control the generated GROMACS defaults.
FORCEFIELD_PROFILES = {
    # LAMMPS special_bonds amber uses 5/6; the usual 0.8333 changes the 1-4 energy by 0.004%.
    "amber": (1, 2, "yes", 0.5, 0.8333333),
    "glycam": (1, 2, "yes", 1.0, 1.0),
    "opls": (1, 3, "yes", 0.5, 0.5),
    # OPLS-UA peptides scale 1-4 LJ by 1/8 and Coulomb by 1/2 (Tinker oplsua.prm:
    # vdw-14-scale 8.0, chg-14-scale 2.0), unlike the OPLS-AA factors of 1/2.
    "oplsua": (1, 3, "yes", 0.125, 0.5),
    "opls-ua": (1, 3, "yes", 0.125, 0.5),
    "uff": (1, 3, "yes", 1.0, 1.0),
    # CHARMM-INTERFACE uses arithmetic mixing; CVFF-INTERFACE silica uses geometric mixing.
    "interface": (1, 2, "yes", 1.0, 1.0),
    "interface-cvff": (1, 3, "yes", 1.0, 1.0),
}


def forcefield_profile_defaults(profile):
    """Return GROMACS [defaults] values for a named compatibility profile."""
    try:
        return FORCEFIELD_PROFILES[profile]
    except KeyError as exc:
        supported = ", ".join(FORCEFIELD_PROFILES)
        raise ValueError(
            f"Unknown force-field profile '{profile}'. Supported profiles: {supported}"
        ) from exc


def _validate_pairs_factor(name, value):
    """Validate a LAMMPS/GROMACS 1-4 scaling factor supplied by the user."""
    if not math.isfinite(value) or not 0.0 <= value <= 1.0:
        raise ValueError(f"--{name.replace('_', '-')} must be finite and between 0 and 1.")

# Known LAMMPS section headers for robust section scanning
SECTION_HEADERS = (
    "Masses",
    "Pair Coeffs",
    "Bond Coeffs",
    "Angle Coeffs",
    "Dihedral Coeffs",
    "Improper Coeffs",
    "Atoms",
    "Bonds",
    "Angles",
    "Dihedrals",
    "Impropers",
    "Velocities",
)

# Data-file sections that change the model but have no conversion here.
UNSUPPORTED_SECTIONS = (
    "PairIJ Coeffs",
    "BondBond Coeffs",
    "BondAngle Coeffs",
    "MiddleBondTorsion Coeffs",
    "EndBondTorsion Coeffs",
    "AngleTorsion Coeffs",
    "AngleAngleTorsion Coeffs",
    "BondBond13 Coeffs",
    "AngleAngle Coeffs",
    "Atom Type Labels",
    "Bond Type Labels",
    "Angle Type Labels",
    "Dihedral Type Labels",
    "Improper Type Labels",
    "Ellipsoids",
    "Lines",
    "Triangles",
    "Bodies",
)

# LAMMPS styles the converter can translate.  LAMMPS (write_data) labels sections
# with the style, for example "Angle Coeffs # harmonic".
SUPPORTED_STYLES = {
    "Pair Coeffs": ("lj/cut", "lj/cut/coul/cut", "lj/cut/coul/long", "lj/cut/coul/msm"),
    "Bond Coeffs": ("harmonic",),
    "Angle Coeffs": ("harmonic", "fourier"),
    "Dihedral Coeffs": ("fourier", "harmonic", "charmm", "opls"),
    "Improper Coeffs": ("cvff", "fourier"),
    "Atoms": ("full",),
}
ACCELERATOR_SUFFIXES = ("/gpu", "/intel", "/kk", "/omp", "/opt")

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
logger = logging.getLogger(__name__)


# ============================================================================
# HELPER FUNCTIONS (MODULE LEVEL)
# ============================================================================

def get_atomic_number(atom_name, element_map):
    # Resolve a GROMACS atomtype name (e.g., "c3") to an atomic number via element_map.
    if atom_name not in element_map:
        raise ValueError(f"Missing element_map entry for atomtype '{atom_name}'")
    elem = element_map[atom_name].upper()
    if elem not in ATOMIC_NUMBERS:
        raise ValueError(f"Unsupported element '{elem}'")
    return ATOMIC_NUMBERS[elem]


def get_element_symbol(atom_type, type_name_map, element_map):
    # Get element symbol for a given atom type
    atomtype_name = type_name_map.get(atom_type, None)
    if atomtype_name is None:
        raise ValueError(f"Missing type_name_map entry for atom type {atom_type}")
    return element_map[atomtype_name].upper()


def generate_atom_name(resname, local_index, atom_type, type_name_map, element_map):
    """Generate atom name using just the element symbol.

    Format: element only (H, C, O, N, CL, etc.)
    Simple and always fits within 5-char GRO limit.
    GROMACS uses atom indices internally, so duplicate names are fine.
    """
    try:
        element = get_element_symbol(atom_type, type_name_map, element_map)
    except (ValueError, KeyError):
        element = resname[0] if resname else "X"
    
    return element


def make_unique_atom_name(base_name, serial, width=5):
    """Build an atom name that stays within the GRO width limit."""
    base = "".join(ch for ch in str(base_name) if ch.isalnum() or ch == "_") or "X"
    suffix = str(serial)

    if len(suffix) >= width:
        return suffix[-width:]

    return f"{base[:width - len(suffix)]}{suffix}"


def build_residue_local_atom_names(atoms, res_assign, type_name_map, element_map):
    """Assign unique atom names within each residue using element-based prefixes."""
    atom_names = {}
    residue_name_counts = {}

    for aid, molid, atype, q, x, y, z in atoms:
        resnr, resname, local = res_assign[aid]
        residue_key = (resnr, resname)
        base_name = generate_atom_name(resname, local, atype, type_name_map, element_map)

        per_residue = residue_name_counts.setdefault(residue_key, {})
        per_residue[base_name] = per_residue.get(base_name, 0) + 1

        atom_names[aid] = make_unique_atom_name(base_name, per_residue[base_name])

    return atom_names


def format_gro_name(name, width=5, keep_tail=False):
    # Normalize names for strict fixed-width GRO fields.
    # Keep underscores so atom names stay consistent between .itp and .gro.
    s = "".join(ch for ch in str(name) if ch.isalnum() or ch == "_") or "X"
    if len(s) > width:
        s = s[-width:] if keep_tail else s[:width]
    return f"{s:>{width}s}"


def is_section_header_line(line):
    # Return True if a stripped line looks like a LAMMPS section header.
    s = line.strip()
    return any(s == h or s.startswith(h + " ") for h in SECTION_HEADERS)


def read_section(lines, key):
    # Return the non-blank content lines for a named LAMMPS section (e.g., "Atoms", "Bonds").
    for i, line in enumerate(lines):
        if line.strip().startswith(key):
            out = []
            j = i + 1
            # Skip blank lines after header
            while j < len(lines) and not lines[j].strip():
                j += 1
            # Collect lines until the next section header; allow internal blank lines.
            while j < len(lines):
                s = lines[j].strip()
                if is_section_header_line(s):
                    break
                if s:
                    out.append(lines[j])
                j += 1
            return out
    return []


def iter_data_lines(section_lines):
    # Yield only non-empty, non-comment lines from a section.
    for line in section_lines:
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        yield s


def has_data_lines(section_lines):
    # True when a section contains at least one non-comment data line.
    return any(True for _ in iter_data_lines(section_lines))


def parse_box_from_header(lines):
    # Read x/y/z box bounds from the header and return box lengths in nm.
    xlo = xhi = ylo = yhi = zlo = zhi = None
    for line in lines:
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        if s.startswith("Masses"):
            break
        t = s.split()
        if len(t) == 4:
            if t[2] == "xlo" and t[3] == "xhi":
                xlo, xhi = float(t[0]), float(t[1])
            elif t[2] == "ylo" and t[3] == "yhi":
                ylo, yhi = float(t[0]), float(t[1])
            elif t[2] == "zlo" and t[3] == "zhi":
                zlo, zhi = float(t[0]), float(t[1])

    if None in (xlo, xhi, ylo, yhi, zlo, zhi):
        raise RuntimeError("Box bounds (xlo/xhi/ylo/yhi/zlo/zhi) not found in data file")

    # Convert Angstrom to nm
    return (
        (xhi - xlo) * ANGSTROM_TO_NM,
        (yhi - ylo) * ANGSTROM_TO_NM,
        (zhi - zlo) * ANGSTROM_TO_NM
    )


def normalize_blocks(sizes, names, counts=None):
    # Normalize residue block definitions to tuples and validate consistent lengths.
    if isinstance(sizes, int):
        sizes = (sizes,)
    if isinstance(names, str):
        names = (names,)
    if isinstance(counts, int):
        counts = (counts,)
    if len(sizes) != len(names):
        raise ValueError("residue_block_sizes and residue_block_names must have same length")
    if counts is None:
        raise ValueError("residue_block_counts is required and must have the same length as residue_block_sizes")
    if len(sizes) != len(counts):
        raise ValueError("residue_block_counts must have same length as residue_block_sizes")

    sizes = tuple(map(int, sizes))
    names = tuple(map(str, names))
    counts = tuple(map(int, counts))

    for i, count in enumerate(counts, 1):
        if count <= 0:
            raise ValueError(f"Residue count {i} is invalid: {count} (must be > 0)")

    return sizes, names, counts


def expand_residue_blocks(sizes, names, counts):
    # Expand compact residue definitions, e.g. sizes=(21, 12), counts=(1, 2) -> (21, 12, 12).
    expanded_sizes = []
    expanded_names = []
    for size, name, count in zip(sizes, names, counts):
        expanded_sizes.extend([size] * count)
        expanded_names.extend([name] * count)
    return tuple(expanded_sizes), tuple(expanded_names)


def build_residue_assignment(n_atoms, sizes, names, repeat=False):
    """
    Assign each atom ID to (resnr, resname, local_index).
    If repeat is True, the residue block pattern is repeated until all atoms are assigned.
    Otherwise, the blocks are consumed once; assumes sum(sizes) == n_atoms.
    """
    assignment = {}
    aid, resnr, block_idx = 1, 1, 0

    if repeat:
        pattern_atoms = sum(sizes)
        if pattern_atoms <= 0:
            raise ValueError("Repeat residue pattern must contain a positive number of atoms")
        if n_atoms % pattern_atoms != 0:
            raise ValueError(
                "repeat=True requires a whole-number count of full residue patterns. "
                f"Pattern size: {pattern_atoms} atoms; system size: {n_atoms} atoms."
            )
        while aid <= n_atoms:
            size = sizes[block_idx % len(sizes)]
            name = names[block_idx % len(names)]
            for local in range(1, size + 1):
                if aid > n_atoms:
                    break
                assignment[aid] = (resnr, name, local)
                aid += 1
            resnr += 1
            block_idx += 1
    else:
        for size, name in zip(sizes, names):
            for local in range(1, size + 1):
                assignment[aid] = (resnr, name, local)
                aid += 1
            resnr += 1

    return assignment


def find_1_4_pairs_bfs(n_atoms, edges):
    # Compute 1-4 pairs: atom pairs separated by exactly 3 bonds, using a BFS per atom.
    # Optimized to avoid O(N) scans per atom by collecting distance-3 nodes on the fly.
    adj = [[] for _ in range(n_atoms + 1)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)

    pairs = []
    seen = [0] * (n_atoms + 1)
    dist = [0] * (n_atoms + 1)
    epoch = 0

    for start in range(1, n_atoms + 1):
        epoch += 1
        queue = deque([start])
        seen[start] = epoch
        dist[start] = 0

        while queue:
            u = queue.popleft()
            if dist[u] == 3:
                continue
            for v in adj[u]:
                if seen[v] == epoch:
                    continue
                seen[v] = epoch
                dist[v] = dist[u] + 1
                if dist[v] == 3:
                    if v > start:
                        pairs.append((start, v))
                else:
                    queue.append(v)

    return pairs


def find_1_4_pairs_networkx(n_atoms, edges):
    # Alternative 1-4 pair finder using NetworkX shortest path lengths (requires `networkx`).
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(1, n_atoms + 1))
    G.add_edges_from(edges)

    pairs = set()
    for u in range(1, n_atoms + 1):
        sp = nx.single_source_shortest_path_length(G, u, cutoff=3)
        for v, d in sp.items():
            if d == 3 and u < v:
                pairs.add((u, v))

    return sorted(pairs)


def validate_header_box(lines):
    """Validate that box dimensions are present and properly formatted."""
    box_found = {"x": False, "y": False, "z": False}
    
    for line in lines:
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        if s.startswith("Masses"):
            break
        
        t = s.split()
        if len(t) == 4:
            if t[2] == "xlo" and t[3] == "xhi":
                try:
                    xlo, xhi = float(t[0]), float(t[1])
                    if xhi <= xlo:
                        raise ValueError(f"Invalid box dimensions: xhi ({xhi}) <= xlo ({xlo})")
                    box_found["x"] = True
                except ValueError:
                    raise ValueError(f"Invalid box dimension format: {s}")
            elif t[2] == "ylo" and t[3] == "yhi":
                try:
                    ylo, yhi = float(t[0]), float(t[1])
                    if yhi <= ylo:
                        raise ValueError(f"Invalid box dimensions: yhi ({yhi}) <= ylo ({ylo})")
                    box_found["y"] = True
                except ValueError:
                    raise ValueError(f"Invalid box dimension format: {s}")
            elif t[2] == "zlo" and t[3] == "zhi":
                try:
                    zlo, zhi = float(t[0]), float(t[1])
                    if zhi <= zlo:
                        raise ValueError(f"Invalid box dimensions: zhi ({zhi}) <= zlo ({zlo})")
                    box_found["z"] = True
                except ValueError:
                    raise ValueError(f"Invalid box dimension format: {s}")
    
    missing = [dim for dim, found in box_found.items() if not found]
    if missing:
        raise ValueError(f"Missing box dimensions for: {', '.join(missing)}")
    
    return True


def validate_header_settings(lines):
    """Reject header settings that the converter cannot represent."""
    units = re.search(r"\bunits\s*=\s*(\S+)", lines[0]) if lines else None
    if units and units.group(1).rstrip(",") != "real":
        raise ValueError(
            f"Unsupported LAMMPS units '{units.group(1)}': only 'real' units are converted."
        )
    for line in lines:
        s = line.split("#", 1)[0].strip()
        if s.startswith("Masses"):
            break
        t = s.split()
        if t[3:] == ["xy", "xz", "yz"] and any(float(value) != 0.0 for value in t[:3]):
            raise ValueError(
                f"Triclinic boxes are not supported (xy xz yz = {' '.join(t[:3])}): "
                "the tilt would be lost in the GROMACS box."
            )


def validate_section_counts(lines):
    """Reject files whose sections do not match the header, for example truncated files."""
    for line in lines[1:]:
        title = line.split("#", 1)[0].strip()
        if title in UNSUPPORTED_SECTIONS:
            raise ValueError(f"Unsupported LAMMPS data section '{title}'.")

    declared = {}
    for line in lines[1:]:
        s = line.split("#", 1)[0].strip()
        if s.startswith("Masses"):
            break
        t = s.split()
        if len(t) == 2 and t[1] in ("atoms", "bonds", "angles", "dihedrals", "impropers"):
            declared[t[1]] = int(t[0])

    errors = []
    for keyword in ("atoms", "bonds", "angles", "dihedrals", "impropers"):
        section = keyword.capitalize()
        found = sum(1 for _ in iter_data_lines(read_section(lines, section)))
        expected = declared.get(keyword, 0)
        if found != expected:
            errors.append(f"the header declares {expected} {keyword}, but the {section} section has {found}")
    if errors:
        raise ValueError("Incomplete or inconsistent data file: " + "; ".join(errors) + ".")

    if has_data_lines(read_section(lines, "Velocities")):
        logger.warning("Velocities are not converted; system.gro contains coordinates only.")


def read_style_labels(lines):
    """Return {section: style} from LAMMPS section labels; None where unlabelled."""
    labels = {}
    for key in SUPPORTED_STYLES:
        for line in lines:
            if line.strip().startswith(key):
                words = line.split("#", 1)[1].split() if "#" in line else []
                style = words[0].lower() if words else None
                if style and style.endswith(ACCELERATOR_SUFFIXES):
                    style = style.rsplit("/", 1)[0]
                labels[key] = style
                break
    return labels


def validate_style_labels(lines, dihedral_funct=1, script_styles=None):
    """Reject unsupported section styles and report the styles assumed elsewhere."""
    labels = read_style_labels(lines)
    if script_styles:
        labels = _merge_styles(labels, script_styles)
    for key, style in labels.items():
        if style is not None and style not in SUPPORTED_STYLES[key]:
            raise ValueError(
                f"Unsupported LAMMPS style '{style}' in section '{key}'. "
                f"Supported: {', '.join(SUPPORTED_STYLES[key])}."
            )

    dihedral = labels.get("Dihedral Coeffs")
    if dihedral == "opls" and dihedral_funct != 3:
        raise ValueError("Dihedral style 'opls' requires --dihedral-funct 3.")
    if dihedral not in (None, "opls") and dihedral_funct == 3:
        raise ValueError(
            f"--dihedral-funct 3 converts OPLS dihedrals, but the data file uses '{dihedral}'."
        )

    unlabelled = [key for key, style in labels.items() if style is None]
    if unlabelled:
        assumed = {
            "Pair Coeffs": "lj/cut",
            "Bond Coeffs": "harmonic",
            "Angle Coeffs": "harmonic (3 columns) or fourier (5 columns)",
            "Dihedral Coeffs": (
                "opls" if dihedral_funct == 3
                else "harmonic, charmm or fourier by column count"
            ),
            "Improper Coeffs": "cvff (4 columns) or fourier (5 or 6 columns)",
            "Atoms": "full",
        }
        logger.warning(
            "The data file does not name the LAMMPS style of some sections. "
            "Check these assumptions against your LAMMPS input script: "
            + "; ".join(f"{key}: {assumed[key]}" for key in unlabelled)
        )
    return labels


def _is_integer(text):
    return text.lstrip("+-").isdigit()


def dihedral_row_style(parts, style=None):
    """Return the style of one non-OPLS dihedral row, inferring it if unlabelled."""
    if style is not None:
        return style
    if len(parts) == 4:
        return "harmonic"
    if len(parts) == 5:
        # charmm is "id K n d weight"; one fourier term is "id 1 K n d".
        if not _is_integer(parts[1]) or int(parts[1]) != 1:
            return "charmm"
        try:
            # LAMMPS requires integer n >= 0 and d, and a weight between 0 and 1.
            fits_charmm = (
                _is_integer(parts[2]) and int(parts[2]) >= 0
                and _is_integer(parts[3]) and 0.0 <= float(parts[4]) <= 1.0
            )
        except ValueError:
            fits_charmm = False
        if fits_charmm:
            raise ValueError(
                f"Ambiguous Dihedral Coeffs row '{' '.join(parts)}': it fits both charmm and "
                "fourier. Label the section, for example 'Dihedral Coeffs # charmm'."
            )
    return "fourier"


def validate_section_format(lines, section_name, expected_columns=None):
    """Validate that a section has the correct format and expected number of columns."""
    section_lines = read_section(lines, section_name)
    
    if not section_lines:
        return [f"Section '{section_name}' not found"]
    
    errors = []
    for i, line in enumerate(section_lines, 1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
            
        parts = stripped.split()
        if expected_columns and len(parts) < expected_columns:
            errors.append(f"{section_name} line {i}: expected >= {expected_columns} columns, got {len(parts)}: '{stripped}'")
            
        # Validate numeric columns (skip first column which is usually an ID)
        if section_name == "Masses":
            try:
                int(parts[0])  # atom type ID
                float(parts[1])  # mass
            except (ValueError, IndexError):
                errors.append(f"{section_name} line {i}: invalid mass format: '{stripped}' (hint: id mass)")
        
        elif section_name == "Atoms":
            try:
                int(parts[0])  # atom ID
                int(parts[1])  # molecule ID
                int(parts[2])  # atom type
                float(parts[3])  # charge
                float(parts[4])  # x
                float(parts[5])  # y
                float(parts[6])  # z
            except (ValueError, IndexError):
                errors.append(f"{section_name} line {i}: invalid atom format in first 7 columns: '{stripped}' (hint: id mol type q x y z)")
    
    return errors if errors else True


def validate_pair_coeffs(section_lines):
    """Validate Pair Coeffs lines: id epsilon sigma (exactly 3 columns)."""
    errors = []
    for i, line in enumerate(section_lines, 1):
        s = line.split("#", 1)[0].strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != 3:
            errors.append(f"Pair Coeffs line {i}: expected 3 columns (id epsilon sigma), got {len(parts)}: '{s}' (per-type cutoffs and separate 1-4 parameters are not supported)")
            continue
        try:
            int(parts[0])
            float(parts[1])
            float(parts[2])
        except ValueError:
            errors.append(f"Pair Coeffs line {i}: non-numeric epsilon/sigma: '{s}' (hint: id epsilon sigma)")
    return errors if errors else True


def validate_bond_coeffs(section_lines):
    """Validate Bond Coeffs lines: id k r0 (exactly 3 columns)."""
    errors = []
    for i, line in enumerate(section_lines, 1):
        s = line.split("#", 1)[0].strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != 3:
            errors.append(f"Bond Coeffs line {i}: expected 3 columns (id k r0), got {len(parts)}: '{s}' (only harmonic bonds are supported)")
            continue
        try:
            int(parts[0])
            float(parts[1])
            float(parts[2])
        except ValueError:
            errors.append(f"Bond Coeffs line {i}: non-numeric k or r0: '{s}' (hint: id k r0)")
    return errors if errors else True


def validate_angle_coeffs(section_lines):
    """Validate harmonic or UFF4MOF Fourier angle coefficients."""
    errors = []
    for i, line in enumerate(section_lines, 1):
        s = line.split("#", 1)[0].strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) not in (3, 5):
            errors.append(f"Angle Coeffs line {i}: expected 3 columns (harmonic) or 5 columns (Fourier id K C0 C1 C2), got {len(parts)}: '{s}'")
            continue
        try:
            int(parts[0])
            for value in parts[1:]:
                float(value)
        except ValueError:
            errors.append(f"Angle Coeffs line {i}: non-numeric coefficient: '{s}'")
    return errors if errors else True


def convert_opls_to_rb(k1, k2, k3, k4):
    """Convert OPLS dihedral coefficients (K1-K4) to Ryckaert-Bellemans format (C0-C5).
    
    LAMMPS OPLS format uses K values that are directly equivalent to GROMACS F values.
    (The 0.5 factor in the LAMMPS potential formula is already accounted for in K.)
    
    RB format: V = C0 + C1*cos(psi) + C2*cos^2(psi) + C3*cos^3(psi) + C4*cos^4(psi) + C5*cos^5(psi)
    where psi = phi - 180 (RB uses trans=0 convention)
    
    Conversion formulas (from GROMACS manual):
    C0 = F2 + (F1 + F3)/2
    C1 = (-F1 + 3*F3)/2
    C2 = -F2 + 4*F4
    C3 = -2*F3
    C4 = -4*F4
    C5 = 0
    
    Where F1=K1, F2=K2, F3=K3, F4=K4
    """
    f1, f2, f3, f4 = k1, k2, k3, k4
    
    c0 = f2 + (f1 + f3) / 2
    c1 = (-f1 + 3 * f3) / 2
    c2 = -f2 + 4 * f4
    c3 = -2 * f3
    c4 = -4 * f4
    c5 = 0.0
    
    return c0, c1, c2, c3, c4, c5


def fourier_to_gromos_exact(k, c0, c1, c2, tolerance=1.0e-4):
    """Map a representable LAMMPS Fourier angle to GROMACS function 2.

    GROMACS function 2 is 1/2*k*(cos(theta)-cos(theta0))**2.  It is exactly
    equivalent to K*(C0+C1*cos(theta)+C2*cos(2*theta)) only when
    C0=C2+C1**2/(8*C2).  Refuse other coefficient sets instead of fitting them.
    The tolerance allows for coefficients written with about five decimals.  An
    accepted mismatch shifts the energy by a constant, which the caller reports
    (see ``fourier_angle_offset``), and does not affect forces.
    """
    if c2 == 0.0:
        if c1 == 0.0 and abs(c0) <= tolerance:
            return 0.0, 0.0
        raise ValueError(
            "Fourier angle is not exactly representable by GROMACS function 2 "
            "because C2 is zero; provide a compatible angle form or explicit mapping."
        )
    expected_c0 = c2 + (c1 * c1) / (8.0 * c2)
    if abs(c0 - expected_c0) > tolerance * max(1.0, abs(c0), abs(expected_c0)):
        raise ValueError(
            "Fourier angle is not exactly representable by GROMACS function 2: "
            f"C0={c0:.8g}, expected {expected_c0:.8g} from C1/C2."
        )
    cos_theta0 = -c1 / (4.0 * c2)
    if abs(cos_theta0) > 1.0 + tolerance:
        raise ValueError(
            "Fourier angle equilibrium cosine is outside [-1, 1]; "
            "an exact GROMACS function-2 mapping is unavailable."
        )
    cos_theta0 = max(-1.0, min(1.0, cos_theta0))
    theta0 = math.degrees(math.acos(cos_theta0))
    return 4.0 * k * c2 * KCAL_TO_KJ, theta0


def fourier_angle_offset(k, c0, c1, c2):
    """Return the constant energy per angle (kJ/mol) that function 2 cannot represent."""
    expected_c0 = c2 + (c1 * c1) / (8.0 * c2) if c2 else 0.0
    return k * (c0 - expected_c0) * KCAL_TO_KJ


def fourier_improper_to_harmonic(k, c0, c1, c2, tolerance=1.0e-8):
    """Convert one UFF Fourier out-of-plane term to a GROMACS harmonic improper.

    Only E = K*(1 - cos(omega)) is supported (C0=1, C1=-1, C2=0), written with
    the central atom first, as LAMMPS requires.  The result is a small-angle
    approximation, not an exact mapping.

    If the central atom sits a height h above the plane of three neighbours at
    equal bond length r, each out-of-plane angle is omega = 3h/r and the GROMACS
    improper angle is xi = 2h/r.  One LAMMPS term is then K*omega**2/2 = 4.5*K*(h/r)**2
    and the GROMACS term is k*xi**2/2 = 2*k*(h/r)**2, so k = 2.25*K per omega.
    LAMMPS sums all three omega angles when its ``all`` flag is nonzero; the caller
    then writes three impropers (see ``harmonic_improper_atoms``).
    """
    if not (
        abs(c0 - 1.0) <= tolerance
        and abs(c1 + 1.0) <= tolerance
        and abs(c2) <= tolerance
    ):
        raise ValueError(
            "Unsupported Fourier improper coefficients: only the UFF form "
            "C0=1, C1=-1, C2=0 has a harmonic mapping, got "
            f"C0={c0:g}, C1={c1:g}, C2={c2:g}."
        )
    return 0.0, 2.25 * k * KCAL_TO_KJ


def harmonic_improper_atoms(i, j, k, m, all_angles):
    """Return the GROMACS impropers that replace one LAMMPS Fourier improper.

    With ``all_angles`` the outer atoms are permuted cyclically, so that all three
    contribute equally.  A single improper with the summed constant has the same
    small-angle energy but much larger force errors when bond lengths differ.
    """
    if all_angles:
        return [(i, j, k, m), (i, k, m, j), (i, m, j, k)]
    return [(i, j, k, m)]


def combine_pair_lj_parameters(first, second, comb_rule):
    """Return explicit GROMACS sigma/epsilon pair parameters."""
    sigma_i, epsilon_i = first
    sigma_j, epsilon_j = second
    if comb_rule == 2:
        return (0.5 * (sigma_i + sigma_j), (epsilon_i * epsilon_j) ** 0.5)
    if comb_rule == 3:
        return ((sigma_i * sigma_j) ** 0.5, (epsilon_i * epsilon_j) ** 0.5)
    raise ValueError(f"Unsupported combination rule for explicit pairs: {comb_rule}")


def validate_dihedral_coeffs(section_lines, dihedral_funct=1, style=None):
    """Validate Dihedral Coeffs lines based on dihedral_funct parameter.
    
    If dihedral_funct=3: expects OPLS format (id k1 k2 k3 k4)
    Otherwise: expects periodic format (id nterms (k mult phi)*) or
    LAMMPS harmonic form (id K d n), or CHARMM form (id K n d weight),
    which are converted to periodic terms.
    """
    if not section_lines:
        return True
    
    errors = []
    if dihedral_funct == 3:
        # OPLS style: id k1 k2 k3 k4 (5 columns total)
        for i, line in enumerate(section_lines, 1):
            s = line.split("#", 1)[0].strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) != 5:
                errors.append(f"Dihedral Coeffs line {i}: OPLS style requires 5 columns (id k1 k2 k3 k4), got {len(parts)}: '{s}'")
                continue
            try:
                int(parts[0])  # dihedral type ID
                for j in range(1, 5):
                    float(parts[j])  # k1-k4
            except ValueError:
                errors.append(f"Dihedral Coeffs line {i}: non-numeric coefficients: '{s}' (hint: id k1 k2 k3 k4)")
    else:
        # Periodic style: id nterms (k mult phi)*
        for i, line in enumerate(section_lines, 1):
            s = line.split("#", 1)[0].strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            row_style = dihedral_row_style(parts, style)
            if row_style == "charmm":
                try:
                    if len(parts) != 5:
                        raise ValueError
                    int(parts[0])
                    float(parts[1])
                    int(parts[2])
                    float(parts[3])
                    float(parts[4])
                except ValueError:
                    errors.append(f"Dihedral Coeffs line {i}: invalid CHARMM form (id K n d weight): '{s}'")
                continue
            if row_style == "harmonic":
                try:
                    if len(parts) != 4:
                        raise ValueError
                    int(parts[0])
                    float(parts[1])
                    int(parts[2])
                    int(parts[3])
                except ValueError:
                    errors.append(f"Dihedral Coeffs line {i}: invalid harmonic form (id K d n): '{s}'")
                continue
            if len(parts) < 2:
                errors.append(f"Dihedral Coeffs line {i}: expected >= 2 columns (id nterms), got {len(parts)}: '{s}'")
                continue
            try:
                dtype = int(parts[0])
                nterms = int(parts[1])
            except ValueError:
                errors.append(f"Dihedral Coeffs line {i}: non-numeric id or nterms: '{s}'")
                continue

            expected = 2 + 3 * nterms
            if len(parts) != expected:
                errors.append(
                    f"Dihedral Coeffs line {i}: expected {expected} columns for {nterms} terms, got {len(parts)}: '{s}' (hint: id nterms k mult phi ...)"
                )
                continue

            idx = 2
            for term in range(nterms):
                try:
                    float(parts[idx])      # k
                    int(parts[idx + 1])    # mult
                    float(parts[idx + 2])  # phi
                except ValueError:
                    errors.append(
                        f"Dihedral Coeffs line {i}: non-numeric term {term + 1} (k mult phi) starting at column {idx + 1}: '{s}'"
                    )
                    break
                idx += 3
    return errors if errors else True


def validate_improper_coeffs(section_lines):
    """Validate CVFF or UFF4MOF Fourier improper coefficients."""
    errors = []
    for i, line in enumerate(section_lines, 1):
        s = line.split("#", 1)[0].strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) not in (4, 5, 6):
            errors.append(f"Improper Coeffs line {i}: expected 4 columns (CVFF) or 5-6 columns (Fourier id K C0 C1 C2 [all]), got {len(parts)}: '{s}'")
            continue
        try:
            int(parts[0])
            if len(parts) == 4:
                float(parts[1])
                int(parts[2])
                int(parts[3])
            else:
                for value in parts[1:5]:
                    float(value)
                int(parts[5] if len(parts) == 6 else 1)
        except ValueError:
            errors.append(f"Improper Coeffs line {i}: non-numeric coefficient: '{s}'")
    return errors if errors else True


def validate_coefficient_consistency(lines):
    """Validate that each bonded section has its matching coefficient section and vice versa."""
    mapping = {
        "Bonds": "Bond Coeffs",
        "Angles": "Angle Coeffs",
        "Dihedrals": "Dihedral Coeffs",
        "Impropers": "Improper Coeffs",
    }
    errors = []
    
    for bonded_section, coeff_section in mapping.items():
        bonded_present = has_data_lines(read_section(lines, bonded_section))
        coeff_present = has_data_lines(read_section(lines, coeff_section))
        
        if bonded_present and not coeff_present:
            errors.append(f"Found {bonded_section} section but missing {coeff_section} section")
        if coeff_present and not bonded_present:
            errors.append(f"Found {coeff_section} section but no corresponding {bonded_section} section")
    
    return errors if errors else True


def validate_residue_assignment(n_atoms, sizes, names, repeat=False):
    """Validate residue assignment parameters."""
    if sizes is None and names is None:
        return True  # Default assignment
    
    if len(sizes) != len(names):
        raise ValueError(f"residue_sizes ({len(sizes)}) and residue_names ({len(names)}) must have same length")
    
    total_atoms = sum(sizes)
    if total_atoms > n_atoms:
        raise ValueError(f"Residue assignment requires {total_atoms} atoms but only {n_atoms} atoms found")
    if total_atoms <= 0:
        raise ValueError("Residue sizes must sum to a positive number")
    if total_atoms < n_atoms and not repeat:
        raise ValueError(
            "Residue assignment covers only "
            f"{total_atoms} atoms but {n_atoms} atoms found. "
            "Residue sizes must sum to exactly n_atoms, or use --repeat to extend pattern"
        )
    if repeat and total_atoms < n_atoms and n_atoms % total_atoms != 0:
        raise ValueError(
            "Repeat residue assignment requires a full number of residue patterns. "
            f"Pattern size: {total_atoms} atoms; system size: {n_atoms} atoms. "
            "Adjust residue sizes/counts or disable --repeat."
        )
    
    # Check for invalid sizes
    for i, size in enumerate(sizes):
        if size <= 0:
            raise ValueError(f"Residue size {i+1} is invalid: {size} (must be > 0)")
    
    # Check for empty names
    for i, name in enumerate(names):
        if not name or not name.strip():
            raise ValueError(f"Residue name {i+1} is empty")
    
    # Warn if --repeat is redundant
    if repeat and total_atoms == n_atoms:
        logger.warning("--repeat is redundant: residue pattern size equals total atoms. Pattern will execute exactly once.")
    
    return True


def validate_atom_type_consistency(atoms, masses):
    """Validate that all atoms reference valid atom types."""
    atom_types = set()
    for atom_line in iter_data_lines(atoms):
        parts = atom_line.split()
        if len(parts) >= 3:
            try:
                atom_types.add(int(parts[2]))  # atom type column
            except ValueError:
                raise ValueError(f"Invalid atom type in line: '{atom_line}'")
    
    mass_types = set(masses.keys())
    
    # Check for atom types without mass definitions
    missing_masses = atom_types - mass_types
    if missing_masses:
        raise ValueError(f"Atoms reference undefined atom types: {sorted(missing_masses)}")
    
    # Check for mass definitions not used by any atoms
    unused_masses = mass_types - atom_types
    if unused_masses:
        logger.warning(f"Unused atom type definitions: {sorted(unused_masses)}")
    
    return True


def validate_bonded_connectivity(atoms, bonds, angles, dihedrals, impropers):
    """Validate that bonded interactions reference valid atom IDs."""
    if not atoms:
        return True
    
    atom_ids = set()
    for atom_line in iter_data_lines(atoms):
        parts = atom_line.split()
        if len(parts) >= 1:
            try:
                atom_ids.add(int(parts[0]))
            except ValueError:
                raise ValueError(f"Invalid atom ID in line: '{atom_line}'")
    
    def check_section(section_lines, section_name, num_atoms):
        if not section_lines:
            return True
        
        for i, line in enumerate(iter_data_lines(section_lines), 1):
            parts = line.split()
            # Format: interaction_id type_id atom1 atom2 [atom3] [atom4]
            expected_cols = 2 + num_atoms  # interaction_id + type_id + atom IDs
            if len(parts) < expected_cols:
                raise ValueError(f"{section_name} line {i}: Expected at least {expected_cols} columns, got {len(parts)}")
            
            # Check atom IDs (start at index 2, after interaction_id and type_id)
            for j in range(2, 2 + num_atoms):
                try:
                    atom_id = int(parts[j])
                except ValueError:
                    raise ValueError(f"{section_name} line {i}: Invalid atom ID '{parts[j]}'")
                if atom_id not in atom_ids:
                    raise ValueError(f"{section_name} line {i}: Atom ID {atom_id} not found in Atoms section")
        
        return True
    
    # Validate each bonded section
    check_section(bonds, "Bonds", 2)      # bond: 2 atom IDs
    check_section(angles, "Angles", 3)    # angle: 3 atom IDs
    check_section(dihedrals, "Dihedrals", 4)  # dihedral: 4 atom IDs
    check_section(impropers, "Impropers", 4)   # improper: 4 atom IDs
    
    return True


def validate_atom_types(masses, type_name_map):
    # Ensure every LAMMPS atom type ID (from Masses) maps to a GROMACS atomtype name.
    missing = set(masses.keys()) - set(type_name_map.keys())
    if missing:
        raise ValueError(
            f"type_name_map missing atom types: {sorted(missing)}\n"
            f"Add mappings for these LAMMPS type IDs to type_name_map."
        )


def validate_contiguous_atom_ids(atom_records):
    # Enforce contiguous 1..N atom IDs required by residue assignment and BFS pair generation.
    ids = sorted(aid for aid, *_ in atom_records)
    n_atoms = len(ids)
    expected = list(range(1, n_atoms + 1))
    if ids != expected:
        missing = sorted(set(expected) - set(ids))
        extras = sorted(set(ids) - set(expected))
        raise ValueError(
            "Atom IDs must be contiguous and 1-based (expected 1..N). "
            f"Found range {ids[0] if ids else 'NA'}..{ids[-1] if ids else 'NA'} "
            f"for N={n_atoms}. Missing IDs: {missing[:10]}"
            f"{'...' if len(missing) > 10 else ''}. "
            f"Out-of-range IDs: {extras[:10]}{'...' if len(extras) > 10 else ''}."
        )


def _sorted_copy_path(infile):
    # Place `sorted_<basename>` alongside the input file.
    in_dir = os.path.dirname(os.path.abspath(infile))
    base = os.path.basename(infile)
    return os.path.join(in_dir, f"sorted_{base}")


def _find_section_bounds(lines, key):
    # Return (start_idx, end_idx) of the content region for a section key, excluding header/blank lines.
    for i, line in enumerate(lines):
        if line.strip().startswith(key):
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            start = j
            while j < len(lines):
                if is_section_header_line(lines[j]):
                    break
                j += 1
            end = j
            return start, end
    return None


def write_sorted_lammps_data_copy(infile, preview_lines=3):
    # Write `sorted_<infile>` where key sections are sorted by their leading numeric IDs.
    with open(infile) as f:
        lines = f.readlines()

    section_keys = [
        "Masses",
        "Pair Coeffs",
        "Bond Coeffs",
        "Angle Coeffs",
        "Dihedral Coeffs",
        "Improper Coeffs",
        "Atoms",
        "Bonds",
        "Angles",
        "Dihedrals",
        "Impropers",
    ]

    preview = {}
    for key in section_keys:
        bounds = _find_section_bounds(lines, key)
        if bounds is None:
            continue
        start, end = bounds
        segment = lines[start:end]

        pending = []
        sortable = []
        for line in segment:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                pending.append(line)
                continue
            first = stripped.split()[0]
            try:
                idx = int(first)
            except ValueError:
                pending.append(line)
                continue
            sortable.append((idx, pending + [line]))
            pending = []

        sortable.sort(key=lambda x: x[0])
        sorted_segment = []
        for _, block in sortable:
            sorted_segment.extend(block)
        sorted_segment.extend(pending)
        lines[start:end] = sorted_segment

        if preview_lines and sorted_segment:
            preview[key] = [l.rstrip("\n") for l in sorted_segment[:preview_lines]]

    outpath = _sorted_copy_path(infile)
    with open(outpath, "w") as f:
        f.write("".join(lines))

    logger.info(f"Wrote {outpath}")
    for key, plines in preview.items():
        logger.info(f"Preview ({key}):")
        for pl in plines:
            logger.info(f"  {pl}")

    return outpath


def _include_path(target, topol_outfile):
    """Return ``target`` as GROMACS resolves it: relative to the .top file."""
    topol_dir = os.path.dirname(os.path.abspath(topol_outfile))
    try:
        path = os.path.relpath(os.path.abspath(target), topol_dir)
    except ValueError:  # different drives on Windows
        path = os.path.abspath(target)
    return path.replace(os.sep, "/")


# ============================================================================
# MAIN CONVERSION FUNCTION
# ============================================================================

def build_gromacs_itps_and_gro_from_lammps(
    infile,
    # Type mappings (use defaults if None)
    type_name_map=None,
    element_map=None,
    # Output files
    forcefield_outfile="forcefield.itp",
    itp_outfile=None,
    topol_outfile="topol.top",
    gro_outfile="system.gro",
    # System parameters
    system_name="SYSTEM",
    molecule_name="MOL",
    nrexcl=3,
    # Required: (nbfunc, comb-rule, gen-pairs, fudgeLJ, fudgeQQ), for example
    # forcefield_profile_defaults("amber"). Must match pair_modify mix and special_bonds.
    defaults=None,
    # Residue layout: residue_block_sizes and residue_block_names are required.
    # Each defines a block of atoms (e.g. sizes=(73, 31), names=("PVA", "GLU")).
    # residue_block_counts is required and compactly repeats each definition before assignment.
    residue_block_sizes=None,
    residue_block_names=None,
    residue_block_counts=None,
    # Function types for bonded interactions (GROMACS funct column)
    bond_funct=1,      # only 1 (harmonic) is supported
    angle_funct=1,     # only 1; Fourier angles use function 2 automatically
    dihedral_funct=1,  # 1=proper, 3=Ryckaert-Bellemans, 9=multi, etc.
    improper_funct=4,  # 4 for CVFF; Fourier impropers use function 2 automatically
    pairs_funct=1,     # 1=LJ-14, 2=explicit per-pair Coulomb/LJ
    pairs_fudge_qq=None,
    pairs_fudge_lj=None,
    pairs_method="bfs",
    repeat_residue_blocks=False,
    # Validation
    total_charge_tolerance=1e-6,
    # LAMMPS input script; if given, its styles, mixing rule and 1-4 factors must match
    lammps_input=None,
    # Side outputs
    write_sorted_infile_copy=True,
):
    # End-to-end conversion pipeline:
    # 1) Optionally write `sorted_<infile>` (sections sorted by numeric IDs)
    # 2) Parse header + sections (Masses/Atoms + bonded sections + coeff sections)
    # 3) Convert units (Å->nm, kcal/mol->kJ/mol) and validate total charge
    # 4) Generate bonded terms + 1-4 pairs
    # 5) Write GROMACS outputs: forcefield.itp, <molecule>.itp, topol.top, system.gro
    if itp_outfile is None:
        itp_outfile = f"{molecule_name}.itp"

    logger.info(f"Reading LAMMPS data file: {infile}")

    if defaults is None:
        raise ValueError(
            "defaults is required: the data file does not store the LJ mixing rule or "
            "1-4 scaling. Pass forcefield_profile_defaults(<profile>)."
        )
    if pairs_method not in ("bfs", "networkx"):
        raise ValueError("pairs_method must be 'bfs' or 'networkx'")
    if bond_funct != 1:
        raise ValueError(
            "--bond-funct only supports 1 (harmonic): LAMMPS harmonic constants are "
            "not valid for other GROMACS bond functions."
        )
    if angle_funct != 1:
        raise ValueError(
            "--angle-funct is only supported for the default harmonic angle "
            "mapping (1); Fourier angles select exact GROMACS function 2 automatically."
        )

    if dihedral_funct not in (1, 3, 9):
        raise ValueError("--dihedral-funct must be 1, 3 (OPLS) or 9.")
    if improper_funct not in (2, 4):
        raise ValueError("--improper-funct must be 2 or 4.")
    for name, value in (("pairs_fudge_qq", pairs_fudge_qq), ("pairs_fudge_lj", pairs_fudge_lj)):
        if value is not None:
            _validate_pairs_factor(name, value)
            if pairs_funct != 2:
                raise ValueError(f"--{name.replace('_', '-')} requires --pairs-funct 2.")

    script = read_lammps_input(lammps_input) if lammps_input is not None else None

    if write_sorted_infile_copy:
        sorted_infile = write_sorted_lammps_data_copy(infile)
    else:
        sorted_infile = infile

    # -------------------- Read file --------------------
    with open(sorted_infile) as f:
        lines = f.readlines()

    box_nm = parse_box_from_header(lines)
    logger.info(f"Box dimensions (nm): {box_nm[0]:.3f} x {box_nm[1]:.3f} x {box_nm[2]:.3f}")

    # -------------------- Early validation --------------------
    logger.info("Performing early validation...")
    
    # Validate header and box dimensions
    validate_header_box(lines)
    validate_header_settings(lines)
    validate_section_counts(lines)
    style_labels = validate_style_labels(
        lines, dihedral_funct, script["styles"] if script else None
    )

    # Validate section formats
    masses_validation = validate_section_format(lines, "Masses", 2)
    if masses_validation is not True:
        raise ValueError(f"Masses section validation failed:\n" + "\n".join(masses_validation))
    
    atoms_validation = validate_section_format(lines, "Atoms", 7)
    if atoms_validation is not True:
        raise ValueError(f"Atoms section validation failed:\n" + "\n".join(atoms_validation))

    # Validate coefficient sections
    pairc_validation = validate_pair_coeffs(read_section(lines, "Pair Coeffs"))
    if pairc_validation is not True:
        raise ValueError(f"Pair Coeffs validation failed:\n" + "\n".join(pairc_validation))

    bondc_validation = validate_bond_coeffs(read_section(lines, "Bond Coeffs"))
    if bondc_validation is not True:
        raise ValueError(f"Bond Coeffs validation failed:\n" + "\n".join(bondc_validation))

    anglec_validation = validate_angle_coeffs(read_section(lines, "Angle Coeffs"))
    if anglec_validation is not True:
        raise ValueError(f"Angle Coeffs validation failed:\n" + "\n".join(anglec_validation))

    dihc_validation = validate_dihedral_coeffs(
        read_section(lines, "Dihedral Coeffs"), dihedral_funct, style_labels.get("Dihedral Coeffs")
    )
    if dihc_validation is not True:
        raise ValueError(f"Dihedral Coeffs validation failed:\n" + "\n".join(dihc_validation))

    improperc_validation = validate_improper_coeffs(read_section(lines, "Improper Coeffs"))
    if improperc_validation is not True:
        raise ValueError(f"Improper Coeffs validation failed:\n" + "\n".join(improperc_validation))
    
    # Validate coefficient consistency
    coeff_validation = validate_coefficient_consistency(lines)
    if coeff_validation is not True:
        raise ValueError(f"Coefficient consistency validation failed:\n" + "\n".join(coeff_validation))
    
    # Read sections
    masses_l = read_section(lines, "Masses")
    atoms_l = read_section(lines, "Atoms")
    bonds_l = read_section(lines, "Bonds")
    angles_l = read_section(lines, "Angles")
    diheds_l = read_section(lines, "Dihedrals")
    impropers_l = read_section(lines, "Impropers")
    pairc_l = read_section(lines, "Pair Coeffs")
    bondc_l = read_section(lines, "Bond Coeffs")
    anglec_l = read_section(lines, "Angle Coeffs")
    dihc_l = read_section(lines, "Dihedral Coeffs")
    improperc_l = read_section(lines, "Improper Coeffs")

    # Required vs optional sections
    required_sections = {
        "Masses": has_data_lines(masses_l),
        "Atoms": has_data_lines(atoms_l),
        "Bonds": has_data_lines(bonds_l),
        "Angles": has_data_lines(angles_l),
        "Dihedrals": has_data_lines(diheds_l),
        "Pair Coeffs": has_data_lines(pairc_l),
        "Bond Coeffs": has_data_lines(bondc_l),
        "Angle Coeffs": has_data_lines(anglec_l),
        "Dihedral Coeffs": has_data_lines(dihc_l),
    }
    missing_required = [name for name, present in required_sections.items() if not present]
    if missing_required:
        raise RuntimeError("Required sections missing or empty: " + ", ".join(missing_required))

    optional_sections = {
        "Impropers": has_data_lines(impropers_l),
        "Improper Coeffs": has_data_lines(improperc_l),
    }
    missing_optional = [name for name, present in optional_sections.items() if not present]
    if missing_optional:
        logger.warning("Missing or empty optional sections: " + ", ".join(missing_optional))

    # -------------------- Parse masses --------------------
    masses = {}
    for s in iter_data_lines(masses_l):
        t = s.split()
        masses[int(t[0])] = float(t[1])
    logger.info(f"Found {len(masses)} atom types")

    # Auto-generate type maps from masses if not provided
    if type_name_map is None:
        type_name_map, auto_element_map = auto_generate_type_maps(masses)
        if element_map is None:
            element_map = auto_element_map
        logger.info(f"Auto-generated atomtype names: {type_name_map}")
    elif element_map is None:
        element_map = DEFAULT_ELEMENT_MAP.copy()

    # Validate atom type consistency
    validate_atom_type_consistency(atoms_l, masses)
    
    # Validate bonded connectivity
    validate_bonded_connectivity(atoms_l, bonds_l, angles_l, diheds_l, impropers_l)

    # Validate atom types
    validate_atom_types(masses, type_name_map)

    # -------------------- Parse atoms --------------------
    atoms = []
    qtot = 0.0
    for s in iter_data_lines(atoms_l):
        t = s.split()
        aid, mol, atype = int(t[0]), int(t[1]), int(t[2])
        q = float(t[3])
        x, y, z = float(t[4]) * ANGSTROM_TO_NM, float(t[5]) * ANGSTROM_TO_NM, float(t[6]) * ANGSTROM_TO_NM
        atoms.append((aid, mol, atype, q, x, y, z))
        qtot += q

    if abs(qtot) > total_charge_tolerance:
        raise RuntimeError(
            f"Total charge is not zero: {qtot:.6f} (tolerance {total_charge_tolerance:g}). "
            "If this is rounding in the data file, raise --charge-tolerance."
        )

    has_charges = any(atom[3] != 0.0 for atom in atoms)
    if script is not None:
        warning = special_bonds_warning(script, has_charges)
        if warning:
            logger.warning(warning)
        validate_against_lammps_input(
            script, defaults, pairs_fudge_qq, pairs_fudge_lj, has_charges
        )
    if has_charges:
        # LAMMPS ignores charges with plain lj/cut; the GROMACS topology keeps them.
        script_style = script["styles"].get("Pair Coeffs") if script else None
        if script_style == "lj/cut":
            raise ValueError(
                "The LAMMPS input uses pair_style lj/cut, which ignores charges, but the data "
                "file has charged atoms, and GROMACS would include their interactions."
            )
        if script_style is None and style_labels.get("Pair Coeffs") == "lj/cut":
            logger.warning(
                "The data file has charged atoms, but its Pair Coeffs are labelled lj/cut, which "
                "ignores charges in LAMMPS. GROMACS will include their Coulomb interactions."
            )

    atoms.sort()
    n_atoms = len(atoms)
    validate_contiguous_atom_ids(atoms)
    logger.info(f"Found {n_atoms} atoms, total charge: {qtot:.6e}")

    # -------------------- Residue assignment --------------------
    if residue_block_sizes is None or residue_block_names is None or residue_block_counts is None:
        raise ValueError(
            "residue_block_sizes, residue_block_names, and residue_block_counts are required"
        )

    sizes, names, counts = normalize_blocks(
        residue_block_sizes,
        residue_block_names,
        residue_block_counts,
    )
    expanded_sizes, expanded_names = expand_residue_blocks(sizes, names, counts)

    # Validate residue assignment
    validate_residue_assignment(
        n_atoms,
        expanded_sizes,
        expanded_names,
        repeat=repeat_residue_blocks,
    )

    res_assign = build_residue_assignment(
        n_atoms,
        expanded_sizes,
        expanded_names,
        repeat=repeat_residue_blocks,
    )

    output_atom_names = build_residue_local_atom_names(
        atoms,
        res_assign,
        type_name_map,
        element_map,
    )

    # -------------------- Parse coefficients --------------------
    # Pair coeffs: type -> (sigma_nm, epsilon_kJ)
    paircoeff = {}
    for s in iter_data_lines(pairc_l):
        t = s.split()
        paircoeff[int(t[0])] = (
            float(t[2]) * ANGSTROM_TO_NM,
            float(t[1]) * KCAL_TO_KJ
        )

    # Bond coeffs: type -> (r0_nm, k_kJ_nm2)
    bondcoeff = {}
    for s in iter_data_lines(bondc_l):
        t = s.split()
        bondcoeff[int(t[0])] = (
            float(t[2]) * ANGSTROM_TO_NM,
            float(t[1]) * KCAL_TO_KJ * 100 * 2  # kcal/mol/A^2 -> kJ/mol/nm^2
        )

    # Angle coeffs: type -> (theta0_deg, k_kJ_rad2)
    anglecoeff = {}
    angle_offset = {}
    for s in iter_data_lines(anglec_l):
        t = s.split()
        atype = int(t[0])
        if len(t) == 3:
            anglecoeff[atype] = (1, float(t[2]), float(t[1]) * KCAL_TO_KJ * 2)
        elif len(t) == 5:
            coefficients = [float(v) for v in t[1:]]
            exact_k, exact_theta = fourier_to_gromos_exact(*coefficients)
            angle_offset[atype] = fourier_angle_offset(*coefficients)
            anglecoeff[atype] = (2, exact_theta, exact_k)
        else:
            raise ValueError(f"Unsupported Angle Coeffs format for type {atype}: {s}")

    # Dihedral coeffs: handle based on dihedral_funct parameter
    dihcoeff = {}
    
    if dihedral_funct == 3:
        # RB function: expect OPLS format (type k1 k2 k3 k4) and convert to C0-C4
        logger.info("Using RB dihedral function - converting OPLS coefficients to Ryckaert-Bellemans")
        for s in iter_data_lines(dihc_l):
            t = s.split()
            dtype = int(t[0])
            k1 = float(t[1]) * KCAL_TO_KJ
            k2 = float(t[2]) * KCAL_TO_KJ
            k3 = float(t[3]) * KCAL_TO_KJ
            k4 = float(t[4]) * KCAL_TO_KJ
            # Convert to RB format
            c0, c1, c2, c3, c4, c5 = convert_opls_to_rb(k1, k2, k3, k4)
            dihcoeff[dtype] = (c0, c1, c2, c3, c4, c5)
    else:
        # Accept periodic, LAMMPS harmonic, and CHARMM coefficients.
        logger.info("Using periodic dihedral function")
        for s in iter_data_lines(dihc_l):
            t = s.split()
            dtype = int(t[0])
            row_style = dihedral_row_style(t, style_labels.get("Dihedral Coeffs"))
            if row_style == "charmm":
                k = float(t[1]) * KCAL_TO_KJ
                mult = int(t[2])
                phi = float(t[3])
                weight = float(t[4])
                if weight not in (0.0,):
                    raise ValueError(
                        f"Unsupported CHARMM dihedral weight {weight} for type {dtype}; "
                        "only weight 0.0 is compatible with explicit GROMACS pairs"
                    )
                dihcoeff[dtype] = [(phi, k, mult)]
                continue
            if row_style == "harmonic":
                k = float(t[1]) * KCAL_TO_KJ
                d = int(t[2])
                mult = int(t[3])
                if d not in (-1, 1):
                    raise ValueError(
                        f"Unsupported harmonic dihedral sign d={d} for type {dtype}; expected -1 or 1"
                    )
                phi = 0.0 if d > 0 else 180.0
                dihcoeff[dtype] = [(phi, k, mult)]
                continue
            nterms = int(t[1])
            terms = []
            i = 2
            for _ in range(nterms):
                k = float(t[i]) * KCAL_TO_KJ
                mult = int(t[i + 1])
                phi = float(t[i + 2])
                terms.append((phi, k, mult))
                i += 3
            dihcoeff[dtype] = terms

    # Improper coeffs: CVFF periodic tuple or validated Fourier harmonic tuple.
    impropercoeff = {}
    for s in iter_data_lines(improperc_l):
        t = s.split()
        itype = int(t[0])
        if len(t) == 4:
            k = float(t[1]) * KCAL_TO_KJ
            d = int(t[2])
            n = int(t[3])
            if improper_funct != 4:
                raise ValueError("CVFF impropers require --improper-funct 4.")
            phi_s = 0.0 if d > 0 else 180.0
            impropercoeff[itype] = ("periodic", phi_s, k, n)
        elif len(t) in (5, 6):
            harmonic_phi, harmonic_k = fourier_improper_to_harmonic(
                float(t[1]), float(t[2]), float(t[3]), float(t[4])
            )
            impropercoeff[itype] = ("fourier_harmonic", harmonic_phi, harmonic_k, int(t[5]) if len(t) == 6 else 1)
        else:
            raise ValueError(f"Unsupported Improper Coeffs format for type {itype}: {s}")

    # Validate coefficient coverage
    missing_paircoeff = set(masses.keys()) - set(paircoeff.keys())
    if missing_paircoeff:
        raise RuntimeError(f"Missing Pair Coeffs for atom types: {sorted(missing_paircoeff)}")

    bond_types_in_use = {int(s.split()[1]) for s in iter_data_lines(bonds_l)}
    missing_bondcoeff = bond_types_in_use - set(bondcoeff.keys())
    if missing_bondcoeff:
        raise RuntimeError(f"Missing Bond Coeffs for bond types: {sorted(missing_bondcoeff)}")

    angle_types_in_use = {int(s.split()[1]) for s in iter_data_lines(angles_l)}
    missing_anglecoeff = angle_types_in_use - set(anglecoeff.keys())
    if missing_anglecoeff:
        raise RuntimeError(f"Missing Angle Coeffs for angle types: {sorted(missing_anglecoeff)}")
    total_offset = sum(
        angle_offset.get(int(s.split()[1]), 0.0) for s in iter_data_lines(angles_l)
    )
    if abs(total_offset) >= ANGLE_OFFSET_WARNING:
        logger.warning(
            "Fourier angle coefficients match GROMACS function 2 only up to a constant. "
            f"The GROMACS angle energy will be {abs(total_offset):.4g} kJ/mol "
            f"{'lower' if total_offset > 0 else 'higher'} than in LAMMPS; forces are not affected."
        )

    dihedral_types_in_use = {int(s.split()[1]) for s in iter_data_lines(diheds_l)}
    missing_dihedralcoeff = dihedral_types_in_use - set(dihcoeff.keys())
    if missing_dihedralcoeff:
        raise RuntimeError(f"Missing Dihedral Coeffs for dihedral types: {sorted(missing_dihedralcoeff)}")

    if impropers_l:
        improper_types_in_use = {int(s.split()[1]) for s in iter_data_lines(impropers_l)}
        missing_impropercoeff = improper_types_in_use - set(impropercoeff.keys())
        if missing_impropercoeff:
            raise RuntimeError(f"Missing Improper Coeffs for improper types: {sorted(missing_impropercoeff)}")

    # -------------------- Parse bonds --------------------
    bonds, edges = [], []
    for s in iter_data_lines(bonds_l):
        t = s.split()
        bt, i, j = int(t[1]), int(t[2]), int(t[3])
        bonds.append((i, j, bt))
        edges.append((i, j))

    logger.info(f"Found {len(bonds)} bonds, {len(angles_l)} angles, {len(diheds_l)} dihedrals, {len(impropers_l)} impropers")

    # -------------------- Find 1-4 pairs --------------------
    logger.info(f"Finding 1-4 pairs using {pairs_method} method...")
    if pairs_method == "bfs":
        pairs = find_1_4_pairs_bfs(n_atoms, edges)
    else:
        try:
            pairs = find_1_4_pairs_networkx(n_atoms, edges)
        except ModuleNotFoundError as e:
            raise RuntimeError(
                "pairs_method='networkx' requires the 'networkx' package to be installed."
            ) from e
    logger.info(f"Found {len(pairs)} 1-4 pairs")

    # ==========================================================
    # WRITE OUTPUT FILES
    # ==========================================================

    # -------------------- forcefield.itp --------------------
    ff_lines = [
        "[ defaults ]\n",
        "; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n",
        " ".join(map(str, defaults)) + "\n\n",
        "[ atomtypes ]\n",
        "; name at.num mass charge ptype sigma epsilon\n"
    ]
    if pairs_fudge_lj is not None or pairs_fudge_qq is not None:
        lj_note = defaults[3] if pairs_fudge_lj is None else pairs_fudge_lj
        qq_note = defaults[4] if pairs_fudge_qq is None else pairs_fudge_qq
        ff_lines.insert(
            3,
            f"; Explicit [ pairs ] use LJ factor {lj_note:g} and Coulomb factor "
            f"{qq_note:g} instead of fudgeLJ and fudgeQQ above.\n\n",
        )

    seen_by_name = {}
    for tid in sorted(masses):
        name = type_name_map[tid]
        atnum = get_atomic_number(name, element_map)
        sig, eps = paircoeff[tid]
        key = (atnum, masses[tid], sig, eps)

        if name in seen_by_name:
            if seen_by_name[name] != key:
                raise RuntimeError(
                    f"Inconsistent parameters for duplicate atomtype '{name}'.\n"
                    f"LAMMPS types mapping to same name must have identical parameters."
                )
            continue

        seen_by_name[name] = key
        ff_lines.append(f"{name:6s} {atnum:5d} {masses[tid]:10.5f} 0.0  A "
                       f"{sig:10.6f} {eps:.8e}\n")

    with open(forcefield_outfile, "w") as f:
        f.write("".join(ff_lines))
    logger.info(f"Wrote {forcefield_outfile}")

    # -------------------- molecule.itp --------------------
    mol_lines = [
        "[ moleculetype ]\n",
        "; name nrexcl\n",
        f"{molecule_name} {nrexcl}\n\n",
        "[ atoms ]\n",
        "; nr type resnr residue atom cgnr charge mass\n"
    ]

    for aid, molid, atype, q, *_ in atoms:
        resnr, resname, local = res_assign[aid]
        aname = output_atom_names[aid]
        mol_lines.append(
            f"{aid:5d} {type_name_map[atype]:6s} {resnr:5d} "
            f"{resname:6s} {aname:6s} {aid:5d} {q: .6f} {masses[atype]:.5f}\n"
        )

    mol_lines.append("\n[ bonds ]\n; ai aj funct r k\n")
    for i, j, bt in bonds:
        r0, k = bondcoeff[bt]
        mol_lines.append(f"{i:5d} {j:5d} {bond_funct} {r0:.6f} {k:.6f} ; type {bt}\n")

    mol_lines.append("\n[ pairs ]\n; ai aj funct\n")
    atom_by_id = {record[0]: record for record in atoms}
    if pairs_funct == 1:
        for i, j in pairs:
            mol_lines.append(f"{i:5d} {j:5d} 1\n")
    elif pairs_funct == 2:
        qq_scale = defaults[4] if pairs_fudge_qq is None else pairs_fudge_qq
        lj_scale = defaults[3] if pairs_fudge_lj is None else pairs_fudge_lj
        comb_rule = int(defaults[1])
        for i, j in pairs:
            atom_i = atom_by_id[i]
            atom_j = atom_by_id[j]
            type_i, charge_i = atom_i[2], atom_i[3]
            type_j, charge_j = atom_j[2], atom_j[3]
            sigma, epsilon = combine_pair_lj_parameters(
                paircoeff[type_i], paircoeff[type_j], comb_rule
            )
            epsilon *= lj_scale
            mol_lines.append(
                f"{i:5d} {j:5d} 2 {qq_scale:.6f} {charge_i:.6f} {charge_j:.6f} "
                f"{sigma:.6f} {epsilon:.8e}\n"
            )
    else:
        raise ValueError("pairs_funct must be 1 or 2")

    mol_lines.append("\n[ angles ]\n; ai aj ak funct theta k\n")
    for s in iter_data_lines(angles_l):
        t = s.split()
        at, i, j, k = int(t[1]), int(t[2]), int(t[3]), int(t[4])
        funct, th, ka = anglecoeff[at]
        mol_lines.append(f"{i:5d} {j:5d} {k:5d} {funct} {th:.5f} {ka:.6f} ; type {at}\n")

    mol_lines.append("\n[ dihedrals ]\n")
    if dihedral_funct == 3:
        # RB format: ai aj ak al funct c0 c1 c2 c3 c4 c5
        mol_lines.append("; ai aj ak al funct c0 c1 c2 c3 c4 c5\n")
        for s in iter_data_lines(diheds_l):
            t = s.split()
            dt, i, j, k, m = int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5])
            c0, c1, c2, c3, c4, c5 = dihcoeff[dt]
            mol_lines.append(
                f"{i:5d} {j:5d} {k:5d} {m:5d} {dihedral_funct} {c0:.6f} {c1:.6f} {c2:.6f} {c3:.6f} {c4:.6f} {c5:.6f} ; type {dt}\n"
            )
    else:
        # Periodic format: ai aj ak al funct phi k mult
        mol_lines.append("; ai aj ak al funct phi k mult\n")
        for s in iter_data_lines(diheds_l):
            t = s.split()
            dt, i, j, k, m = int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5])
            for phi, kd, mult in dihcoeff[dt]:
                mol_lines.append(
                    f"{i:5d} {j:5d} {k:5d} {m:5d} {dihedral_funct} {phi:.6f} {kd:.6f} {mult} ; type {dt}\n"
                )

    # Impropers (second [dihedrals] section with improper function type)
    if impropers_l and impropercoeff:
        mol_lines.append("\n[ dihedrals ] ; impropers\n; ai aj ak al funct phi k mult\n")
        for s in iter_data_lines(impropers_l):
            t = s.split()
            it, i, j, k, m = int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5])
            improper_data = impropercoeff[it]
            improper_kind = improper_data[0]
            if improper_kind == "fourier_harmonic":
                _, phi_s, ki, all_angles = improper_data
                for a, b, c, d in harmonic_improper_atoms(i, j, k, m, all_angles):
                    mol_lines.append(
                        f"{a:5d} {b:5d} {c:5d} {d:5d} 2 {phi_s:.6f} {ki:.6f} ; Fourier improper, small-angle harmonic, type {it}\n"
                    )
            else:
                _, phi_s, ki, mult = improper_data
                mol_lines.append(
                    f"{i:5d} {j:5d} {k:5d} {m:5d} {improper_funct} {phi_s:.6f} {ki:.6f} {mult} ; improper type {it}\n"
                )

    with open(itp_outfile, "w") as f:
        f.write("".join(mol_lines))
    logger.info(f"Wrote {itp_outfile}")

    # -------------------- topol.top --------------------
    with open(topol_outfile, "w") as f:
        f.write(f'; Topology generated by lammps2gmx.py\n\n')
        f.write(f'#include "{_include_path(forcefield_outfile, topol_outfile)}"\n')
        f.write(f'#include "{_include_path(itp_outfile, topol_outfile)}"\n\n')
        f.write("[ system ]\n")
        f.write(f"{system_name}\n\n")
        f.write("[ molecules ]\n")
        f.write(f"{molecule_name} 1\n")
    logger.info(f"Wrote {topol_outfile}")

    # -------------------- system.gro --------------------
    lx, ly, lz = box_nm
    with open(gro_outfile, "w") as f:
        f.write(f"{molecule_name}\n")
        f.write(f"{n_atoms:5d}\n")
        for aid, molid, atype, q, x, y, z in atoms:
            resnr, resname, local = res_assign[aid]
            aname = output_atom_names[aid]
            resname5 = format_gro_name(resname, width=5, keep_tail=False)
            aname5 = format_gro_name(aname, width=5, keep_tail=True)
            f.write(
                f"{resnr % 100000:5d}{resname5}{aname5}"
                f"{aid % 100000:5d}{x:8.4f}{y:8.4f}{z:8.4f}\n"
            )
        f.write(f"{lx:10.5f}{ly:10.5f}{lz:10.5f}\n")
    logger.info(f"Wrote {gro_outfile}")

    logger.info("Conversion complete!")


# ============================================================================
# LAMMPS INPUT SCRIPT
# ============================================================================

STYLE_COMMANDS = {
    "pair_style": "Pair Coeffs",
    "bond_style": "Bond Coeffs",
    "angle_style": "Angle Coeffs",
    "dihedral_style": "Dihedral Coeffs",
    "improper_style": "Improper Coeffs",
    "atom_style": "Atoms",
}
# Commands that can make the simulated system differ from the data file.
MODEL_COMMANDS = (
    "pair_coeff", "bond_coeff", "angle_coeff", "dihedral_coeff", "improper_coeff",
    "set", "replicate", "delete_atoms", "delete_bonds", "create_atoms", "create_bonds",
    "displace_atoms", "change_box",
)
SPECIAL_BONDS_KEYWORDS = {
    "amber": ((0.0, 0.0, 0.5), (0.0, 0.0, 5.0 / 6.0)),
    "charmm": ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
    "dreiding": ((0.0, 0.0, 1.0), (0.0, 0.0, 1.0)),
    "fene": ((0.0, 1.0, 1.0), (0.0, 1.0, 1.0)),
}
# Accepts 0.833, 0.8333 and 5/6 as the same factor.
FUDGE_TOLERANCE = 5.0e-4


_QUOTED = r'"""(.*?)"""|"(?!"")([^"]*)"|\'([^\']*)\''
_INPUT_WORD = re.compile(rf"(?:{_QUOTED})(?=\s|$)|([^\s\"\'#][^\s#]*)", re.DOTALL)
PAIR_MODIFY_KEYWORDS = (
    "mix", "shift", "table", "table/disp", "tabinner", "tabinner/disp", "tail", "compute",
    "neigh/trim",
)


def _split_input_line(line):
    """Split one logical line into words, with quotes and comments as in LAMMPS."""
    words, position = [], 0
    while True:
        while position < len(line) and line[position].isspace():
            position += 1
        if position == len(line) or line[position] == "#":
            return words
        match = _INPUT_WORD.match(line, position)
        if match is None:
            raise ValueError(f"Cannot read this line of the LAMMPS input: {line.strip()}")
        words.append(next(group for group in match.groups() if group is not None))
        position = match.end()


def _logical_lines(text):
    """Join continued lines and triple-quoted blocks, as LAMMPS does."""
    pending = ""
    for line in text.splitlines():
        pending += line.rstrip()
        if pending.endswith("&"):
            pending = pending[:-1]  # joined without a space
        elif pending.count('"""') % 2:
            pending += "\n"
        else:
            yield pending
            pending = ""
    if pending:
        yield pending


def _find_include(name, script_dir):
    """Locate an included file.

    LAMMPS resolves the name from its working directory, which is not recorded.  It is
    normally the directory of the main script; otherwise the current one is tried.
    """
    found = []
    for directory in (script_dir, os.getcwd()):
        candidate = os.path.realpath(os.path.join(directory, name))
        if os.path.isfile(candidate) and candidate not in found:
            found.append(candidate)
    if not found:
        raise ValueError(
            f"Cannot find '{name}', which the LAMMPS input includes. Run the converter in the "
            "directory where LAMMPS was run."
        )
    if len(found) > 1:
        raise ValueError(
            f"The LAMMPS input includes '{name}', which exists in two places: {' and '.join(found)}. "
            "Run the converter in the directory of the LAMMPS script."
        )
    return found[0]


def _input_commands(path, script_dir=None, parents=()):
    """Yield the words of each LAMMPS command, following literal ``include`` lines."""
    path = os.path.realpath(path)
    script_dir = script_dir or os.path.dirname(path)
    if path in parents:
        raise ValueError(f"The LAMMPS input includes itself: {path}")
    with open(path) as f:
        text = f.read()
    for line in _logical_lines(text):
        words = _split_input_line(line)
        if not words:
            continue
        if words[0] == "include":
            if len(words) != 2 or "$" in words[1]:
                raise ValueError(f"Cannot follow '{line.strip()}' in the LAMMPS input.")
            yield from _input_commands(
                _find_include(words[1], script_dir), script_dir, parents + (path,)
            )
        else:
            yield words


def _parse_pair_modify(words, mix):
    """Return the mixing rule after a ``pair_modify`` command."""
    i = 1
    while i < len(words):
        if words[i] == "nofdotr":
            i += 1
            continue
        if words[i] not in PAIR_MODIFY_KEYWORDS or i + 1 >= len(words):
            break
        if words[i] == "mix":
            mix = words[i + 1]
            if mix not in ("geometric", "arithmetic", "sixthpower"):
                break
        i += 2
    if i < len(words) or len(words) == 1:
        raise ValueError(f"Unsupported or unreadable command '{' '.join(words)}' in the LAMMPS input.")
    return mix


def _parse_special_bonds(words):
    """Return LJ/Coulomb weights and the angle/dihedral keyword values (None if off)."""
    lj = coul = (0.0, 0.0, 0.0)
    angle = dihedral = None
    i = 1
    while i < len(words):
        keyword = words[i]
        if keyword in SPECIAL_BONDS_KEYWORDS:
            lj, coul = SPECIAL_BONDS_KEYWORDS[keyword]
            i += 1
        elif keyword in ("lj", "coul", "lj/coul"):
            try:
                weights = tuple(float(value) for value in words[i + 1:i + 4])
            except ValueError:
                weights = ()
            if len(weights) != 3:
                raise ValueError(f"Cannot read '{' '.join(words)}' in the LAMMPS input.")
            lj = weights if keyword != "coul" else lj
            coul = weights if keyword != "lj" else coul
            i += 4
        elif keyword in ("angle", "dihedral", "one/five"):
            value = words[i + 1:i + 2]
            if value not in (["yes"], ["on"], ["true"], ["no"], ["off"], ["false"]):
                raise ValueError(f"Cannot read '{' '.join(words)}' in the LAMMPS input.")
            enabled = value[0] if value[0] in ("yes", "on", "true") else None
            if keyword == "angle":
                angle = enabled
            elif keyword == "dihedral":
                dihedral = enabled
            i += 2
        else:
            raise ValueError(f"Unsupported or unreadable command '{' '.join(words)}' in the LAMMPS input.")
    return lj, coul, angle, dihedral


def read_lammps_input(path):
    """Read the nonbonded settings and styles that apply when a LAMMPS script runs.

    Returns a dict with ``mix``, ``special_lj``, ``special_coul`` and ``styles``.
    Raises ValueError if the settings cannot be determined with certainty.
    """
    units = "lj"  # LAMMPS default
    pair_style = None
    mix = "geometric"
    special = ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    special_angle = special_dihedral = None
    special_explicit = None
    styles, snapshots, model_commands = {}, [], []

    for words in _input_commands(path):
        command = words[0]
        if command in ("if", "run") and len(words) > 1 and any(
            name in " ".join(words[1:]) for name in (
                "special_bonds", "pair_modify", "_style", "include", "units", "clear",
                "read_restart", "jump",
            )
        ) or command in ("clear", "read_restart", "jump", "partition") or "$" in command:
            raise ValueError(
                f"Cannot check the LAMMPS input: '{' '.join(words)}' can change its settings."
            )
        if command in ("units", "special_bonds", "pair_modify") and "$" in " ".join(words[1:]):
            raise ValueError(
                f"Cannot check the LAMMPS input: '{' '.join(words)}' uses a variable. "
                "Replace it with its value."
            )
        if command == "units":
            units = words[1] if len(words) > 1 else None
        elif command in STYLE_COMMANDS:
            style = words[1].lower() if len(words) > 1 else ""
            if style.endswith(ACCELERATOR_SUFFIXES):
                style = style.rsplit("/", 1)[0]
            styles[STYLE_COMMANDS[command]] = style
            if command == "pair_style" and style != pair_style:
                pair_style, mix = style, "geometric"  # a new style resets pair_modify
        elif command == "pair_modify":
            if pair_style is None:
                raise ValueError("The LAMMPS input has pair_modify before pair_style.")
            mix = _parse_pair_modify(words, mix)
        elif command == "special_bonds":
            special_lj, special_coul, special_angle, special_dihedral = _parse_special_bonds(words)
            special = (special_lj, special_coul)
            explicit = set()
            for word in words[1:]:
                if word in SPECIAL_BONDS_KEYWORDS or word == "lj/coul":
                    explicit.update(("lj", "coul"))
                elif word in ("lj", "coul"):
                    explicit.add(word)
            special_explicit = tuple(sorted(explicit))
        elif command in ("run", "minimize", "rerun"):
            snapshots.append((
                mix, special, dict(styles), special_explicit,
                bool(special_angle), bool(special_dihedral),
            ))
            if len(snapshots) == 1:
                first_tokens = (special_angle, special_dihedral)
        elif command in MODEL_COMMANDS and command not in model_commands:
            model_commands.append(command)

    if units != "real":
        raise ValueError(f"The LAMMPS input uses units '{units}': only 'real' units are converted.")
    if pair_style is None:
        raise ValueError("The LAMMPS input has no pair_style command, so its settings are unknown.")
    if any(snapshot != snapshots[0] for snapshot in snapshots):
        raise ValueError(
            "The LAMMPS input changes its styles, mixing rule or special_bonds between runs, "
            "so there is no single model to compare with."
        )
    if snapshots:
        mix, special, styles, special_explicit = snapshots[0][:4]
        special_angle, special_dihedral = first_tokens
    if mix not in ("geometric", "arithmetic"):
        raise ValueError(f"Unsupported 'pair_modify mix {mix}': only geometric and arithmetic are converted.")
    for name, weights in zip(("lj", "coul"), special):
        if weights[0] != 0.0 or weights[1] != 0.0:
            raise ValueError(
                f"Unsupported special_bonds {name} weights {weights}: the converter excludes "
                "1-2 and 1-3 interactions, so the first two must be 0."
            )
    if special_angle:
        logger.warning(
            f"The LAMMPS input uses 'special_bonds angle {special_angle}'. The converter derives "
            "1-3 exclusions from the bond graph; verify that every affected pair is "
            "represented by an angle in the data file."
        )
    if special_dihedral:
        logger.warning(
            f"The LAMMPS input uses 'special_bonds dihedral {special_dihedral}'. The converter derives "
            "1-4 pairs from the bond graph; verify that every affected pair is represented "
            "by a dihedral in the data file."
        )
    if model_commands:
        logger.warning(
            "These commands in the LAMMPS input are not converted and may make its model differ "
            f"from the data file: {', '.join(model_commands)}. Data written with write_data "
            "after them already contains their effect."
        )
    return {
        "mix": mix, "special_lj": list(special[0]), "special_coul": list(special[1]),
        "styles": styles, "special_bonds_explicit": special_explicit,
    }


def special_bonds_warning(settings, has_charges=True):
    """Return a warning when zero 1-4 factors may be an unintended reset."""
    explicit = settings.get("special_bonds_explicit")
    if explicit is None:
        return (
            "The LAMMPS input has no special_bonds command, so LAMMPS omits 1-4 interactions. "
            "Confirm that this script runs the simulation and is not only a setup script."
        )
    missing = {"lj", "coul"} - set(explicit)
    if not has_charges:
        missing.discard("coul")
    if missing:
        names = " and ".join(name for name in ("lj", "coul") if name in missing)
        return (
            f"The final special_bonds command resets the {names} 1-4 factors to zero. "
            "Confirm that these zero factors are intended and that the script runs the "
            "simulation rather than only setting up the system."
        )
    return None


def _merge_styles(labels, script_styles):
    """Fill unlabelled data-file styles from the script and reject contradictions."""
    merged = dict(labels)
    for key, label in labels.items():
        style = script_styles.get(key)
        if style is None:
            continue
        if style not in SUPPORTED_STYLES[key]:
            raise ValueError(
                f"Unsupported LAMMPS style '{style}' for '{key}' in the LAMMPS input. "
                f"Supported: {', '.join(SUPPORTED_STYLES[key])}."
            )
        # Pair styles may differ: the supported ones share the same coefficients.  The
        # conversion separately rejects lj/cut for charged systems.
        if label is not None and label != style and key != "Pair Coeffs":
            raise ValueError(
                f"The data file labels '{key}' as '{label}', but the LAMMPS input uses '{style}'."
            )
        merged[key] = label or style
    return merged


def nonbonded_options(settings, has_charges=True):
    """Return the profiles and extra options that reproduce ``read_lammps_input`` settings.

    The 1-4 Coulomb factor is ignored for systems without charges.  If a profile's
    factors do not fit, explicit function-2 pair options are returned instead.
    """
    rule = 2 if settings["mix"] == "arithmetic" else 3
    lj_14, coul_14 = settings["special_lj"][2], settings["special_coul"][2]
    candidates = [
        name for name, values in FORCEFIELD_PROFILES.items()
        if values[1] == rule
    ]
    lj_profiles = [
        name for name in candidates
        if abs(FORCEFIELD_PROFILES[name][3] - lj_14) <= FUDGE_TOLERANCE
    ]
    exact = [
        name for name in candidates
        if not has_charges or abs(FORCEFIELD_PROFILES[name][4] - coul_14) <= FUDGE_TOLERANCE
    ]
    # Prefer a profile that already has the script's Coulomb factor, but retain
    # every profile with the same mixing rule when an explicit LJ override is needed.
    if lj_profiles:
        profiles = [name for name in lj_profiles if name in exact] or lj_profiles
    else:
        profiles = [name for name in candidates if name in exact] or candidates
    extra = {}
    if not lj_profiles:
        extra["pairs_fudge_lj"] = lj_14
    need_qq = not (any(name in exact for name in lj_profiles) if lj_profiles else exact)
    if has_charges and need_qq:
        extra["pairs_fudge_qq"] = coul_14
    if extra:
        extra = {"pairs_funct": 2, **extra}
    return profiles, extra


def validate_against_lammps_input(
    settings, defaults, pairs_fudge_qq=None, pairs_fudge_lj=None, has_charges=True
):
    """Stop if the chosen nonbonded settings differ from the LAMMPS input."""
    lj_14 = defaults[3] if pairs_fudge_lj is None else pairs_fudge_lj
    coul_14 = defaults[4] if pairs_fudge_qq is None else pairs_fudge_qq
    chosen = {
        "mixing rule": "arithmetic" if defaults[1] == 2 else "geometric",
        "1-4 LJ factor": lj_14, "1-4 Coulomb factor": coul_14,
    }
    script = {
        "mixing rule": settings["mix"], "1-4 LJ factor": settings["special_lj"][2],
        "1-4 Coulomb factor": settings["special_coul"][2],
    }
    differences = []
    for name, value in chosen.items():
        if name == "1-4 Coulomb factor" and not has_charges:
            continue
        expected = script[name]
        same = value == expected if name == "mixing rule" else abs(value - expected) <= FUDGE_TOLERANCE
        if not same:
            differences.append(f"{name} {value} (LAMMPS input: {expected})")
    if not differences:
        return
    profiles, extra = nonbonded_options(settings, has_charges)
    advice = f"Use --forcefield-profile {' or '.join(profiles)}"
    options = []
    for key in ("pairs_funct", "pairs_fudge_lj", "pairs_fudge_qq"):
        if key in extra:
            options.append(f"--{key.replace('_', '-')} {extra[key]:g}" if key != "pairs_funct"
                           else "--pairs-funct 2")
    if options:
        advice += " with " + " ".join(options)
    elif pairs_fudge_qq is not None or pairs_fudge_lj is not None:
        unnecessary = []
        if pairs_fudge_lj is not None:
            unnecessary.append("--pairs-fudge-lj")
        if pairs_fudge_qq is not None:
            unnecessary.append("--pairs-fudge-qq")
        advice += " without " + " or ".join(unnecessary)
    raise ValueError(
        f"The selected settings do not match the LAMMPS input: {'; '.join(differences)}. {advice}."
    )


# ============================================================================
# INSPECTION AND MACHINE-READABLE OUTPUT
# ============================================================================

class _WarningCollector(logging.Handler):
    """Keep the text of every warning."""

    def __init__(self):
        super().__init__(logging.WARNING)
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


def _molecule_layout(atom_rows, max_blocks=20):
    """Return residue options that follow the molecule IDs, or None.

    Consecutive molecules with the same sequence of atom types are merged, and a
    pattern that fills the system is given once with ``repeat``.  None means that the
    atoms of some molecule are not consecutive, or that the list would be too long.
    """
    molecules = []
    for _, molecule, atom_type in sorted(atom_rows):
        if not molecules or molecules[-1][0] != molecule:
            molecules.append((molecule, []))
        molecules[-1][1].append(atom_type)
    if not molecules or len({molecule for molecule, _ in molecules}) != len(molecules):
        return None
    blocks = []  # [atom types, count]
    for _, types in molecules:
        if blocks and types == blocks[-1][0]:
            blocks[-1][1] += 1
        else:
            blocks.append([types, 1])
    total = len(blocks)
    period = next(
        (n for n in range(1, min(max_blocks, total) + 1)
         if total % n == 0 and blocks == blocks[:n] * (total // n)), None)
    if period is None:
        return None
    return {
        "residue_sizes": [len(types) for types, _ in blocks[:period]],
        "residue_counts": [count for _, count in blocks[:period]],
        "repeat": period < total,
    }


def inspect_lammps_data(infile, total_charge_tolerance=1e-6, lammps_input=None):
    """Describe a LAMMPS data file and test whether it converts, without leaving files.

    The test is a complete conversion in a temporary directory, so it applies every
    check of a real one.  It uses a placeholder nonbonded profile and one residue;
    neither affects the checks.  With ``lammps_input``, the profiles that match the
    script are reported as well.
    """
    with open(infile) as f:
        lines = f.readlines()

    labels = read_style_labels(lines)
    dihedral_style = labels.get("Dihedral Coeffs")
    dihedral_funct = 3 if dihedral_style == "opls" else 1
    report = {
        "infile": str(infile),
        "convertible": False,
        "error": None,
        "warnings": [],
        "counts": {
            name.lower(): sum(1 for _ in iter_data_lines(read_section(lines, name)))
            for name in ("Atoms", "Bonds", "Angles", "Dihedrals", "Impropers")
        },
        "net_charge": None,
        "box_nm": None,
        "styles": labels,
        "atom_types": [],
        "suggested": {"dihedral_funct": dihedral_funct, "residue_sizes": None, "residue_counts": None, "repeat": False},
        "must_supply": {
            "forcefield_profile": (
                "Not stored in the data file. Choose the profile that matches pair_modify mix "
                "and special_bonds in the LAMMPS input script; do not guess it."
            ),
            "residue_names": "One name for each entry of residue_sizes.",
        },
        "lammps_input": None,
        "matching_profiles": None,
        "exact_profiles": None,
        "profiles": {
            name: {
                "mix": "arithmetic" if values[1] == 2 else "geometric",
                "lj_14": values[3],
                "coul_14": values[4],
            }
            for name, values in FORCEFIELD_PROFILES.items()
        },
    }

    collector = _WarningCollector()
    level, propagate = logger.level, logger.propagate
    handlers = logger.handlers[:]
    logger.handlers, logger.propagate = [collector], False
    logger.setLevel(logging.WARNING)
    try:
        defaults = forcefield_profile_defaults("amber")
        script = None
        if lammps_input is not None:
            script = report["lammps_input"] = read_lammps_input(lammps_input)
            dihedral_style = dihedral_style or script["styles"].get("Dihedral Coeffs")
            if dihedral_style == "opls":
                dihedral_funct = report["suggested"]["dihedral_funct"] = 3
        has_charges = True
        try:
            report["box_nm"] = [round(v, 6) for v in parse_box_from_header(lines)]
            atoms = [s.split() for s in iter_data_lines(read_section(lines, "Atoms"))]
            has_charges = any(float(t[3]) != 0.0 for t in atoms)
            report["net_charge"] = round(sum(float(t[3]) for t in atoms), 9)
            for s in iter_data_lines(read_section(lines, "Masses")):
                atom_type, mass = int(s.split()[0]), float(s.split()[1])
                try:
                    element = detect_element_from_mass(mass).capitalize()
                except ValueError:
                    element = None
                report["atom_types"].append({"type": atom_type, "mass": mass, "element": element})
            layout = _molecule_layout([(int(t[0]), int(t[1]), int(t[2])) for t in atoms])
            report["suggested"].update(layout or {})
        except (ValueError, IndexError, RuntimeError):
            pass  # The conversion below reports the problem in full.

        extra = {}
        if script is not None:
            report["matching_profiles"], extra = nonbonded_options(script, has_charges)
            rule = 2 if script["mix"] == "arithmetic" else 3
            report["exact_profiles"] = [
                name for name, values in FORCEFIELD_PROFILES.items()
                if values[1] == rule
                and abs(values[3] - script["special_lj"][2]) <= FUDGE_TOLERANCE
                and (not has_charges or abs(values[4] - script["special_coul"][2]) <= FUDGE_TOLERANCE)
            ]
            report["suggested"].update(extra)
            defaults = forcefield_profile_defaults(report["matching_profiles"][0])

        if dihedral_style is None:
            # Unlabelled OPLS rows do not fit the other styles.
            rows = read_section(lines, "Dihedral Coeffs")
            try:
                fits_others = validate_dihedral_coeffs(rows, 1) is True
            except ValueError:
                fits_others = True  # ambiguous: the conversion asks for a label
            if not fits_others and validate_dihedral_coeffs(rows, 3) is True:
                dihedral_funct = report["suggested"]["dihedral_funct"] = 3

        with tempfile.TemporaryDirectory() as tmp:
            build_gromacs_itps_and_gro_from_lammps(
                infile=infile,
                forcefield_outfile=os.path.join(tmp, "forcefield.itp"),
                itp_outfile=os.path.join(tmp, "molecule.itp"),
                topol_outfile=os.path.join(tmp, "topol.top"),
                gro_outfile=os.path.join(tmp, "system.gro"),
                defaults=defaults,
                residue_block_sizes=(max(report["counts"]["atoms"], 1),),
                residue_block_names=("MOL",),
                residue_block_counts=(1,),
                dihedral_funct=dihedral_funct,
                total_charge_tolerance=total_charge_tolerance,
                lammps_input=lammps_input,
                **extra,
                write_sorted_infile_copy=False,
            )
        report["convertible"] = True
    except (ValueError, RuntimeError) as exc:
        report["error"] = str(exc)
    finally:
        logger.handlers, logger.propagate = handlers, propagate
        logger.setLevel(level)
    report["warnings"] = list(dict.fromkeys(collector.messages))
    return report


# ============================================================================
# CLI INTERFACE
# ============================================================================

class _ArgumentParser(argparse.ArgumentParser):
    """Argument parser that can report usage errors as JSON."""

    json_output = False

    def error(self, message):
        if self.json_output:
            _print_json_error("ArgumentError", message, 3)
            sys.exit(3)
        super().error(message)


def _print_json_error(error_type, message, exit_code):
    print(json.dumps({
        "status": "error", "exit_code": exit_code,
        "error_type": error_type, "message": message,
    }, indent=2))


def parse_args(argv=None):
    # CLI argument parsing for direct script usage.
    if argv is None:
        argv = sys.argv[1:]

    parser = _ArgumentParser(
        description="Convert LAMMPS data file to GROMACS topology and coordinate files.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Direct script usage
  %(prog)s --infile data.aftercrosslink_coeff --molecule PVA_GLU_NETWORK --system wetting \\
           --residue-sizes 73 73 31 --residue-counts 1 1 1 --residue-names PVA PVA GLU --forcefield-profile amber
        """
    )

    parser.json_output = "--json" in argv or "--inspect" in argv

    # Required arguments
    parser.add_argument(
        "--infile", "-i",
        required=True,
        help="Input LAMMPS data file with force field parameters (coeff sections)"
    )

    # Machine-readable modes
    parser.add_argument(
        "--inspect",
        action="store_true",
        help=(
            "Print a JSON description of the data file, including whether it converts, "
            "and write no files. Needs only --infile"
        )
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print the result or error as one JSON object on stdout"
    )

    parser.add_argument(
        "--lammps-input",
        default=None,
        help=(
            "LAMMPS input script of the source simulation. The conversion stops if its styles, "
            "pair_modify mix or special_bonds do not match the selected options"
        )
    )

    # Output options
    parser.add_argument(
        "--molecule", "-m",
        default="MOL",
        help="Molecule name for topology (default: MOL)"
    )
    parser.add_argument(
        "--system", "-s",
        default="SYSTEM",
        help="System name (default: SYSTEM)"
    )
    parser.add_argument(
        "--forcefield-out",
        default="forcefield.itp",
        help="Output forcefield file (default: forcefield.itp)"
    )
    parser.add_argument(
        "--itp-out",
        default=None,
        help="Output molecule topology file (default: <molecule>.itp)"
    )
    parser.add_argument(
        "--topol-out",
        default="topol.top",
        help="Output system topology file (default: topol.top)"
    )
    parser.add_argument(
        "--gro-out",
        default="system.gro",
        help="Output coordinate file (default: system.gro)"
    )

    # Residue assignment (required unless --inspect is used)
    parser.add_argument(
        "--residue-sizes",
        type=int,
        nargs="+",
        help="Atoms per residue block definition (e.g., 21 12 9)"
    )
    parser.add_argument(
        "--residue-names",
        type=str,
        nargs="+",
        help="Residue names for each block definition (e.g., ASP BEN ETH)"
    )
    parser.add_argument(
        "--residue-counts",
        type=int,
        nargs="+",
        help="Repeat count for each residue size/name entry (e.g., 1 2 5)"
    )
    parser.add_argument(
        "--repeat",
        "-R",
        action="store_true",
        help="Repeat the full residue block pattern until all atoms are assigned (requires an exact multiple)"
    )

    # Function types for bonded interactions
    parser.add_argument(
        "--bond-funct",
        type=int,
        default=1,
        help="GROMACS bond function type; only 1 (harmonic) is supported (default: 1)"
    )
    parser.add_argument(
        "--angle-funct",
        type=int,
        default=1,
        help="GROMACS angle function override; only 1 is supported (default: 1)"
    )
    parser.add_argument(
        "--dihedral-funct",
        type=int,
        default=1,
        choices=[1, 3, 9],
        help="GROMACS dihedral function type: 1=proper periodic, 3=OPLS/RB, 9=multi (default: 1)"
    )
    parser.add_argument(
        "--improper-funct",
        type=int,
        default=4,
        choices=[2, 4],
        help=(
            "GROMACS improper function type for CVFF impropers; only 4 is valid for them. "
            "Fourier impropers always use 2 (default: 4)"
        )
    )
    parser.add_argument(
        "--charge-tolerance",
        type=float,
        default=1e-6,
        help="Largest accepted net charge in e (default: 1e-6)"
    )
    parser.add_argument(
        "--pairs-funct",
        type=int,
        default=1,
        choices=[1, 2],
        help="GROMACS pairs function type: 1=global scaling, 2=explicit per-pair parameters (default: 1)"
    )
    parser.add_argument(
        "--pairs-fudge-qq",
        type=float,
        default=None,
        help="Per-pair Coulomb scaling for --pairs-funct 2 (default: profile fudgeQQ)"
    )
    parser.add_argument(
        "--pairs-fudge-lj",
        type=float,
        default=None,
        help="Per-pair Lennard-Jones scaling for --pairs-funct 2 (default: profile fudgeLJ)"
    )
    parser.add_argument(
        "--comb-rule",
        type=str,
        choices=["amber", "opls"],
        default=None,
        help=(
            "Deprecated compatibility alias for the amber or opls profile."
        ),
    )
    parser.add_argument(
        "--forcefield-profile",
        choices=sorted(FORCEFIELD_PROFILES),
        default=None,
        help=(
            "Required nonbonded profile for GROMACS [defaults]; must match pair_modify "
            "mix and special_bonds in the LAMMPS input. "
            "Choices include amber, glycam, opls, oplsua, uff, interface, and interface-cvff. "
            "Parameters still come from the LAMMPS data file."
        ),
    )

    # Algorithm options
    parser.add_argument(
        "--pairs-method",
        choices=["bfs", "networkx"],
        default="bfs",
        help="Algorithm for finding 1-4 pairs (default: bfs)"
    )

    # Verbosity
    parser.add_argument(
        "--quiet", "-q",
        action="store_true",
        help="Suppress info messages"
    )

    try:
        args = parser.parse_args(argv)
        if not args.inspect:
            missing = [
                option for option, value in (
                    ("--residue-sizes", args.residue_sizes),
                    ("--residue-names", args.residue_names),
                    ("--residue-counts", args.residue_counts),
                ) if value is None
            ]
            if missing:
                parser.error(f"the following arguments are required: {', '.join(missing)}")
        return args
    except SystemExit as e:
        # argparse exits with code 2 for argument errors
        # Map to code 3 for "invalid input" to avoid conflict with file not found (2)
        if e.code == 2:
            sys.exit(3)
        else:
            raise


def main(argv=None):

    args = parse_args(argv)

    if args.quiet or args.json:
        logger.setLevel(logging.WARNING)

    collector = _WarningCollector()
    if args.json and not args.inspect:
        logger.addHandler(collector)

    def fail(heading, message, exc, exit_code):
        if args.json or args.inspect:
            _print_json_error(type(exc).__name__, str(exc), exit_code)
        else:
            print(f"\nERROR: {heading}\n  {message}")
        sys.exit(exit_code)

    # Handle itp output filename
    itp_out = args.itp_out if args.itp_out else f"{args.molecule}.itp"
    
    # Handle gro output
    gro_out = args.gro_out

    # Handle residue blocks
    residue_sizes = tuple(args.residue_sizes) if args.residue_sizes else None
    residue_names = tuple(args.residue_names) if args.residue_names else None
    residue_counts = tuple(args.residue_counts) if args.residue_counts else None
    try:
        if args.inspect:
            report = inspect_lammps_data(
                args.infile, args.charge_tolerance, args.lammps_input
            )
            print(json.dumps(report, indent=2))
            sys.exit(0 if report["convertible"] else 3)

        if args.comb_rule is not None and args.forcefield_profile is not None:
            raise ValueError(
                "--comb-rule cannot be combined with --forcefield-profile; "
                "select one named profile instead."
            )
        profile = args.comb_rule or args.forcefield_profile
        if profile is None:
            raise ValueError(
                "--forcefield-profile is required: the data file does not store the LJ "
                "mixing rule or 1-4 scaling. Choose the profile that matches pair_modify "
                f"mix and special_bonds in your LAMMPS input: {', '.join(FORCEFIELD_PROFILES)}."
            )
        defaults = forcefield_profile_defaults(profile)

        # Run conversion
        build_gromacs_itps_and_gro_from_lammps(
            infile=args.infile,
            forcefield_outfile=args.forcefield_out,
            itp_outfile=itp_out,
            topol_outfile=args.topol_out,
            gro_outfile=gro_out,
            molecule_name=args.molecule,
            system_name=args.system,
            defaults=defaults,
            residue_block_sizes=residue_sizes,
            residue_block_names=residue_names,
            residue_block_counts=residue_counts,
            repeat_residue_blocks=args.repeat,
            bond_funct=args.bond_funct,
            angle_funct=args.angle_funct,
            dihedral_funct=args.dihedral_funct,
            improper_funct=args.improper_funct,
            pairs_funct=args.pairs_funct,
            pairs_fudge_qq=args.pairs_fudge_qq,
            pairs_fudge_lj=args.pairs_fudge_lj,
            pairs_method=args.pairs_method,
            total_charge_tolerance=args.charge_tolerance,
            lammps_input=args.lammps_input,
        )

        if args.json:
            print(json.dumps({
                "status": "ok",
                "exit_code": 0,
                "outputs": {
                    "sorted_data": _sorted_copy_path(args.infile),
                    "forcefield": args.forcefield_out,
                    "molecule": itp_out,
                    "topology": args.topol_out,
                    "coordinates": gro_out,
                },
                "forcefield_profile": profile,
                "checked_against_lammps_input": args.lammps_input is not None,
                "warnings": collector.messages,
            }, indent=2))
            sys.exit(0)

        # Print summary
        print("\nGenerated files:")
        print(f"  {_sorted_copy_path(args.infile)}")
        print(f"  {args.forcefield_out}")
        print(f"  {itp_out}")
        print(f"  {args.topol_out}")
        print(f"  {gro_out}")

        print("\nNext steps (GROMACS commands):")
        print(f"  gmx grompp -f md.mdp -c {gro_out} -p {args.topol_out} -o md.tpr")
        print("  gmx mdrun -v -deffnm md")
        
        sys.exit(0)  # Successful completion

    except FileNotFoundError as e:
        fail("Input file not found", e, e, 2)
    except ValueError as e:
        fail("Invalid input", e, e, 3)  # Also used by argparse errors
    except RuntimeError as e:
        fail("Conversion failed", e, e, 4)
    except Exception as e:
        fail("Unexpected error", f"{type(e).__name__}: {e}", e, 1)
    finally:
        logger.removeHandler(collector)


if __name__ == "__main__":
    main()
