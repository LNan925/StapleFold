"""Residue-name boundaries for the strict ff14SB protocol (stdlib only).

Aliases translate a custom Amber name to its registered CCD identity. They must
never redefine a standard residue, its protonation state, or an end group. The
registered graph determines which positions need the standard-library audit;
the user-controlled additional_residues dictionary cannot remove positions.
"""
from __future__ import annotations

import re


STANDARD_CCD_NAMES = frozenset(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)
STANDARD_VARIANT_IDENTITIES = {name: name for name in STANDARD_CCD_NAMES}
STANDARD_VARIANT_IDENTITIES.update(
    HID="HIS", HIE="HIS", HIP="HIS", CYX="CYS", CYM="CYS",
    ASH="ASP", GLH="GLU", LYN="LYS",
)
CAP_IDENTITIES = {
    "ACE": "ACE", "NHE": "NH2CAP", "NH2": "NH2CAP",
    "NH2CAP": "NH2CAP", "NME": "NME",
}
ONE_LETTER_IDENTITIES = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
))
RESERVED_RESIDUE_NAMES = frozenset(
    set(STANDARD_VARIANT_IDENTITIES) | set(CAP_IDENTITIES) |
    set(ONE_LETTER_IDENTITIES) |
    {prefix + name for prefix in ("N", "C") for name in STANDARD_VARIANT_IDENTITIES}
)


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _name(value, label):
    _require(isinstance(value, str) and re.fullmatch(r"[A-Z][A-Z0-9]*", value),
             f"{label} must be an uppercase residue identifier")
    return value


def _amber_parts(name):
    """Return (registered family, exact base variant, terminal prefix) or None."""
    if name in CAP_IDENTITIES:
        return CAP_IDENTITIES[name], name, ""
    if name in STANDARD_VARIANT_IDENTITIES:
        return STANDARD_VARIANT_IDENTITIES[name], name, ""
    if len(name) > 1 and name[0] in ("N", "C") and name[1:] in STANDARD_VARIANT_IDENTITIES:
        return STANDARD_VARIANT_IDENTITIES[name[1:]], name[1:], name[0]
    return None


def canonical_amber_identity(name):
    """Map an Amber standard/protonation/terminal name to its registered family.

    This does not choose a protonation state. The exact Amber variant remains
    separately checked against the declared and observed topology names.
    Unknown/custom names return None; one-letter sequence tokens are not Amber
    topology names.
    """
    if not isinstance(name, str):
        return None
    parts = _amber_parts(name)
    return parts[0] if parts else None


def _residues(spec):
    residues = spec.get("residues")
    _require(isinstance(residues, list) and residues, "Registered residues are required")
    for index, residue in enumerate(residues):
        _require(isinstance(residue, dict) and type(residue.get("position")) is int
                 and residue["position"] == index + 1,
                 "Registered residue positions must be contiguous and 1-based")
        _name(residue.get("ccd"), "Registered CCD")
    return residues


def standard_residue_positions(spec):
    """Return zero-based standard/cap positions, derived only from graph identity."""
    return frozenset(index for index, residue in enumerate(_residues(spec))
                     if canonical_amber_identity(residue["ccd"]) is not None)


def validate_residue_contract(spec, manifest):
    """Reject namespace impersonation; return standard positions -> Amber names.

    Call this from manifest validation and independently from physical auditing.
    The result includes standard terminal caps whose library parameters must
    also be preserved. Existing parameter hashes and full chemistry checks are
    still required; this function only establishes residue-name identities.
    """
    residues = _residues(spec)
    additional = manifest.get("additional_residues", {})
    aliases = manifest.get("residue_aliases", {})
    _require(isinstance(additional, dict), "additional_residues must be an object")
    _require(isinstance(aliases, dict), "residue_aliases must be an object")
    for name in additional:
        _name(name, "Additional residue name")
        _require(name not in RESERVED_RESIDUE_NAMES,
                 f"additional_residues cannot redefine reserved standard/cap name {name}")
    for source, target in aliases.items():
        _name(source, "Residue alias source")
        _name(target, "Residue alias target")
        if source in RESERVED_RESIDUE_NAMES:
            identity = ONE_LETTER_IDENTITIES.get(source) or canonical_amber_identity(source)
            _require(target in (source, identity),
                     f"Reserved standard/cap alias {source} cannot be remapped to {target}")
        else:
            _require(target not in RESERVED_RESIDUE_NAMES,
                     f"Custom alias {source} cannot impersonate reserved standard/cap name {target}")

    native = manifest.get("amber_residue_names")
    _require(isinstance(native, list) and len(native) == len(residues),
             "amber_residue_names must cover every registered residue")
    standard = {}
    for index, (residue, amber) in enumerate(zip(residues, native)):
        _name(amber, "Amber residue name")
        ccd = residue["ccd"]
        graph_parts, native_parts = _amber_parts(ccd), _amber_parts(amber)
        if graph_parts is None:
            _require(amber not in RESERVED_RESIDUE_NAMES,
                     f"Custom CCD {ccd} cannot use reserved standard/cap Amber name {amber}")
            _require(aliases.get(amber, amber) == ccd,
                     f"Custom Amber identity differs at residue {index + 1}: {amber} -> {ccd}")
            continue
        family, graph_variant, _ = graph_parts
        _require(native_parts is not None and native_parts[0] == family,
                 f"Standard/cap CCD {ccd} cannot use custom or different Amber name {amber}")
        _, native_variant, terminal = native_parts
        _require(native_variant != "HIS", "Standard histidine requires explicit HID/HIE/HIP")
        if graph_variant in STANDARD_VARIANT_IDENTITIES and graph_variant != family:
            _require(native_variant == graph_variant,
                     f"Declared protonation/disulfide variant {ccd} differs from {amber}")
        if family in ("ACE", "NME"):
            _require(amber == family, f"Terminal cap {ccd} must retain Amber name {family}")
        elif family == "NH2CAP":
            _require(amber == "NHE", "Amide cap must use native Amber NHE")
        if terminal:
            _require((terminal == "N" and index == 0) or
                     (terminal == "C" and index == len(residues) - 1),
                     f"Terminal Amber name {amber} used at an internal residue")
        standard[index] = amber
    return standard


def standard_ff14sb_candidates(spec, manifest, topology_residue_names):
    """Return required standard positions and their permissible library names.

    For a bare terminal PDB name such as ALA, the caller must select among ALA
    and NALA/CALA using the *complete* atom set in the ff14SB library. A missing
    library/atom-set match must fail the audit, never remove the position. This
    helper needs only strings and does not import ParmEd or AmberTools.
    """
    standard = validate_residue_contract(spec, manifest)
    native = manifest["amber_residue_names"]
    observed = list(topology_residue_names)
    _require(len(observed) == len(native), "Topology residue count differs from registered graph")
    candidates = {}
    for index, (expected, actual) in enumerate(zip(native, observed)):
        _name(actual, "Topology residue name")
        if index not in standard:
            _require(actual == expected,
                     f"Custom topology residue name differs at position {index + 1}")
            continue
        family, variant, declared_terminal = _amber_parts(expected)
        actual_parts = _amber_parts(actual)
        _require(actual_parts is not None and actual_parts[1] == variant,
                 f"Standard topology residue identity differs at position {index + 1}: {actual} != {expected}")
        actual_terminal = actual_parts[2]
        for terminal in (declared_terminal, actual_terminal):
            _require(not terminal or (terminal == "N" and index == 0) or
                     (terminal == "C" and index == len(native) - 1),
                     f"Terminal topology name {actual} used at an internal residue")
        _require(not declared_terminal or not actual_terminal or declared_terminal == actual_terminal,
                 f"Topology terminus differs at residue {index + 1}")
        terminal = declared_terminal or actual_terminal
        if terminal:
            names = (terminal + variant,)
        elif family in ("ACE", "NH2CAP", "NME"):
            names = (expected,)
        else:
            names = (variant,)
            if index == 0:
                names += ("N" + variant,)
            if index == len(native) - 1:
                names += ("C" + variant,)
        candidates[index] = names
    return candidates
