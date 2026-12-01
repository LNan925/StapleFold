"""CPU-only, versioned identities for registered staple stereochemistry.

The historical graph hash is unchanged. A separate reference hash binds the
ordered substituents and the interpretation used by the geometry validator.
General alkene CIP assignment is deliberately unsupported: for double staples
we accept only neutral CH=CH, with one heavy substituent on each endpoint.
"""
from __future__ import annotations

import re

from .chemistry import graph_hash
from .io import object_hash, require

REFERENCE_VERSION = 1
DOUBLE_REFERENCE = "neutral_CH=CH_unique_heavy_substituents;abs_dihedral_gt_90_is_E"
SINGLE_REFERENCE = "single_bond_no_EZ_reference"
_HEAVY_ELEMENTS = frozenset((
    "He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La "
    "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi "
    "Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt "
    "Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split())

# Frozen bindings of the five schema-1 bundles audited on 2026-12-01.
# These are data identities, not case-name exceptions. No on-disk fixture is
# read here, and changing a local fixture cannot authorize a different binding.
LEGACY_REFERENCE_SHA256 = {
    # 2LDA_cis_Z
    "c0b82defdb472cfef0ade772ae6af70e8c45751607000dced4a9cfc6568af2f9":
        "aaa7bd25a53aa67bf8993174ef6ecc0007061201cfa287fbcdef6a2972915af2",
    # 2MYL_cis_Z
    "383a784175227af4ec578e4d9fc28af1b3c143371804d2b42e5e91214efb492a":
        "6341d1aa900d4556a50b9c8b541942d84004a2ddafe3e2fdeef1dd49391a9398",
    # 9FL8
    "1ed23aa3dc21f377a2d623985823a015e8a8162f08d9a61d151f0d0042cfb5ec":
        "c458bd6fb193dee5e90705c995aafc202bf3e1f74d77f460539d255243ae9643",
    # 9GF9
    "fea0f83e4312d44a50b31f7e9f3f5216aea60fea9617c852990a887b3f6a2c3e":
        "f0e3d5c46e6a6952c465f3e69594fe20e9c05a93dfd617708e0d982a423d070e",
    # 9GFC
    "dcfb53bf8a4a13b3fa550029f95e52506205e5d87c60ae07d4359d92430e1f05":
        "807cde2132d884dd101e05176ce642498d78cef2beb8dab0c2fd9d43b079e856",
}


def validate_staple_reference(spec, crosslink=None, require_metadata=True):
    """Validate endpoint/neighbor chemistry and return a new normalized identity.

    ``require_metadata=False`` permits a missing legacy single-bond descriptor
    and returns None. Strict manifest callers always require the descriptor.
    """
    require(isinstance(spec, dict), "Stereo reference requires a chemical graph")
    atoms, bonds = spec.get("atoms"), spec.get("bonds")
    require(isinstance(atoms, list) and atoms and all(isinstance(a, dict) for a in atoms),
            "Stereo reference requires registered atoms")
    require(all(type(a.get("index")) is int and a["index"] == i for i, a in enumerate(atoms)),
            "Stereo reference atom indices must be consecutive integers")
    require(all(type(a.get("residue")) is int and a["residue"] > 0
                and isinstance(a.get("name"), str) and a["name"] for a in atoms),
            "Stereo reference requires valid residue and atom names")
    require(isinstance(bonds, list) and all(isinstance(b, dict) for b in bonds),
            "Stereo reference requires registered bonds")
    edges = {}
    for bond in bonds:
        pair = bond.get("atoms")
        require(isinstance(pair, list) and len(pair) == 2
                and all(type(i) is int and 0 <= i < len(atoms) for i in pair)
                and pair[0] != pair[1], "Stereo reference has invalid bond endpoints")
        key = frozenset(pair)
        require(key not in edges, "Stereo reference has duplicate bonds")
        require(type(bond.get("order")) is int and bond["order"] in (1, 2, 3),
                "Stereo reference requires integer chemical bond orders")
        edges[key] = bond["order"]
    staples = [b for b in bonds if b.get("kind") == "staple"]
    require(len(staples) == 1, "Stereo reference requires exactly one actual staple bond")
    actual = staples[0]
    staple = spec.get("staple")
    if staple is None and not require_metadata and actual["order"] == 1:
        return None
    require(isinstance(staple, dict), "Registered staple stereo metadata is required")
    positions, names = staple.get("positions"), staple.get("atoms")
    require(isinstance(positions, list) and len(positions) == 2
            and all(type(r) is int and r > 0 for r in positions), "Invalid staple reference positions")
    require(isinstance(names, list) and len(names) == 2
            and all(isinstance(n, str) and n for n in names), "Invalid staple reference atom names")
    lookup = {(a["residue"], a["name"]): a["index"] for a in atoms}
    require(len(lookup) == len(atoms), "Stereo reference has duplicate atom identities")
    keys = list(zip(positions, names))
    require(all(k in lookup for k in keys), "Stereo reference endpoint is absent from the graph")
    endpoints = [lookup[k] for k in keys]
    require(len(set(endpoints)) == 2 and set(endpoints) == set(actual["atoms"]),
            "Stereo reference endpoints differ from the actual staple bond")
    order = staple.get("order")
    require(type(order) is int and order in (1, 2) and order == actual["order"],
            "Stereo reference bond order differs from the actual staple bond")
    stereo = staple.get("stereo")
    if crosslink is not None:
        require(isinstance(crosslink, dict) and crosslink.get("positions") == positions
                and crosslink.get("atoms") == names and type(crosslink.get("bond_order")) is int
                and crosslink["bond_order"] == order and crosslink.get("stereo") == stereo,
                "Registered staple reference and requested E/Z crosslink differ")
    neighbors = staple.get("stereo_neighbors")
    if order == 1:
        require(stereo is None and (neighbors is None or neighbors == []),
                "Single staple bond cannot declare E/Z stereo or stereo_neighbors")
        neighbors = []
        definition = SINGLE_REFERENCE
    else:
        require(stereo in ("E", "Z"), "Double staple reference requires explicit E/Z stereo")
        require(isinstance(neighbors, list) and len(neighbors) == 2
                and all(type(i) is int and 0 <= i < len(atoms) for i in neighbors),
                "Double staple stereo_neighbors must be two valid integer atom indices")
        require(len(set(endpoints + neighbors)) == 4, "Double staple stereo reference needs four distinct atoms")
        for endpoint, other, neighbor in zip(endpoints, endpoints[::-1], neighbors):
            require(frozenset((endpoint, neighbor)) in edges,
                    "Double staple stereo_neighbors must follow endpoint order and adjacency")
            atom = atoms[endpoint]
            require(atom.get("element") == "C" and type(atom.get("formal_charge")) is int
                    and atom["formal_charge"] == 0,
                    "Unsupported E/Z chemistry: only neutral CH=CH endpoints are supported")
            attached = [(next(i for i in pair if i != endpoint), value)
                        for pair, value in edges.items() if endpoint in pair]
            substituents = [(i, value) for i, value in attached if i != other]
            neighbor_element = atoms[neighbor].get("element")
            require(len(substituents) == 1 and substituents[0] == (neighbor, 1)
                    and sum(value for _, value in attached) == 3
                    and isinstance(neighbor_element, str) and neighbor_element in _HEAVY_ELEMENTS,
                    "Unsupported E/Z chemistry: each endpoint needs one unique heavy single-bond substituent and one implicit H; general CIP assignment is not supported")
        definition = DOUBLE_REFERENCE
    return {
        "reference_version": REFERENCE_VERSION,
        "chemical_graph_sha256": graph_hash(spec),
        "positions": list(positions), "atoms": list(names),
        "endpoint_indices": endpoints, "bond_order": order,
        "expected_EZ": stereo, "stereo_neighbors": list(neighbors),
        "reference_definition": definition,
    }


def stereo_reference_sha256(spec, crosslink=None):
    """Hash a validated reference without changing the historical graph hash."""
    return object_hash(validate_staple_reference(spec, crosslink))


def validate_stereo_manifest(spec, manifest, crosslink=None):
    """Require schema-2 binding, or the exact archived schema-1 five-case identity."""
    require(isinstance(manifest, dict), "Stereo reference requires a parameter manifest")
    version = manifest.get("schema_version")
    require(type(version) is int and version in (1, 2), "Unsupported strict_manifest schema_version")
    reference = validate_staple_reference(spec, crosslink)
    require(manifest.get("chemical_graph_sha256") == reference["chemical_graph_sha256"],
            "Stereo manifest chemical_graph_sha256 differs from the registered graph")
    digest = object_hash(reference)
    declared = manifest.get("stereo_reference_sha256")
    if version == 1:
        require(LEGACY_REFERENCE_SHA256.get(reference["chemical_graph_sha256"]) == digest,
                "Schema-1 stereo reference is not one of the five fixed audited bindings; provide schema_version=2 and an explicit stereo_reference_sha256")
        require(declared is None or declared == digest, "Schema-1 declared stereo reference hash differs")
    else:
        require(isinstance(declared, str) and re.fullmatch(r"[0-9a-f]{64}", declared) is not None
                and declared == digest, "Schema-2 stereo_reference_sha256 does not bind the requested E/Z reference")
    return {"schema_version": version, "stereo_reference_sha256": digest, "reference": reference}
