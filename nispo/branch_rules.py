from __future__ import annotations

from collections import OrderedDict, defaultdict
from collections.abc import Sequence
import re

try:
    from rdkit import Chem, RDLogger
except Exception:  # pragma: no cover - benchmark environment provides RDKit.
    Chem = None
else:
    RDLogger.DisableLog("rdApp.*")

from .molecule_iteration import iter_bonds
from .branch import BranchRuleSpec, first_branch_name
from .branch_rendering import (
    branch_render_context,
    record_branch_legacy_prefix_call,
    render_branch_candidates,
    select_branch_prefix_text,
)
from .constants import HALO, MULT, REPLACEMENT, ROOTS, SKELETON_ATOMS, replacement_citation_key
from .charge_valence import neutral_lambda_locant
from .formatting import (
    substituent_parent_suffix as _substituent_parent_suffix,
    unsaturated_parent as _unsaturated_parent,
)
from .molecule_cache import mol_cache_dict, mol_cache_get, mol_cache_set
from .simple_prefixes import simple_external_prefix

_LEGACY_BRANCH_PREFIX_CACHE_LIMIT = 32768
_LEGACY_BRANCH_PREFIX_CACHE: OrderedDict[tuple, str] = OrderedDict()
_LEGACY_BRANCH_PREFIX_CACHE_MISS = object()
_BRANCH_PREFIX_CACHE_MISS = object()
_NATIVE_GET_BOND = Chem.Mol.GetBondBetweenAtoms if Chem is not None else None
_NATIVE_BOND_TYPE = Chem.Bond.GetBondType if Chem is not None else None


def can_be_in_parent_skeleton(mol, idx: int) -> bool:
    cache = mol_cache_dict(mol, "parent_skeleton_atom_cache")
    cached = cache.get(idx)
    if cached is not None:
        return cached
    atom = mol.GetAtomWithIdx(idx)
    symbol = atom.GetSymbol()
    result = True
    if symbol not in SKELETON_ATOMS:
        result = False
    elif atom.GetFormalCharge() != 0 and not (symbol == "N" and atom.GetFormalCharge() > 0):
        result = False
    elif symbol == "O" and _is_terminal_carbonyl_oxygen(atom):
        result = False
    elif symbol == "C" and _is_nitrile_carbon(mol, idx):
        result = False
    elif symbol == "C" and _is_terminal_ketene_alpha_carbon(mol, idx):
        result = False
    elif symbol == "N" and _is_nitrile_nitrogen(mol, idx):
        result = False
    elif symbol == "N" and _is_isocyano_nitrogen(mol, idx):
        # N+≡C− is one N-rooted isocyano branch. A replacement parent
        # containing N would cite that same N again in the branch word.
        result = False
    elif symbol == "N" and _is_nitro_nitrogen(mol, idx):
        result = False
    elif symbol == "N" and _is_diazo_nitrogen(mol, idx):
        result = False
    cache[idx] = result
    return result


def replacement_prefixes(mol, path: Sequence[int]) -> str:
    grouped: dict[str, list[str]] = defaultdict(list)
    for pos, idx in enumerate(path, start=1):
        atom = mol.GetAtomWithIdx(idx)
        symbol = atom.GetSymbol()
        if symbol == "N" and atom.GetFormalCharge() > 0:
            grouped["azonia"].append(str(pos))
        elif symbol in REPLACEMENT:
            grouped[REPLACEMENT[symbol]].append(neutral_lambda_locant(atom, pos) or str(pos))
    parts = []
    for term in sorted(grouped, key=replacement_citation_key):
        locants = grouped[term]
        if len(locants) == 1:
            parts.append(f"{locants[0]}-{term}")
        else:
            # Path enumeration already supplies numerical locant order, even
            # when a locant carries a lambda bonding-number annotation.
            parts.append(f"{','.join(locants)}-{MULT.get(len(locants), '')}{term}")
    return "-".join(parts)


def parent_chain_name(mol, path: Sequence[int], as_substituent: bool = False) -> str:
    n = len(path)
    root = ROOTS.get(n)
    if root is None:
        return ""
    ene_locs = []
    yne_locs = []
    # A native bond has one stable type during this pure reader. Read it once
    # rather than crossing the native boundary three times for each single
    # bond. Custom getters retain the established observation sequence.
    native_types = (
        n > 1
        and Chem is not None
        and type(mol) is Chem.Mol
        and type(path) in (tuple, list)
        and Chem.Mol.GetBondBetweenAtoms is _NATIVE_GET_BOND
        and Chem.Bond.GetBondType is _NATIVE_BOND_TYPE
        and "GetBondBetweenAtoms" not in vars(mol)
    )
    if native_types:
        double, triple, single = Chem.BondType.DOUBLE, Chem.BondType.TRIPLE, Chem.BondType.SINGLE
    for i, (a, b) in enumerate(zip(path, path[1:]), start=1):
        bond = mol.GetBondBetweenAtoms(a, b)
        if native_types:
            bond_type = bond.GetBondType()
            if bond_type == double:
                ene_locs.append(i)
            elif bond_type == triple:
                yne_locs.append(i)
            elif bond_type != single:
                return ""
        elif bond.GetBondType() == Chem.BondType.DOUBLE:
            ene_locs.append(i)
        elif bond.GetBondType() == Chem.BondType.TRIPLE:
            yne_locs.append(i)
        elif bond.GetBondType() != Chem.BondType.SINGLE:
            return ""

    base = _unsaturated_parent(root, ene_locs, yne_locs)
    if as_substituent:
        return _substituent_parent_suffix(base)
    return base


def branch_prefix(
    mol,
    idx: int,
    parent_idx: int,
    *,
    assume_simple_external_prefix_miss: bool = False,
) -> str:
    from .charge_words import prefix_drops_charge
    from .modified_acid_prefixes import acyl_from_oxoalkyl, enclosed_single_ligand

    from .replacement_acyl_prefixes import acyl_chain_prefix, acyl_chain_spelling

    text = acyl_chain_prefix(mol, Chem, idx, parent_idx) or _branch_prefix_text(
        mol, idx, parent_idx,
        assume_simple_external_prefix_miss=assume_simple_external_prefix_miss)
    text = enclosed_single_ligand(
        mol, idx, parent_idx, acyl_from_oxoalkyl(mol, idx, parent_idx, text)) if text else text
    if text.endswith("amino") and "yl" in text and (nitrogen := mol.GetAtomWithIdx(idx)).GetAtomicNum() == 7 and (
            nitrogen.GetDegree() == 2 and nitrogen.GetTotalNumHs() == 1):
        from .acyl_chain_prefixes import amido_from_acylamino
        text = amido_from_acylamino(text)
        text = acyl_chain_spelling(mol, Chem, idx, parent_idx, text)
    if prefix_drops_charge(mol, idx, parent_idx, text):
        return ''
    return _with_imine_configuration(mol, idx, parent_idx, text) if "imino" in text else text


def _with_imine_configuration(mol, idx: int, parent_idx: int, text: str) -> str:
    """P-93.4.2.1: cite the C=N configuration at the branch's attachment carbon.

    The imino writers name the ligand without its geometry, which used to be
    lost and made every parent holding such a branch look incomplete.
    """
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetAtomicNum() != 6 or atom.IsInRing():
        return text
    imines = [b.GetOtherAtomIdx(idx) for b in atom.GetBonds()
              if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() != Chem.BondStereo.STEREONONE
              and b.GetOtherAtom(atom).GetAtomicNum() == 7 and b.GetOtherAtomIdx(idx) != parent_idx]
    if len(imines) != 1:
        return text
    from .stereochemistry import _locanted_bond_stereo_descriptors_in_name, assigned_bond_stereochemistry

    inside = collect_subtree(mol, idx, parent_idx)
    rows = [(frozenset((a, b)), kind) for a, b, kind in assigned_bond_stereochemistry(mol, Chem)
            if a in inside and b in inside]
    own = [kind for ends, kind in rows if ends == {idx, imines[0]}]
    cited = _locanted_bond_stereo_descriptors_in_name("(" + text + ")")
    if len(own) != 1 or len(cited) != len(rows) - 1:
        return text
    if text.startswith("1-"):
        return f"(1{own[0]})-{text}"
    return f"({own[0]})-{text}" if text.endswith("methyl") else text


def _branch_prefix_text(
    mol,
    idx: int,
    parent_idx: int,
    *,
    assume_simple_external_prefix_miss: bool = False,
) -> str:
    telemetry = mol_cache_get(mol, "candidate_telemetry")
    if telemetry is not None:
        telemetry.branch_prefix_calls += 1
        active_rule_family = telemetry.active_rule_family or "unknown"
        telemetry.branch_prefix_calls_by_rule[active_rule_family] += 1
    else:
        active_rule_family = ""
    from .centre_parents import aminiumyl_prefix
    cache = mol_cache_dict(mol, "branch_prefix_cache")
    key = (
        idx,
        parent_idx,
        mol.HasProp("_nispo_allow_fragment_substituent_fallback"),
        mol.GetProp("_nispo_fragment_substituent_depth") if mol.HasProp("_nispo_fragment_substituent_depth") else "",
    )
    cached = cache.get(key, _BRANCH_PREFIX_CACHE_MISS)
    if cached is not _BRANCH_PREFIX_CACHE_MISS:
        if telemetry is not None:
            telemetry.branch_prefix_cache_hits += 1
            telemetry.branch_prefix_cache_hits_by_rule[active_rule_family] += 1
        return cached
    if telemetry is not None:
        telemetry.branch_prefix_cache_misses += 1
        telemetry.branch_prefix_cache_misses_by_rule[active_rule_family] += 1
    in_progress = mol_cache_get(mol, "branch_prefix_in_progress")
    if in_progress is None:
        in_progress = mol_cache_set(mol, "branch_prefix_in_progress", set())
    if key in in_progress:
        if telemetry is not None:
            telemetry.branch_prefix_in_progress_rejections += 1
        return ""

    in_progress.add(key)
    try:
        prefix = aminiumyl_prefix(mol, Chem, idx, parent_idx)
        if prefix:
            cache[key] = prefix
            return prefix
        prefix = _hydride_chain_prefix(mol, idx, parent_idx)
        if prefix:
            cache[key] = prefix
            return prefix
        simple_external_prefix_missed = assume_simple_external_prefix_miss
        if not assume_simple_external_prefix_miss:
            prefix = simple_external_prefix(mol, idx, parent_idx)
            if prefix == 'hydroxyoxy':
                prefix = 'hydroperoxy'
            if prefix:
                cache[key] = prefix
                if telemetry is not None:
                    telemetry.branch_prefix_produced[_branch_prefix_telemetry_key(prefix)] += 1
                return prefix
            simple_external_prefix_missed = True
        atom = mol.GetAtomWithIdx(idx)
        if atom.IsInRing() and _same_ring_system_attachment(mol, idx, parent_idx):
            cache[key] = ""
            if telemetry is not None:
                telemetry.branch_prefix_produced["empty"] += 1
            return ""
        if atom.GetIsotope() and atom.GetAtomicNum() in (8, 16, 34, 52):
            from .component_mapping import labelled_chalcogen_branch
            labelled = labelled_chalcogen_branch(mol, Chem, idx, parent_idx)[0]
            if labelled:
                cache[key] = labelled
                return labelled
        from .modified_acid_prefixes import modified_acid_prefix
        acid_derived = modified_acid_prefix(mol, Chem, idx, parent_idx)
        if acid_derived is not None:
            cache[key] = acid_derived[0]
            return acid_derived[0]
        prefix = (_replacement_chain_prefix(mol, idx, parent_idx)
                  or _nitrogen_chain_prefix(mol, idx, parent_idx))
        if prefix:
            cache[key] = prefix
            return prefix
        render_ctx = branch_render_context(mol, Chem)
        prefix = select_branch_prefix_text(
            render_ctx,
            render_branch_candidates(
                render_ctx,
                idx,
                parent_idx,
                assume_simple_external_prefix_miss=simple_external_prefix_missed,
            ),
        )
        if prefix:
            prefix = _localize_attachment_stereo(mol, idx, parent_idx, prefix)
            cache[key] = prefix
            if telemetry is not None:
                telemetry.branch_prefix_produced[_branch_prefix_telemetry_key(prefix)] += 1
            return prefix
        legacy_cache_key = _legacy_branch_prefix_global_cache_key(mol, idx, parent_idx)
        if legacy_cache_key is not None:
            cached_prefix = _legacy_branch_prefix_global_cache_get(legacy_cache_key)
            if cached_prefix is not _LEGACY_BRANCH_PREFIX_CACHE_MISS:
                cache[key] = cached_prefix
                if telemetry is not None:
                    telemetry.branch_prefix_produced[_branch_prefix_telemetry_key(cached_prefix)] += 1
                return cached_prefix
        record_branch_legacy_prefix_call(render_ctx)
        if atom.GetSymbol() == "H":
            prefix = _isotopic_hydrogen_prefix(atom)
        elif atom.IsInRing():
            prefix = _ring_substituent_prefix(mol, idx, parent_idx)
        elif atom.GetSymbol() in HALO:
            prefix = _terminal_halogen_prefix(mol, idx, parent_idx)
            if not prefix:
                rule_sets_by_symbol = _branch_rule_sets()
                rule_sets = rule_sets_by_symbol.get(atom.GetSymbol(), ()) + rule_sets_by_symbol.get("*", ())
                prefix = first_branch_name(rule_sets, mol, idx, parent_idx)
        elif atom.GetSymbol() == "C":
            prefix = _carbon_branch_prefix(mol, idx, parent_idx)
        else:
            rule_sets_by_symbol = _branch_rule_sets()
            rule_sets = rule_sets_by_symbol.get(atom.GetSymbol(), ()) + rule_sets_by_symbol.get("*", ())
            prefix = first_branch_name(rule_sets, mol, idx, parent_idx)
        if not prefix and atom.GetAtomicNum() > 1 and not atom.IsInRing() and _subtree_has_ring(mol, idx, parent_idx):
            prefix = _fragment_named_ring_substituent_prefix(mol, idx, parent_idx)
        prefix = _localize_attachment_stereo(mol, idx, parent_idx, prefix)
        cache[key] = prefix
        if telemetry is not None:
            telemetry_key = _branch_prefix_telemetry_key(prefix)
            telemetry.branch_prefix_produced[telemetry_key] += 1
            telemetry.branch_legacy_prefix_produced[telemetry_key] += 1
            telemetry.branch_legacy_prefix_detail[_branch_prefix_detail_telemetry_key(prefix)] += 1
        if legacy_cache_key is not None:
            _legacy_branch_prefix_global_cache_set(legacy_cache_key, prefix)
        return prefix
    finally:
        in_progress.discard(key)


def _has_rare_ring_element(mol) -> bool:
    cache = mol_cache_dict(mol, "rare_ring_elements")
    if "any" not in cache:
        cache["any"] = any(a.IsInRing() and a.GetAtomicNum() not in (6, 7, 8, 16)
                           for a in mol.GetAtoms())
    return cache["any"]


def _hydride_chain_prefix(mol, idx: int, parent_idx: int) -> str:
    """P-68.2, P-68.3: lambda hydride, phosphinothioyl and hydrazinyl prefixes."""
    root = mol.GetAtomWithIdx(idx)
    number = root.GetAtomicNum()
    if root.IsInRing():
        if not _has_rare_ring_element(mol):
            return ""
        from .heteroelement_rings import ring_prefix

        return ring_prefix(mol, Chem, idx, parent_idx)
    if number in (8, 15, 16, 34, 52) and any(
            n.GetAtomicNum() == number and n.GetIdx() != parent_idx for n in root.GetNeighbors()):
        from .heteroatom_prefixes import hydride_run_prefix

        text = hydride_run_prefix(mol, Chem, idx, parent_idx)
        if text:
            return text
    if number not in (7, 15, 33, 51, 83) or number == 7 and not any(
            n.GetAtomicNum() == 7 and n.GetIdx() != parent_idx for n in root.GetNeighbors()):
        return ""
    from .heteroatom_prefixes import preferred_hydride_prefix

    return preferred_hydride_prefix(mol, Chem, idx, parent_idx)


def _nitrogen_chain_prefix(mol, idx: int, parent_idx: int) -> str:
    """P-68.3.1.3: triazenyl and formazanyl groups are hydride prefixes."""
    root = mol.GetAtomWithIdx(idx)
    if root.IsInRing() or root.GetAtomicNum() not in (6, 7) or not any(
            n.GetAtomicNum() == 7 for n in root.GetNeighbors()):
        return ""
    from .heteroatom_parent_methods import nitrogen_chain_prefix

    return nitrogen_chain_prefix(mol, idx, parent_idx)


def _replacement_chain_prefix(mol, idx: int, parent_idx: int) -> str:
    """P-46.1.2/P-51.4.1: a chain of four or more heterounits is one 'a' prefix."""
    from .acyclic_parent_scope import may_hold_replacement_chain

    root = mol.GetAtomWithIdx(idx)
    if (root.GetAtomicNum() != 6 or root.IsInRing() or not may_hold_replacement_chain(mol)
            or any(b.GetBondTypeAsDouble() != 1 and b.GetOtherAtom(root).GetAtomicNum() != 6
                   for b in root.GetBonds())):
        return ""
    atoms = collect_subtree(mol, idx, parent_idx)
    if any(mol.GetAtomWithIdx(i).GetIsotope() for i in atoms):
        return ""
    paths = rooted_paths(mol, idx, atoms)
    if not paths or len(paths[0]) < 5 or all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in paths[0]):
        return ""
    return substituent_from_root(mol, idx, parent_idx)


def _legacy_branch_prefix_global_cache_get(cache_key: tuple):
    cached = _LEGACY_BRANCH_PREFIX_CACHE.get(cache_key, _LEGACY_BRANCH_PREFIX_CACHE_MISS)
    if cached is not _LEGACY_BRANCH_PREFIX_CACHE_MISS:
        _LEGACY_BRANCH_PREFIX_CACHE.move_to_end(cache_key)
    return cached


def _localize_attachment_stereo(mol, idx, parent_idx, prefix):
    """Keep a branch attachment's configuration out of whole-name fallback."""
    from .component_vocabulary import preferred_component
    prefix=preferred_component(prefix)
    atom = mol.GetAtomWithIdx(idx)
    if (not prefix or not int(atom.GetChiralTag())
            or atom.GetAtomicNum() != 6 or atom.GetFormalCharge() or atom.GetIsotope()
            or re.match(r'^\((?:cis|trans)\)-', prefix)):
        return prefix
    from .stereochemistry import assigned_atom_stereochemistry
    descriptor = dict(assigned_atom_stereochemistry(mol, Chem, include_pseudo=True)).get(idx)
    if descriptor not in {'R', 'S'}:
        return prefix
    attachment = re.search(r"-(\d+[a-z']*)-yl$", prefix)
    locant = attachment[1] if attachment else None
    ring_neighbors = [a for a in atom.GetNeighbors()
                      if a.GetIdx() != parent_idx and a.IsInRing()]
    if locant is None and not atom.IsInRing():
        if len(ring_neighbors) == 2 and atom.GetTotalNumHs() == 1 and prefix.endswith('methyl'):
            locant = ''  # The one-carbon parent has one possible atom.
        elif any(prefix.endswith(root + 'yl') for root in ROOTS.values()):
            locant = '1'  # An unlocanted alkyl ending introduces valence at 1.
    if locant is None:
        return prefix
    leading = re.match(r"^\((?P<fields>(?:\d+[a-z']*)?[RSrsEZ](?:,(?:\d+[a-z']*)?[RSrsEZ])*)\)-", prefix)
    fields = leading['fields'].split(',') if leading else []
    # An embedded child's descriptor does not describe the attachment. Only
    # the owning prefix's leading stereo group can already contain this site.
    if (any(field in {'R', 'S', 'r', 's'} for field in fields)
            or any(re.fullmatch(re.escape(locant) + '[RSrs]', field) for field in fields)):
        return prefix
    fields.append(locant + descriptor)
    def key(field):
        match = re.match(r"(\d+)([a-z']*)", field)
        return (int(match[1]), match[2], field[-1]) if match else (0, '', field[-1])
    fields.sort(key=key)
    body = prefix[leading.end():] if leading else prefix
    return '(' + ','.join(fields) + ')-' + body


def _legacy_branch_prefix_global_cache_set(cache_key: tuple, prefix: str) -> None:
    _LEGACY_BRANCH_PREFIX_CACHE[cache_key] = prefix
    _LEGACY_BRANCH_PREFIX_CACHE.move_to_end(cache_key)
    while len(_LEGACY_BRANCH_PREFIX_CACHE) > _LEGACY_BRANCH_PREFIX_CACHE_LIMIT:
        _LEGACY_BRANCH_PREFIX_CACHE.popitem(last=False)


def _legacy_branch_prefix_global_cache_key(mol, idx: int, parent_idx: int) -> tuple | None:
    # Do not reuse rendered branch names across molecules. Benchmarks should
    # measure each molecule as an independent naming task; per-molecule caches
    # still cover repeated branch requests inside one molecule.
    return None


def _branch_component_atoms(mol, idx: int, parent_idx: int) -> tuple[int, ...]:
    cache = mol_cache_dict(mol, "branch_component_atoms")
    key = (idx, parent_idx)
    cached = cache.get(key)
    if cached is not None:
        return cached
    atoms: set[int] = set()
    stack = [idx]
    while stack:
        current = stack.pop()
        if current == parent_idx or current in atoms:
            continue
        atoms.add(current)
        atom = mol.GetAtomWithIdx(current)
        for neighbor in atom.GetNeighbors():
            nidx = neighbor.GetIdx()
            if nidx == parent_idx or nidx in atoms:
                continue
            stack.append(nidx)
    result = tuple(sorted(atoms))
    cache[key] = result
    return result


def _component_has_assigned_stereo(mol, atoms: tuple[int, ...], parent_bond) -> bool:
    atom_set = set(atoms)
    if str(parent_bond.GetStereo()) != "STEREONONE":
        return True
    for idx in atoms:
        atom = mol.GetAtomWithIdx(idx)
        if int(atom.GetChiralTag()) != 0:
            return True
    for bond in iter_bonds(mol):
        if bond.GetBeginAtomIdx() not in atom_set or bond.GetEndAtomIdx() not in atom_set:
            continue
        if str(bond.GetStereo()) != "STEREONONE":
            return True
    return False


def _legacy_parent_atom_cache_facts(atom) -> tuple:
    return (
        atom.GetAtomicNum(),
        atom.GetFormalCharge(),
        atom.GetIsotope(),
        atom.GetIsAromatic(),
        atom.IsInRing(),
    )


def _legacy_parent_bond_cache_facts(bond) -> tuple:
    return (
        str(bond.GetBondType()),
        bond.GetIsAromatic(),
        str(bond.GetBondDir()),
    )


def _branch_prefix_telemetry_key(prefix: str) -> str:
    if not prefix:
        return "empty"
    if len(prefix) <= 40 and "(" not in prefix:
        return prefix
    return "complex"


def _branch_prefix_detail_telemetry_key(prefix: str) -> str:
    if not prefix:
        return "empty"
    if len(prefix) <= 160:
        return prefix
    if prefix.startswith("("):
        return "long-parenthesized"
    if prefix[:1].isdigit():
        return "long-locanted"
    return "long-prefix"


def _isotopic_hydrogen_prefix(atom) -> str:
    if atom.GetIsotope() == 2:
        return "deuterio"
    if atom.GetIsotope() == 3:
        return "tritio"
    return ""


def _terminal_halogen_prefix(mol, idx: int, parent_idx: int) -> str:
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetFormalCharge() != 0:
        return ""
    bond = mol.GetBondBetweenAtoms(idx, parent_idx)
    if bond is None or bond.GetBondType() != Chem.BondType.SINGLE:
        return ""
    if any(nbr.GetIdx() != parent_idx and nbr.GetAtomicNum() > 1 for nbr in atom.GetNeighbors()):
        return ""
    isotope = atom.GetIsotope()
    symbol = atom.GetSymbol()
    name = HALO.get(symbol, "")
    if not name:
        return ""
    if atom.GetTotalValence() > 1:
        return "" if isotope else f"lambda{atom.GetTotalValence()}-{name[:-1]}anyl"
    return f"[{isotope}{symbol}]{name}" if isotope else name


from .branch.carbon import (
    _parenthesize_complex_prefix,
    _resource_prefix,
    _carbon_prefix,
    _carbon_branch_prefix,
    _deuterated_methyl_prefix,
    _isotopic_methyl_prefix,
    _has_neighbor_bond,
    _subtree_has_ring,
    _branch_rule_sets,
    _nitro_branch_predicate,
    _alkylidene_prefix,
    _functionalized_ethylidene_prefix,
    _hetero_methylidene_prefix,
    _enal_substituent_prefix,
    _enone_substituent_prefix,
    _haloethenyl_prefix,
    _ketenyl_prefix,
    _aldehyde_carbon,
    _iodanyl_acyloxy_prefix,
    _acyloxy_ligand_name,
    _acyl_parent_name,
    _linear_carbon_chain,
)

from .branch.ring_substituents import (
    _ring_substituent_prefix,
    _generic_polycyclic_ring_substituent_prefix,
    _same_ring_system_attachment,
    _ring_alkyl_prefix,
    _aryloxy_methyl_prefix,
    _iminomethyl_prefix,
    _difluoro_substituted_methyl_prefix,
    _sulfonamidomethyl_prefix,
    _ring_ethynyl_prefix,
    _dicyanoethenyl_prefix,
    _alkynyl_substituent_prefix,
    _simple_alkynyl_side_branches,
    _linear_alkynyl_paths,
    _simple_ring_substituent_prefix,
    _simple_ring_substituent_stereo_prefix,
    _ring_substituent_unsaturated_suffix,
    _charged_ring_nitrogen_locant,
    _fused_ring_substituent_prefix,
    _fused_ring_substituent_prefix_from_templates,
    _fused_substituent_candidate_key,
    _hydro_fused_ring_substituent_prefix_from_templates,
    _fused_substituent_prefix_text,
    _topology_query,
    _template_is_fully_aromatic,
    _hydro_fused_parent_name,
    _has_unsaturated_core_bond,
    _fused_substituent_suffix,
    _fragment_named_ring_substituent_prefix,
)

from .branch.hetero_atoms import (
    _oxygen_prefix,
    _ylidene_oxidaniumyl_prefix,
    _nitrogen_prefix,
    _nitrogen_ligand_prefix,
    _amino_prefix_from_ligands,
    _azanidyl_prefix,
    _functional_carbon_substituent_name,
    _imino_prefix,
    _isocyanato_prefix,
    _diazenyl_prefix,
    _azoxy_prefix,
    _hydrazone_prefix,
    _imino_amino_prefix,
    _amidino_amino_prefix,
    _imine_carbon_ylidene,
)

from .branch.functional_groups import (
    _sulfur_prefix,
    _halosulfur_prefix,
    _sulfur_oxo_substituent_suffix,
    _sulfonimidoyl_prefix,
    _imino_n_substituent_name,
    _carbamoyl_substituent_name,
    substituent_from_root,
    _name_subtree_path,
    substituent_locants,
    rooted_paths,
    collect_subtree,
    _is_terminal_carbonyl_oxygen,
    is_carbonyl_carbon,
    _is_terminal_ketene_alpha_carbon,
    _is_carboxylate_carbon,
    _acyl_halide_prefix,
    _carbonyl_substituent_prefix,
    _hydroxycarbamoyl_prefix,
    _alkoxycarbonyl_prefix,
    _is_isocyano_carbon,
    _is_nitrile_carbon,
    _is_nitrile_nitrogen,
    _is_isocyano_nitrogen,
    _is_sulfonate_sulfur,
    _is_carbonyl_oxygen_idx,
    _is_nitro_nitrogen,
    _is_azido_attachment,
    _is_diazo_attachment,
    _is_diazo_nitrogen,
    _is_diazonio_attachment,
    _is_nitroso_attachment,
)
