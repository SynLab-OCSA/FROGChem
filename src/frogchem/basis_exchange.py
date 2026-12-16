"""Basis set from the Basis Set Exchange (https://www.basissetexchange.org) when the output does not print it.

ORCA prints the basis only with ``! PrintBasis`` and Gaussian only with ``gfinput``. Without them the
basis is rebuilt from its name (ORCA "Your calculation utilizes the basis: ...", Gaussian "Standard
basis: ...") with the ``basis_set_exchange`` package, in the layout of ``basis_coeff``:
``{element: {'1s': [[exp, coeff], ...], '2s': ..., '1p': ...}}``.

General contractions are split into one shell per coefficient column and SP shells into an s and a
p shell, in the order of the BSE entry (the order of the program's basis library). ECPs are ignored:
only the electron shells enter the orbitals. The basis is returned only if its shells match the AO
rows of the MO coefficients (``check_basis_vs_mask``), so a renamed or modified basis is never used.
"""

import logging
import re
from collections import Counter, defaultdict
from functools import lru_cache

import basis_set_exchange as bse
import numpy as np
import periodictable as pt

logger = logging.getLogger(__name__)

_LETTERS = 'spdfghi'


def _squash(name: str) -> str:
    return re.sub(r'[^0-9a-z*+()]', '', name.lower())


@lru_cache(maxsize=None)
def resolve_basis_name(name: str):
    """BSE name of a basis as printed by ORCA/Gaussian (e.g. 'def2SVP' -> 'def2-SVP'), or None."""
    # Gaussian drops the hyphen (def2SVP): accept a unique match ignoring '-', '_', spaces
    matches = [n for n in bse.get_all_basis_names() if _squash(n) == _squash(name)]
    return matches[0] if len(matches) == 1 else None


def _normalize_contraction(prims: np.ndarray, l: int) -> np.ndarray:
    """Unit-norm contraction of normalised primitives: what ORCA/Gaussian print and density_builder expects."""
    a, c = prims[:, 0], prims[:, 1]
    overlap = (2.0 * np.sqrt(np.outer(a, a)) / np.add.outer(a, a)) ** (l + 1.5)
    return np.column_stack((a, c / np.sqrt(c @ overlap @ c)))


def _fetch_one(bse_name: str, symbols):
    """basis_coeff dict of BSE basis ``bse_name`` for the element ``symbols``."""
    numbers = {s: pt.elements.symbol(s).number for s in symbols}
    data = bse.get_basis(bse_name, elements=list(numbers.values()), header=False)

    basis = {}
    for sym, z in numbers.items():
        shells = data['elements'].get(str(z), {}).get('electron_shells')
        if not shells:
            raise ValueError(f"basis '{bse_name}' has no functions for {sym}")
        contractions = []
        for shell in shells:
            exps = np.array(shell['exponents'], dtype=float)
            ams = shell['angular_momentum']
            # SP shells: one am per coefficient row; general contractions: one am, many rows
            for am, c in (zip(ams, shell['coefficients']) if len(ams) > 1
                          else ((ams[0], c) for c in shell['coefficients'])):
                c = np.array(c, dtype=float)
                keep = c != 0.0  # general contractions pad with zeros
                contractions.append((am, _normalize_contraction(np.column_stack((exps[keep], c[keep])), am)))
        # ORCA/Gaussian order shells of one am from tightest to most diffuse; BSE keeps the source
        # order (e.g. def2-TZVP Cl: d 0.339 before d 4.61/1.011)
        contractions.sort(key=lambda t: (t[0], -t[1][:, 0].max()))
        count = defaultdict(int)
        element_basis = {}
        for am, prims in contractions:
            count[am] += 1
            element_basis[f'{count[am]}{_LETTERS[am]}'] = prims
        basis[sym] = element_basis
    return basis


def fetch_basis(name: str, elements, overrides=None):
    """basis_coeff dict of basis ``name`` for ``elements`` (symbols); ValueError if unknown or not covered.

    ``overrides`` ({symbol: basis name}) gives some elements another basis (mixed basis sets).
    """
    overrides = overrides or {}
    groups = defaultdict(list)  # basis name -> its elements
    for sym in dict.fromkeys(str(e) for e in elements):
        groups[overrides.get(sym, name)].append(sym)
    basis = {}
    for basis_name, symbols in groups.items():
        bse_name = resolve_basis_name(basis_name)
        if bse_name is None:
            raise ValueError(f"basis '{basis_name}' not found in the Basis Set Exchange")
        basis.update(_fetch_one(bse_name, symbols))
    return basis


# ORCA %basis keywords that do not change the orbital basis (auxiliary sets, ECPs)
_ORCA_SKIP = {'newauxgto', 'newauxjgto', 'newauxcgto', 'newauxjkgto', 'newcabsgto', 'newecp'}


def _orca_symbol(token: str):
    """Element symbol of an ORCA atom token ('Cl', 'cl', '17', 'Cl(1)', 'H:'), or None."""
    tok = re.sub(r'\(.*?\)|:', '', token)
    try:
        el = pt.elements[int(tok)] if tok.isdigit() else pt.elements.symbol(tok.capitalize())
    except (ValueError, KeyError, IndexError):
        return None
    return el.symbol if el.number > 0 else None


def _skip_to_end(tokens, i):
    """Index after the next 'end' token from ``i``."""
    while i < len(tokens) and tokens[i].lower() != 'end':
        i += 1
    return i + 1


def _is_name(tokens, i):
    return i < len(tokens) and tokens[i].startswith('"')


def orca_basis_overrides(input_text: str, atoms):
    """Per-element basis names of an ORCA input ({symbol: name}), {} if there are none.

    Read from ``%basis`` (``NewGTO El "name" end``, ``Basis "name"``) and from the coordinate block
    (``Cl 0 0 0 NewGTO "name" end``). None, with a warning, if the basis cannot be rebuilt by name:
    explicit functions in NewGTO, a GTOName file, or one element with different bases on different atoms.
    """
    text = re.sub(r'#[^\n]*', '', input_text)
    elements = {str(a) for a in atoms}
    overrides, default = {}, None

    for block in re.finditer(r'%\s*basis\b', text, flags=re.IGNORECASE):
        tokens = re.findall(r'"[^"]*"|[^\s=]+', text[block.end():])
        i = 0
        while i < len(tokens) and tokens[i].lower() != 'end':
            key = tokens[i].lower()
            if key == 'newgto':
                sym = _orca_symbol(tokens[i + 1]) if i + 1 < len(tokens) else None
                if sym is None or not _is_name(tokens, i + 2):
                    logger.warning("explicit NewGTO functions in %basis: basis not rebuilt from the Basis Set Exchange")
                    return None
                overrides[sym] = tokens[i + 2].strip('"')
                i = _skip_to_end(tokens, i + 3)
            elif key in _ORCA_SKIP:
                i = _skip_to_end(tokens, i + 3 if _is_name(tokens, i + 2) else i + 2)
            elif key == 'basis' and _is_name(tokens, i + 1):
                default = tokens[i + 1].strip('"')
                i += 2
            elif key == 'gtoname':
                logger.warning("GTOName in %basis: basis not rebuilt from the Basis Set Exchange")
                return None
            else:
                i += 1

    per_atom = defaultdict(set)  # element -> basis names on its atoms (None: no NewGTO)
    coords = re.search(r'^\s*\*\s*(?:xyz|int|gzmt)\b[^\n]*\n(.*?)^\s*\*', text,
                       flags=re.IGNORECASE | re.MULTILINE | re.DOTALL)
    for line in coords.group(1).splitlines() if coords else []:
        tokens = re.findall(r'"[^"]*"|\S+', line)
        sym = _orca_symbol(tokens[0]) if tokens else None
        if sym is None:
            continue
        lower = [t.lower() for t in tokens]
        if 'newgto' not in lower:
            per_atom[sym].add(None)
            continue
        j = lower.index('newgto')
        if not _is_name(tokens, j + 1):
            logger.warning("explicit NewGTO functions on an atom: basis not rebuilt from the Basis Set Exchange")
            return None
        per_atom[sym].add(tokens[j + 1].strip('"'))

    for sym, names in per_atom.items():
        if names == {None}:
            continue
        if len(names) > 1:
            logger.warning(f"{sym} atoms with different basis sets: basis not rebuilt from the Basis Set Exchange")
            return None
        overrides[sym] = names.pop()

    if default is not None:
        overrides = {**{el: default for el in elements}, **overrides}
    return {k: v for k, v in overrides.items() if k in elements}


def check_basis_vs_mask(calc, basis) -> bool:
    """True if every atom has, per angular momentum, as many shells in ``basis`` as AO blocks in the MOs."""
    # imported here: frogchem.orca_parser imports this module
    from frogchem.orca_parser.orb_type import ORB_POLINOMIAL, CARTESIAN_CODES
    cart = set(CARTESIAN_CODES.values())
    size = {'s': 1, 'p': 3, 'd': 5, 'f': 7}
    shells = Counter()
    for a, code in zip(calc.mask_atoms, calc.mask_orbital_type):
        letter = ORB_POLINOMIAL[int(code)][0][0]
        n = {'d': 6, 'f': 10}[letter] if int(code) in cart else size[letter]
        shells[int(a), letter] += 1 / n
    for a in {a for a, _ in shells}:
        el = str(calc.atoms[a])
        have = Counter(k.lstrip('0123456789') for k in basis.get(el, {}))
        if {l: round(n) for (b, l), n in shells.items() if b == a} != dict(have):
            return False
    return True


def basis_from_bse(calc, name: str, overrides=None):
    """Basis of ``calc`` from the BSE, checked against its MO rows; None (with a warning) if unusable.

    ``overrides`` ({symbol: basis name}) are the per-element basis sets of a mixed basis.
    """
    try:
        basis = fetch_basis(name, calc.atoms, overrides)
    except Exception as e:  # unknown name/element must not break parsing
        logger.warning(f"{calc.fname}: basis not printed and not available from the Basis Set Exchange: {e}")
        return None
    if overrides:
        name = f"{name}, " + ', '.join(f'{k}: {v}' for k, v in overrides.items())
    if not check_basis_vs_mask(calc, basis):
        logger.warning(f"{calc.fname}: basis '{name}' from the Basis Set Exchange does not match the "
                       "MO coefficients (modified basis?): print it with ! PrintBasis (ORCA) or gfinput (Gaussian)")
        return None
    logger.info(f"{calc.fname}: basis '{name}' not printed, taken from the Basis Set Exchange")
    return basis
