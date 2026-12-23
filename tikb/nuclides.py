"""Find the radionuclide in a tracer name and write the name as [nuclide]ligand.

Sources spell the same tracer in many ways: 18F-FDG, [(18)F]FDG, F-18 FDG, fluorine-18 FDG.
"""

import re

import pandas as pd

# Nuclide -> element name, as in "fluorine-18". Nuclides not listed here are not recognized.
NUCLIDES = {
    "3H": "tritium", "11C": "carbon", "14C": "carbon", "13N": "nitrogen", "15O": "oxygen",
    "18F": "fluorine", "32P": "phosphorus",
    "43Sc": "scandium", "44Sc": "scandium", "47Sc": "scandium",
    "45Ti": "titanium", "51Cr": "chromium", "52Mn": "manganese",
    "55Co": "cobalt", "57Co": "cobalt", "58Co": "cobalt",
    "60Cu": "copper", "61Cu": "copper", "62Cu": "copper", "64Cu": "copper", "67Cu": "copper",
    "66Ga": "gallium", "67Ga": "gallium", "68Ga": "gallium",
    "72As": "arsenic", "74As": "arsenic", "77As": "arsenic",
    "75Br": "bromine", "76Br": "bromine", "77Br": "bromine",
    "81mKr": "krypton", "82Rb": "rubidium",
    "86Y": "yttrium", "90Y": "yttrium", "89Sr": "strontium", "89Zr": "zirconium",
    "94mTc": "technetium", "99mTc": "technetium", "103Pd": "palladium",
    "110mIn": "indium", "111In": "indium", "117mSn": "tin",
    "123I": "iodine", "124I": "iodine", "125I": "iodine", "131I": "iodine",
    "133Xe": "xenon", "134Ce": "cerium", "140La": "lanthanum",
    "149Tb": "terbium", "152Tb": "terbium", "155Tb": "terbium", "161Tb": "terbium",
    "153Sm": "samarium", "166Ho": "holmium", "169Er": "erbium", "177Lu": "lutetium",
    "186Re": "rhenium", "188Re": "rhenium", "192Ir": "iridium", "198Au": "gold",
    "201Tl": "thallium", "203Pb": "lead", "212Pb": "lead", "211At": "astatine",
    "213Bi": "bismuth", "223Ra": "radium", "224Ra": "radium",
    "225Ac": "actinium", "227Th": "thorium",
}  # fmt: skip

# Imaging modality of a nuclide. Nuclides used for therapy that can also be imaged by SPECT
# (e.g. 177Lu, 131I) are included, as in RadiopharmaBank. Not listed: nuclides that are only
# used in the lab (3H, 14C, 32P) or for therapy (90Y, 225Ac, 211At).
PET = {
    "11C", "13N", "15O", "18F", "43Sc", "44Sc", "45Ti", "52Mn", "55Co", "60Cu", "61Cu", "62Cu",
    "64Cu", "66Ga", "68Ga", "72As", "74As", "75Br", "76Br", "82Rb", "86Y", "89Zr", "94mTc",
    "110mIn", "124I", "134Ce", "152Tb",
}  # fmt: skip
SPECT = {
    "47Sc", "67Cu", "67Ga", "77Br", "81mKr", "99mTc", "111In", "123I", "125I", "131I", "133Xe",
    "153Sm", "155Tb", "161Tb", "166Ho", "177Lu", "186Re", "188Re", "201Tl", "203Pb",
}  # fmt: skip

SUPERSCRIPTS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")
BRACKETS = {"[": "]", "(": ")", "{": "}"}
LABELED = re.compile(r"(?:radio-?)?label+ed\b[\s-]*", re.IGNORECASE)  # 18F-labeled FDG = 18F-FDG
# A mass number in its own brackets: (18)F, [18]F, (99)mTc, (13)-C
BRACKETED_MASS = re.compile(r"[(\[](\d+)(m?)[)\]]\s*(m?)-?([A-Z][a-z]?)(?![a-z])")


def build_pattern(nuclide: str, element: str) -> re.Pattern:
    """Regex for the different spellings of one nuclide."""
    number, symbol = re.fullmatch(r"(\d+m?)([A-Z][a-z]?)", nuclide).groups()
    symbol = symbol.replace("l", "[lI]")  # common typo: 201TI instead of 201Tl
    # Two-letter symbols in any case (TC-99m). One letter stays case-sensitive,
    # otherwise "c-11" or "n-13" inside a chemical name would match.
    any_case = f"(?i:{symbol})" if len(symbol) > 1 else symbol
    return re.compile(
        rf"(?<!\d){number}[\s-]?(?i:{element})"  # 111Indium; before 111In, which would leave "dium"
        rf"|(?<!\d){number}{symbol}"  # 18F, 99mTc
        rf"|(?<![A-Za-z]){any_case}-?{number}(?!\d)"  # F-18, Tc-99m
        rf"|(?<![A-Za-z])(?i:{element})[\s-]?{number}(?!\d)"  # fluorine-18
        rf"|(?<![\d.]){number}-{symbol}(?![A-Za-z])"  # 18-F, 99m-Tc
    )


PATTERNS = {nuclide: build_pattern(nuclide, name) for nuclide, name in NUCLIDES.items()}


def unbracket_mass(match: re.Match) -> str:
    """(18)F -> 18F, but keep positions in the ligand such as Tyr(4)-BN."""
    mass, m_before, m_after, symbol = match.groups()
    nuclide = mass + m_before + m_after + symbol
    # (99)Tc(m): the "m" comes after the symbol, clean_text moves it later
    known = nuclide in NUCLIDES or f"{mass}m{symbol}" in NUCLIDES
    return nuclide if known else match.group()


def clean_text(text: str) -> str:
    """Write the nuclide in one way: [(18)F], <sup>18</sup>F, [^18F] -> 18F with its outer brackets."""
    text = text.replace("\xa0", " ").replace("^", "").translate(SUPERSCRIPTS)
    text = re.sub(r"[‐‑‒–—−]", "-", text)
    text = re.sub(r"</?sup>", "", text, flags=re.IGNORECASE)
    text = BRACKETED_MASS.sub(unbracket_mass, text)
    # [11 C] -> [11C]
    text = re.sub(r"\[(\d+m?)\s+([A-Z][a-z]?)\]", r"[\1\2]", text)
    # 99Tc(m), 99Tc[m], 99Tcm -> 99mTc
    text = re.sub(r"(\d+)([A-Z][a-z]?)(?:[(\[]m[)\]]|m(?![A-Za-z]))", r"\1m\2", text)
    return text.strip()


def find_nuclide(name: object) -> str | None:
    """ "99mTc-sestamibi" -> "99mTc". The first nuclide in the name wins."""
    if pd.isna(name):
        return None
    text = clean_text(str(name))
    hits = [(m.start(), n) for n, p in PATTERNS.items() if (m := p.search(text))]
    return min(hits)[1] if hits else None


def get_modality(nuclide: str) -> str | None:
    if nuclide in PET:
        return "PET"
    if nuclide in SPECT:
        return "SPECT"
    return None


def has_ligand(name: str, nuclide: str) -> bool:
    """False if a name is only the nuclide or a compound number of a paper: 111In, [18F]3, [11C]5a."""
    rest = LABELED.sub("", PATTERNS[nuclide].sub("", clean_text(name)))
    return not re.fullmatch(r"[\W\d]*[a-z]?\W*", rest)


def drop_closing(ligand: str, opened: str) -> str:
    """Remove the closing brackets whose opening ones (opened) were cut off with the nuclide.

    "DOTA]MG11" with "[" -> "DOTA-MG11"
    """
    closing = [BRACKETS[bracket] for bracket in opened]  # the last one opened closes first
    depth = 0
    kept = ""
    for i, char in enumerate(ligand):
        if char in BRACKETS:
            depth += 1
        elif char in BRACKETS.values() and depth:
            depth -= 1
        elif closing and char == closing[-1]:
            closing.pop()
            if ligand[i + 1 : i + 2].isalpha():  # keep the two parts apart
                kept += "-"
            continue
        kept += char
    return kept


def normalize_name(name: str, nuclide: str) -> str:
    """ "18F-FDG" -> "[18F]FDG".

    Names that do not start with the nuclide stay as they are, e.g. 2-[18F]F-A85380:
    there the position of the label is part of the name.
    """
    text = clean_text(name)
    start = re.match(r"[\s(\[{]*", text).end()
    match = PATTERNS[nuclide].match(text, start) if nuclide in PATTERNS else None
    if not match:
        return name.strip()
    opened = text[:start].replace(" ", "")
    ligand = text[match.end() :]
    while ligand[:1] and ligand[0] in " -)]}":  # what is left right after the nuclide
        if opened and ligand[0] == BRACKETS[opened[-1]]:
            opened = opened[:-1]
        ligand = ligand[1:]
    ligand = drop_closing(ligand, opened).strip()
    if label := LABELED.match(ligand):
        ligand = ligand[label.end() :]
    return f"[{nuclide}]{ligand}" if ligand else name.strip()
