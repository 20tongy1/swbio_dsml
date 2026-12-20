"""This module creates per-substitution features for TEM-1 (Class A SBL) fitness prediction.

Each function describes the change at a mutated position, using published amino
acid property scales listed below. Values are looked up by the single-letter
amino acid code.

Amino Acid Physical Property Scales
-----------------------------------
Hydrophobicity : Fauchere, J.-L. & Pliska, V. (1983) Eur. J. Med. Chem.
    18, 369-375. Side-chain water/1-octanol transfer, glycine = 0.
Volume : Grantham, R. (1974) Science 185, 862-864. Side-chain volume
    in cubic angstroms.
BLOSUM62 : Henikoff, S. & Henikoff, J. G. (1992) PNAS 89, 10915-10919,
    loaded from Biopython.

All changes are mutant minus wild type.
"""

from Bio.Align import substitution_matrices
from Bio.Data import IUPACData

# Fauchere-Pliska hydrophobicity parameter (pi), dimensionless.
HYDROPHOBICITY = {
    "A": 0.31, "R": -1.01, "N": -0.60, "D": -0.77, "C": 1.54,
    "Q": -0.22, "E": -0.64, "G": 0.00, "H": 0.13, "I": 1.80,
    "L": 1.70, "K": -0.99, "M": 1.23, "F": 1.79, "P": 0.72,
    "S": -0.04, "T": 0.26, "W": 2.25, "Y": 0.96, "V": 1.22,
}

# Grantham side-chain volume, cubic angstroms.
VOLUME = {
    "A": 31, "R": 124, "N": 56, "D": 54, "C": 55,
    "Q": 85, "E": 83, "G": 3, "H": 96, "I": 111,
    "L": 111, "K": 119, "M": 105, "F": 132, "P": 32.5,
    "S": 32, "T": 61, "W": 170, "Y": 136, "V": 84,
}

# Net charge at pH 7
CHARGE = {
    "A": 0, "R": +1, "N": 0, "D": -1, "C": 0,
    "Q": 0, "E": -1, "G": 0, "H": 0, "I": 0,
    "L": 0, "K": +1, "M": 0, "F": 0, "P": 0,
    "S": 0, "T": 0, "W": 0, "Y": 0, "V": 0
}

# Set of 20 standard amino acid single-letter codes
AAs = set(IUPACData.protein_letters)
# BLOSUM62 substitution matrix
BLOSUM62 = substitution_matrices.load("BLOSUM62")


def standardise_AAs(wt_aa, mut_aa):
    """Normalise both single-letter residue codes to uppercase and check they are valid.

    Args:
        wt_aa (str): Single-letter code of WT amino acid; whitespace and lower
            case are acceptable.
        mut_aa (str): Single-letter code of mutant amino acid; whitespace and
            lower case are acceptable.

    Returns:
        tuple[str, str]: The stripped, uppercase (wt_aa, mut_aa) single-letter codes.

    Raises:
        ValueError: If either code is not a standard single-letter amino acid
            code. The stop codon "*" is not considered a valid single-letter code
        TypeError: If either argument is not a string.

    Examples:
        >>> standardise_AAs(" a ", "g")
        ('A', 'G')
    """
    # raise errors for non-string values 
    if not isinstance(wt_aa, str):
        raise TypeError(f'WT amino acid code {wt_aa} must be a string.')
    if not isinstance(mut_aa, str):
        raise TypeError(f'Mutant amino acid code {mut_aa} must be a string.')
    # remove whitespace and make uppercase
    wt_aa = wt_aa.strip().upper()
    mut_aa = mut_aa.strip().upper()

    # raise errors for inputs that are not a valid single-letter amino acid code
    if wt_aa not in AAs:
        raise ValueError(
            f'Amino acid code "{wt_aa}" (WT) is not a standard single-letter code.'
        )
    if mut_aa not in AAs:
        raise ValueError(
            f'Amino acid code "{mut_aa}" (MUT) is not a standard single-letter code.'
        )
    
    return wt_aa, mut_aa


def hydrophobicity_change(wt_aa, mut_aa):
    """Change in side-chain hydrophobicity between WT and mutant. 
    Positive values indicate greater hydrophobicity/lower polarity.

    Args:
        wt_aa (str): Single-letter code of WT amino acid.
        mut_aa (str): Single-letter code of mutant amino acid.

    Returns:
        float: Mutant minus WT in pi units to 2 d.p.

    Raises:
        ValueError: If either code is not a standard single-letter amino acid code.
        TypeError: If either argument is not a string.

    Examples:
        >>> hydrophobicity_change("I", "D")
        -2.57
        >>> hydrophobicity_change("A", "A")
        0.0
    """
    wt_aa, mut_aa = standardise_AAs(wt_aa, mut_aa)

    delta_hyd = round(HYDROPHOBICITY[mut_aa] - HYDROPHOBICITY[wt_aa], 2)
    return delta_hyd


def volume_change(wt_aa, mut_aa):
    """Change in side-chain volume between WT and mutant.

    Args:
        wt_aa (str): Single-letter code of WT amino acid.
        mut_aa (str): Single-letter code of mutant amino acid.

    Returns:
        float: Mutant minus WT in cubic angstroms.

    Raises:
        ValueError: If either code is not a standard single-letter amino acid code.        
        TypeError: If either argument is not a string.
        
    Examples:
        >>> volume_change("G", "W")
        167.0
        >>> volume_change("W", "A")
        -139.0
    """
    wt_aa, mut_aa = standardise_AAs(wt_aa, mut_aa)

    # float() keeps the return type consistent: most Grantham volumes are
    # integers, so without it only proline swaps would come back as floats
    delta_V = float(round(VOLUME[mut_aa] - VOLUME[wt_aa], 1))
    return delta_V


def blosum_score(wt_aa, mut_aa):
    """How often this swap occurs in related proteins, relative to chance.

    Positive means it is swapped more often than expected.

    Args:
        wt_aa (str): Single-letter code of WT amino acid.
        mut_aa (str): Single-letter code of mutant amino acid.

    Returns:
        float: BLOSUM62 substitution score. 

    Raises:
        ValueError: If either code is not a standard single-letter amino acid code.
        TypeError: If either argument is not a string.

    Examples:
        >>> blosum_score("I", "L")
        2.0
        >>> blosum_score("F", "P")
        -4.0
    """
    wt_aa, mut_aa = standardise_AAs(wt_aa, mut_aa)

    score = float(BLOSUM62[wt_aa, mut_aa])
    return score

def charge_change(wt_aa, mut_aa):
    """The change in charge at pH 7 between WT and mutant.

    Args:
        wt_aa (str): Single-letter code of WT amino acid.
        mut_aa (str): Single-letter code of mutant amino acid.

    Returns:
        float: BLOSUM62 substitution score. 

    Raises:
        ValueError: If either code is not a standard single-letter amino acid code.
        TypeError: If either argument is not a string.

    Examples:
        >>> charge_change("A", "R")
        1
        >>> blosum_score("M", "G")
        0
    """
    wt_aa, mut_aa = standardise_AAs(wt_aa, mut_aa)

    delta_charge = int(CHARGE[mut_aa] - CHARGE[wt_aa])
    return delta_charge