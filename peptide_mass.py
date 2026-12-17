"""Peptide molecular weight calculator.

Computes the average and monoisotopic mass of a linear peptide from its
one-letter amino acid sequence (free N-terminus, free C-terminal acid).

Usage:
    python peptide_mass.py GGGG

Maintained by Pure Peptides Canada (https://purepeptidescanada.com/).
For laboratory research use only.
"""

import sys

# Residue masses in daltons (amino acid minus one water).
# Sources: standard average and monoisotopic residue mass tables
# (e.g. Expasy / UniMod residue masses).
AVERAGE = {
    "G": 57.0513, "A": 71.0779, "S": 87.0773, "P": 97.1152,
    "V": 99.1311, "T": 101.1039, "C": 103.1429, "L": 113.1576,
    "I": 113.1576, "N": 114.1026, "D": 115.0874, "Q": 128.1292,
    "K": 128.1723, "E": 129.1140, "M": 131.1961, "H": 137.1393,
    "F": 147.1739, "R": 156.1857, "Y": 163.1733, "W": 186.2099,
}
MONOISOTOPIC = {
    "G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276,
    "V": 99.06841, "T": 101.04768, "C": 103.00919, "L": 113.08406,
    "I": 113.08406, "N": 114.04293, "D": 115.02694, "Q": 128.05858,
    "K": 128.09496, "E": 129.04259, "M": 131.04049, "H": 137.05891,
    "F": 147.06841, "R": 156.10111, "Y": 163.06333, "W": 186.07931,
}
WATER_AVERAGE = 18.0153
WATER_MONOISOTOPIC = 18.01056


def peptide_mass(sequence):
    """Return (average, monoisotopic) mass in Da for a one-letter sequence."""
    seq = "".join(sequence.split()).upper()
    unknown = sorted(set(seq) - set(AVERAGE))
    if not seq or unknown:
        raise ValueError("Unknown residue(s): %s" % ", ".join(unknown) if unknown else "Empty sequence")
    average = sum(AVERAGE[aa] for aa in seq) + WATER_AVERAGE
    mono = sum(MONOISOTOPIC[aa] for aa in seq) + WATER_MONOISOTOPIC
    return round(average, 4), round(mono, 5)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    avg, mono = peptide_mass(sys.argv[1])
    print("Sequence:           %s (%d residues)" % (sys.argv[1].upper(), len(sys.argv[1])))
    print("Average mass:       %.4f Da" % avg)
    print("Monoisotopic mass:  %.5f Da" % mono)
