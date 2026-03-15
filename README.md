# Protein Isoelectric Point Calculator

A Python tool that calculates the isoelectric point (pI) and net charge of proteins from amino acid sequences.

## What It Does

The isoelectric point (pI) is the pH at which a protein carries no net electrical charge — critical for protein purification, gel electrophoresis, and understanding protein behavior in solution.

The calculator:
- Computes net charge from ionizable residues (D, E, C, Y, H, K, R)
- Uses experimentally determined pKa values for each residue type
- Accounts for N- and C-terminal charges
- Calculates pI by finding the pH where net charge = 0

## Usage

```bash
python pIsoelectricPoint.py
```

Or import the class directly:

```python
from ProteinIsoelectricPointCalculator import ProteinIsoelectricPointCalculator

calc = ProteinIsoelectricPointCalculator()
charge = calc.calculate_charge("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL")
print(f"Charge: {charge:.2f}")
```

## pKa Values Used

| Residue | pKa |
|---------|-----|
| Asp (D) | 3.90 |
| Glu (E) | 4.07 |
| Cys (C) | 8.18 |
| Tyr (Y) | 10.46 |
| His (H) | 6.00 |
| Lys (K) | 10.54 |
| Arg (R) | 12.48 |

## Files

- `ProteinIsoelectricPointCalculator.py` — Core calculator class
- `pIsoelectricPoint.py` — Extended pI computation with binary search
- `sequenceAnalysis.py` — `ProteinParam` class with MW and extinction coefficient calculations
