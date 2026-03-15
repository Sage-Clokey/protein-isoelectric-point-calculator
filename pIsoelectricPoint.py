class aaparam:
    aa2chargePos = {'K': 10.5, 'R': 12.4, 'H': 6}
    aa2chargeNeg = {'D': 3.86, 'E': 4.25, 'C': 8.33, 'Y': 10}

    def __init__(self, protein):
        self.protein = protein
        self.aaComposition = self.calculateAaComposition()

    def calculateAaComposition(self):
        # Calculate the amino acid composition and store it in the composition dictionary
        composition = {aa: 0 for aa in self.protein}

        for aa in self.protein:
            if aa.upper() in composition:
                composition[aa.upper()] += 1

        return composition

    def charge(self, pH):
        # Initialize total charge
        total_charge = 0

        # Count the occurrence of each amino acid
        aa_counts = self.aaComposition

        # Calculate positive charges
        total_charge += sum(aa_counts.get(aa, 0) * (self.aa2chargePos.get(aa, 0) / (1 + 10 ** (self.aa2chargePos.get(aa, 0) - pH))) for aa in self.aa2chargePos.keys())

        # Calculate negative charges (Note: Reverse calculation for negative amino acids)
        total_charge -= sum(aa_counts.get(aa, 0) * (self.aa2chargeNeg.get(aa, 0) / (1 + 10 ** (pH - self.aa2chargeNeg.get(aa, 0)))) for aa in self.aa2chargeNeg.keys())

        return total_charge

    def pI(self):
        # Binary search to find pH at which net charge is closest to zero
        def find_pH():
            lower_pH, upper_pH = 0.0, 14.0
            precision = 0.01

            while upper_pH - lower_pH > precision:
                mid_pH = (lower_pH + upper_pH) / 2
                charge_at_mid_pH = self.charge(mid_pH)

                if charge_at_mid_pH < 0:
                    lower_pH = mid_pH
                else:
                    upper_pH = mid_pH

            return (lower_pH + upper_pH) / 2

        return find_pH()

# Example usage:
protein_sequence = "DEYHKRCY"
param_calculator = aaparam(protein_sequence)
pI = param_calculator.pI()
print("Isoelectric point (pI) of the protein:", pI)