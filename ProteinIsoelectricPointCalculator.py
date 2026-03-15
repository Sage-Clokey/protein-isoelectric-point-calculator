class ProteinIsoelectricPointCalculator:
    def __init__(self):
        # Dictionary of pKa values for the amino acids
        self.pKa_values = {
            'D': 3.90, 'E': 4.07, 'C': 8.18, 'Y': 10.46,
            'H': 6.00, 'K': 10.54, 'R': 12.48
        }

    def calculate_charge(self, sequence):
        # Initialize total charge
        total_charge = 0

        # Count the occurrence of each amino acid
        aa_counts = {aa: sequence.count(aa) for aa in self.pKa_values.keys()}

        # Calculate charge contributed by acidic residues
        total_charge += sum(aa_counts[aa] * (-10 ** self.pKa_values[aa] / (10 ** self.pKa_values[aa] + 10 ** 3.90)) for aa in ['D', 'E'])

        # Calculate charge contributed by basic residues
        total_charge += sum(aa_counts[aa] * (10 ** 10.54 / (10 ** self.pKa_values[aa] + 10 ** 10.54)) for aa in ['K', 'R'])

        # Calculate charge contributed by cysteine residues (taking into account thiol/disulfide equilibrium)
        total_charge += aa_counts['C'] * (10 ** 10.54 / (10 ** self.pKa_values['C'] + 10 ** 8.18)) / 2

        # Calculate charge contributed by the terminal amino and carboxyl groups
        total_charge += (10 ** 10.54 / (10 ** 3.1 + 10 ** 10.54)) - (10 ** 3.9 / (10 ** self.pKa_values['C'] + 10 ** 3.9))

        return total_charge

    def calculate_pI(self, sequence):
        total_charge = self.calculate_charge(sequence)
        # Calculate pI
        pI = total_charge / len(sequence)

        return pI

# Example usage:
protein_calculator = ProteinIsoelectricPointCalculator()
protein_sequence = "DEYHKRCY"
charge = protein_calculator.calculate_charge(protein_sequence)
print("Net charge of the protein:", charge)

pI = protein_calculator.calculate_pI(protein_sequence)
print("Isoelectric point (pI) of the protein:", pI)
