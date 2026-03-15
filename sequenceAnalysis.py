class NucParams:
    rnaCodonTable = {
    # RNA codon table
    # U
    'UUU': 'F', 'UCU': 'S', 'UAU': 'Y', 'UGU': 'C',  # UxU
    'UUC': 'F', 'UCC': 'S', 'UAC': 'Y', 'UGC': 'C',  # UxC
    'UUA': 'L', 'UCA': 'S', 'UAA': '-', 'UGA': '-',  # UxA
    'UUG': 'L', 'UCG': 'S', 'UAG': '-', 'UGG': 'W',  # UxG
    # C
    'CUU': 'L', 'CCU': 'P', 'CAU': 'H', 'CGU': 'R',  # CxU
    'CUC': 'L', 'CCC': 'P', 'CAC': 'H', 'CGC': 'R',  # CxC
    'CUA': 'L', 'CCA': 'P', 'CAA': 'Q', 'CGA': 'R',  # CxA
    'CUG': 'L', 'CCG': 'P', 'CAG': 'Q', 'CGG': 'R',  # CxG
    # A
    'AUU': 'I', 'ACU': 'T', 'AAU': 'N', 'AGU': 'S',  # AxU
    'AUC': 'I', 'ACC': 'T', 'AAC': 'N', 'AGC': 'S',  # AxC
    'AUA': 'I', 'ACA': 'T', 'AAA': 'K', 'AGA': 'R',  # AxA
    'AUG': 'M', 'ACG': 'T', 'AAG': 'K', 'AGG': 'R',  # AxG
    # G
    'GUU': 'V', 'GCU': 'A', 'GAU': 'D', 'GGU': 'G',  # GxU
    'GUC': 'V', 'GCC': 'A', 'GAC': 'D', 'GGC': 'G',  # GxC
    'GUA': 'V', 'GCA': 'A', 'GAA': 'E', 'GGA': 'G',  # GxA
    'GUG': 'V', 'GCG': 'A', 'GAG': 'E', 'GGG': 'G'  # GxG
    }
    dnaCodonTable = {key.replace('U','T'):value for key, value in rnaCodonTable.items()}

    def translate_DNA_to_protein(self, dna_sequence):
        # Translate DNA sequence to RNA sequence
        rna_sequence = str(dna_sequence).replace('T', 'U')

        # Translate RNA sequence to protein sequence using the RNA codon table
        protein_sequence = ''
        for i in range(0, len(rna_sequence), 3):
            codon = rna_sequence[i:i+3]
            if codon in NucParams.rnaCodonTable:
                amino_acid = NucParams.rnaCodonTable[codon]
                if amino_acid != '_':
                    protein_sequence += amino_acid
                else:
                    break
        return protein_sequence


    def countGC(self):
        total_gc = self.nucComp['G'] + self.nucComp['C']
        total_nucleotides = sum(self.nucComp.values())
        if total_nucleotides == 0:
            return 0
        else:
            return (total_gc / total_nucleotides) * 100
        

    def __init__(self, inString=''):
        # Initialize instance variables
        self.nucComp = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'N': 0, 'U': 0}
        self.codonComp = {codon: 0 for codon in self.rnaCodonTable.keys()}
        self.aaComp = {aa: 0 for aa in set(self.rnaCodonTable.values())}
        # Add the initial sequence, if provided
        self.addSequence(inString)
        
    def addSequence(self, inSeq):
        # Convert the input sequence to uppercase to handle both upper and lower case letters
        inSeq = inSeq.upper()

        # Convert DNA sequence to RNA sequence
        rnaSeq = inSeq.replace('T', 'U')

        # Iterate through the sequence in triplets (codons)
        for i in range(0, len(inSeq), 3):
            codon = inSeq[i:i+3]

            # Check if the codon is valid
            if codon in self.rnaCodonTable:
                self.codonComp[codon] += 1

                # Translate the codon to amino acid using the RNA codon table
                aa = self.rnaCodonTable.get(codon, '-')
                # Update amino acid composition counts
                self.aaComp[aa] += 1

        # Update nucleotide composition counts
        for base in inSeq:
            if base in 'ACGTNU':
                self.nucComp[base] += 1

    def aaComposition(self):
        # Create an empty dictionary to store amino acid composition counts
        aaComposition = {aa: 0 for aa in set(self.rnaCodonTable.values())}

        # Iterate through the codon composition dictionary
        for codon, count in self.codonComp.items():
            # Translate the codon to amino acid using the RNA codon table
            aa = self.rnaCodonTable.get(codon, '-')
            # Update the amino acid composition counts
            aaComposition[aa] += count

        return aaComposition

    def nucComposition(self):
        # Create an empty dictionary to store nucleotide composition counts
        valid_bases = {'A', 'C', 'G', 'T', 'N', 'U'}
        nucComposition = {base: 0 for base in valid_bases}

        # Iterate through the sequence composition dictionary
        for base, count in self.nucComp.items():
            # Update the nucleotide composition counts for valid bases
            if base in valid_bases:
                nucComposition[base] += count

        return nucComposition

    def codonComposition(self):
        # Create an empty dictionary to store codon composition counts
        valid_codons = set(self.rnaCodonTable.keys())
        codonComposition = {codon: 0 for codon in valid_codons}

        # Iterate through the codon composition dictionary
        for codon, count in self.codonComp.items():
            # Update the codon composition counts for valid codons
            if codon in valid_codons:
                codonComposition[codon] += count

        return codonComposition

    def nucCount(self):
        # Sum up the counts of valid nucleotides from the nucComp dictionary
        valid_bases = {'A', 'C', 'G', 'T', 'N', 'U'}
        total_count = sum(count for base, count in self.nucComp.items() if base in valid_bases)
        return total_count
    

#!/usr/bin/env python3 
# Name: Sage Clokey
# Group Members: Clare Reyes, Emmet Beneryeh, Mona pillai, Liam Kell, Sage Clokey

'''
This class calculates the data for any given protein and returns that data
'''

from decimal import Decimal, getcontext
class ProteinParam :
# These tables are for calculating:
#     molecular weight (aa2mw), along with the mol. weight of H2O (mwH2O)
#     absorbance at 280 nm (aa2abs280)
#     pKa of positively charged Amino Acids (aa2chargePos)
#     pKa of negatively charged Amino acids (aa2chargeNeg)
#     and the constants aaNterm and aaCterm for pKa of the respective termini
#  Feel free to move these to appropriate methods as you like

# As written, these are accessed as class attributes, for example:
# ProteinParam.aa2mw['A'] or ProteinParam.mwH2O
  
    aa2mw = {
        'A': 89.093,  'G': 75.067,  'M': 149.211, 'S': 105.093, 'C': 121.158,
        'H': 155.155, 'N': 132.118, 'T': 119.119, 'D': 133.103, 'I': 131.173,
        'P': 115.131, 'V': 117.146, 'E': 147.129, 'K': 146.188, 'Q': 146.145,
        'W': 204.225,  'F': 165.189, 'L': 131.173, 'R': 174.201, 'Y': 181.189
        }

    mwH2O = 18.015
    aa2abs280= {'Y':1490, 'W': 5500, 'C': 125}

    aa2chargePos = {'K': 10.5, 'R':12.4, 'H':6}
    aa2chargeNeg = {'D': 3.86, 'E': 4.25, 'C': 8.33, 'Y': 10}
    aaNterm = 9.69
    aaCterm = 2.34

    def __init__(self, protein):
        # Save the protein sequence as an attribute
        self.protein = protein

        # Initialize an empty dictionary to store amino acid composition
        self.aaComposition = self.calculateAaComposition()



        
        
  

    def aaCount(self):
        # Return the count of valid amino acid characters in the protein sequence
        count = 0
        for aa in self.protein:
            if aa.upper() in self.aa2mw:
                count += 1
        return count

    def pI(self, precision=2):
    # Binary search to find pH at which net charge is closest to zero
        def find_pH():
            lower_pH, upper_pH = 0.0, 14
            last_charge = self.charge(lower_pH)
            
            while upper_pH - lower_pH > 10**-precision:
                mid_pH = (lower_pH + upper_pH) / 2
                #print(mid_pH)
                charge_at_mid_pH = self.charge(mid_pH)
                
                if charge_at_mid_pH * last_charge < 0:
                    upper_pH = mid_pH
                else:
                    lower_pH = mid_pH
                    last_charge = charge_at_mid_pH
                
           
            #print("{:.{}f}".format((lower_pH + upper_pH) / 2, precision))
            return "{:.{}f}".format((lower_pH + upper_pH) / 2, precision)

        return find_pH()


    def calculateAaComposition(self):
        # Calculate the amino acid composition and store it in the aaComposition dictionary
        composition = {
        'A': 0.00,  'G': 0.00,  'M': 0.00, 'S': 0.00, 'C': 0.00,
        'H': 0.00, 'N': 0.00, 'T': 0.00, 'D': 0.00, 'I': 0.00,
        'P': 0.00, 'V': 0.00, 'E': 0.00, 'K': 0.00, 'Q': 0.00,
        'W': 0.00,  'F': 0.00, 'L': 0.00, 'R': 0.00, 'Y': 0.00
        }
        for aa in self.protein:
            if aa.upper() in self.aa2mw:
                composition[aa.upper()] = composition.get(aa.upper(), 0) + 1
        return composition

    def aaComposition(self):
        # Return a dictionary of amino acid composition
        percent_dict = {}

        total_aa = self.aaCount()  # Total number of amino acids in the sequence

        for aa, count in self.calculateAaComposition().items():
            percent_dict[aa] = (count / total_aa) * 100

        return percent_dict
    from decimal import Decimal, getcontext


    '''
    def charge(self, pH):
        # Set the precision for Decimal calculations
        getcontext().prec = 28  # Adjust precision as needed
        
        # Initialize Decimal values for positive and negative net charge
        pos_net_charge = Decimal(0)
        neg_net_charge = Decimal(0)

        # Calculate the contribution from charged amino acids
        for aa, count in self.calculateAaComposition().items():
            if aa in ProteinParam.aa2chargePos:
                pos_net_charge += Decimal(count) * (10 ** Decimal(ProteinParam.aa2chargePos[aa])) / (10 ** (Decimal(ProteinParam.aa2chargePos[aa]) - Decimal(10) ** pH))
            elif aa in ProteinParam.aa2chargeNeg:
                neg_net_charge += Decimal(count) * (Decimal(10) ** pH) / (10 ** (Decimal(ProteinParam.aa2chargeNeg[aa]) + Decimal(10) ** pH))

        # Add the contribution from N-terminus and subtract the contribution from C-terminus
        pos_net_charge += (Decimal(10) ** Decimal(ProteinParam.aaNterm)) / (10 ** (Decimal(ProteinParam.aaNterm) - Decimal(10) ** pH))
        neg_net_charge += (Decimal(10) ** (Decimal(10) ** pH)) / (10 ** (Decimal(10) ** pH + Decimal(10) ** ProteinParam.aaCterm))

        return pos_net_charge - neg_net_charge
    '''
    def charge(self, pH):
        # Calculate and return the net charge on the protein at a specific pH
        pos_net_charge = 0
        neg_net_charge = 0

        # Calculate the contribution from charged amino acids
        for aa , count in self.calculateAaComposition().items():
            if aa in ProteinParam.aa2chargePos:
                pos_net_charge += count * (10 ** (ProteinParam.aa2chargePos[aa]) / (10 ** ProteinParam.aa2chargePos[aa] + 10**pH))
            elif aa in ProteinParam.aa2chargeNeg:
                neg_net_charge += count * ((10**pH)/(10 ** (ProteinParam.aa2chargeNeg[aa]) + 10**pH))

        # Add the contribution from N-terminus and subtract the contribution from C-terminus
        pos_net_charge += (10 ** ProteinParam.aaNterm)/(10 ** ProteinParam.aaNterm + 10**pH)
        neg_net_charge += (10 ** pH) /(10**ProteinParam.aaCterm + 10**pH)

        return pos_net_charge - neg_net_charge
    
    def molarExtinction(self):
        # Calculate and return the molar extinction coefficient at 280nm
        extinction_coefficient = 0

        # Add the contribution from tyrosine, tryptophan, and cysteine
        for aa, count in self.aaComposition.items():
            if aa == 'Y':
                extinction_coefficient += count * self.aa2abs280['Y']
            elif aa == 'W':
                extinction_coefficient += count * self.aa2abs280['W']
            elif aa == 'C':
                extinction_coefficient += count * self.aa2abs280['C']

        return extinction_coefficient

    def massExtinction (self):
        myMW =  self.molecularWeight()
        return self.molarExtinction() / myMW if myMW else 0.0

    def molecularWeight(self):
        # Calculate and return the molecular weight of the protein sequence
        mw = self.mwH2O  # Start with the weight of water

        # Add the weights of individual amino acids based on the composition
        for aa, count in self.aaComposition.items():
            mw += count * (self.aa2mw[aa] - self.mwH2O)

        return mw
  
    def outputProteinData(self, protein_sequence):
        myParamMaker = ProteinParam(protein_sequence)
        myAAnumber = self.aaCount()
        print("Number of Amino Acids: {aaNum}".format(aaNum=myAAnumber))
        print("Molecular Weight: {:.1f}".format(self.molecularWeight()))
        print("molar Extinction coefficient: {:.2f}".format(self.molarExtinction()))
        print("mass Extinction coefficient: {:.2f}".format(self.massExtinction()))
        print("Theoretical pI: {:.2f}".format(self.pI()))
        print("Amino acid composition:")

        if myAAnumber == 0:
            myAAnumber = 1  # handles the case where no AA are present

        for aa, n in sorted(myParamMaker.aaComposition.items(),
                            key=lambda item: item[0]):
            print("\t{} = {:.2%}".format(aa, n / myAAnumber))


# Please do not modify any of the following.  This will produce a standard output that can be parsed
    
import sys
'''
compliles the data and prints it all out in a viewable way

input: Number of Amino Acids: 
Molecular Weight: 
molar Extinction coefficient: 
mass Extinction coefficient:
Theoretical pI: 
amino acid composition:


'''
'''
def main():
    inString = input('protein sequence?')
    while inString :
        myParamMaker = ProteinParam(inString)
        myAAnumber = myParamMaker.aaCount()
        print ("Number of Amino Acids: {aaNum}".format(aaNum = myAAnumber))
        print ("Molecular Weight: {:.1f}".format(myParamMaker.molecularWeight()))
        print ("molar Extinction coefficient: {:.2f}".format(myParamMaker.molarExtinction()))
        print ("mass Extinction coefficient: {:.2f}".format(myParamMaker.massExtinction()))
        print ("Theoretical pI: {:.2f}".format(myParamMaker.pI()))
        print ("Amino acid composition:")
        
        if myAAnumber == 0 : 
            myAAnumber = 1  # handles the case where no AA are present 
        
        for aa,n in sorted(myParamMaker.aaComposition.items(), 
                           key= lambda item:item[0]):
            print ("\t{} = {:.2%}".format(aa, n/myAAnumber))
    
        inString = input('protein sequence?')



'''

import sys
class FastAreader :
    ''' 
    Define objects to read FastA files.
    
    instantiation: 
    thisReader = FastAreader ('testTiny.fa')
    usage:
    for head, seq in thisReader.readFasta():
        print (head,seq)
    '''
    def __init__ (self, fname='None'):
        '''contructor: saves attribute fname '''

        self.fname = fname
            
    def doOpen (self):
        ''' Handle file opens, allowing STDIN.'''
        if self.fname is None:
            return sys.stdin
        else:
            return open(self.fname)
        
    def readFasta (self):
        ''' Read an entire FastA record and return the sequence header/sequence'''
        header = ''
        sequence = ''
        
        with self.doOpen() as fileH:
            
            header = ''
            sequence = ''
            
            # skip to first fasta header
            line = fileH.readline()
            while not line.startswith('>') :
                line = fileH.readline()
                print('reading header: ' + line[1:].rstrip())
            header = line[1:].rstrip()

            states = ['\\','|','/','|','-']
            i = 0
            smallStates =0 
            for line in fileH:
                if line.startswith ('>'):
                    yield header,sequence
                    header = line[1:].rstrip()
                    sequence = ''
                else :
                    sequence += ''.join(line.rstrip().split()).upper()
                    # print('reading line:' + ''.join(line.rstrip().split()).upper())
                    if i % 100==0:
                        print(states[smallStates], end="\r")
                        smallStates+= 1
                        if smallStates >= len(states):
                            smallStates = 0

                    i+=1
                print()
        yield header,sequence
import os
def main (fileName='None'):
    # Get the absolute path of the script's directory
    script_dir = os.path.dirname(os.path.abspath(__file__))
    # Construct the absolute path to the FA file
    #fileName = 'testGenome.fa'
    fileName = input('input file name')
    file_path = os.path.join(script_dir, fileName)

    print("\n" + fileName + " analysis\n")

    # Example usage of FastAreader for debugging
    fasta_reader = FastAreader('lab5test.fa')
    for header, sequence in fasta_reader.readFasta():
        print("Header:", header)
        print("Sequence:", sequence)
    
    #myReader = FastAreader(fileName='None') 
    myReader = FastAreader(fname=file_path)  # Change fileName to fname
    myNuc = NucParams()
    for head, seq in myReader.readFasta() :
        myNuc.addSequence(seq)
        
    # Calculate the total number of bases
    total_bases = sum(myNuc.nucComp.values())
    
    # Convert the total number of bases to megabases (Mb)
    mb_bases = total_bases / 10**6
    
    # Print the result with two digits after the decimal and label it as Mb
    print(f"sequence length = {mb_bases:.2f} Mb\n")
    # Add sequences to the nuc_params object using addSequence method
    gc_percentage = myNuc.countGC()
    print(f"GC Percentage: {gc_percentage}\n")
    
    # sort codons in alpha order, by Amino Acid
    sorted_codons = sorted(myNuc.codonComp.keys(), key=lambda codon: myNuc.rnaCodonTable[codon])
    
    # calculate relative codon usage for each codon and print
    for codon in sorted_codons:
        aa = myNuc.rnaCodonTable[codon]
        if myNuc.aaComp[aa] != 0:
            val = myNuc.codonComp[codon] / myNuc.aaComp[aa]
        else:
            val = 0  # Set val to 0 if the count of the corresponding amino acid is zero
        print ('{:s} : {:s} {:5.1f} ({:6d})'.format(codon, aa, val*100, myNuc.codonComp[codon]))
    
    # Initialize an empty string to store the amino acid sequence
    amino_acid_sequence = ""

    # Instantiate FastAreader with the file path
    myReader = FastAreader(fname=file_path)

    # Iterate over each sequence in the FASTA file
    for _, seq in myReader.readFasta():
        # Instantiate NucParams object
        myNuc = NucParams()
        # Add the sequence to the NucParams object
        myNuc.addSequence(seq)
        # Translate DNA sequence to amino acid sequence and append to the existing sequence
        amino_acid_sequence += myNuc.translate_DNA_to_protein(seq)
    
    

    print("amino acid sequence:", amino_acid_sequence)  # Print protein sequence
   
    
    # Instantiate ProteinParam with the protein sequence
    myParamMaker = ProteinParam(amino_acid_sequence)
    
    # Output protein data
    myParamMaker.outputProteinData(amino_acid_sequence)
    
if __name__ == "__main__":
    main() # make sure to change this in order to use stdin