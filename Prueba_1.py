'''
from Bio.Seq import Seq

my_seq = Seq("AGGGCACTGGTA")

print(my_seq)
print(my_seq.complement())
print(my_seq.reverse_complement())

print(len(my_seq))
print(my_seq.count(""))

GC = 100 * (my_seq.count("G") + my_seq.count("C"))/len(my_seq)
print(GC)
AT = 100 - GC
print(AT)
'''
'''
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
my_seq = Seq("GATCGATGGGCCTATATAGGATCGAAAATCGC")
print(100*gc_fraction(my_seq))
print(my_seq[4:12])
print(my_seq[::-1])
'''
from Bio.Seq import Seq
coding_dna = Seq("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")
m_rna = coding_dna.transcribe()
print(m_rna)
print(coding_dna.translate())
print(m_rna.translate(table="Vertebrate Mitochondrial"))
print(m_rna.translate(to_stop=True))