
from Bio import SeqIO

input_file = "GCA_000001405.29_GRCh38.p14_genomic.fna"
output_file = "chromosomes.fasta"

main_chromosomes = {
    "CM000663.2": "1",
    "CM000664.2": "2",
    "CM000665.2": "3",
    "CM000666.2": "4",
    "CM000667.2": "5",
    "CM000668.2": "6",
    "CM000669.2": "7",
    "CM000670.2": "8",
    "CM000671.2": "9",
    "CM000672.2": "10",
    "CM000673.2": "11",
    "CM000674.2": "12",
    "CM000675.2": "13",
    "CM000676.2": "14",
    "CM000677.2": "15",
    "CM000678.2": "16",
    "CM000679.2": "17",
    "CM000680.2": "18",
    "CM000681.2": "19",
    "CM000682.2": "20",
    "CM000683.2": "21",
    "CM000684.2": "22",
    "CM000685.2": "X",
    "CM000686.2": "Y",
    "J01415.2":  "MT"
}

records_filtrados = []
for record in SeqIO.parse(input_file, "fasta"):
    if record.id in main_chromosomes:
        record.id = "chr" + main_chromosomes[record.id]
        record.description = ""
        records_filtrados.append(record)

SeqIO.write(records_filtrados, output_file, "fasta")

'''
'''
from Bio import SeqIO

for record in SeqIO.parse("chromosomes.fasta", "fasta"):
    print(record.id)
'''
'''
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

input_file = "chromosomes.fasta"
output_file = "chromosomes_no_Ns_uppercase.fasta"

records_modificados = []

for record in SeqIO.parse(input_file, "fasta"):
    nueva_seq = str(record.seq).replace("N", "").upper()
    
    nuevo_record = SeqRecord(Seq(nueva_seq), id=record.id,)
    records_modificados.append(nuevo_record)

SeqIO.write(records_modificados, output_file, "fasta")


from Bio import SeqIO

for record in SeqIO.parse("chromosomes_no_Ns_uppercase.fasta", "fasta"):
    print(record.id)