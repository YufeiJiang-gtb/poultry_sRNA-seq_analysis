from Bio import SeqIO
from collections import Counter

# 绿头鸭：Anas platyrhynchos
# 原鸽：Columba livia
# 斑胸草雀：Taeniopygia guttata
# 鸡：Gallus gallus
# 斑马鱼：Danio_rerio
species = ['Anas platyrhynchos', 'Columba livia','Taeniopygia guttata','Gallus gallus',
           'Mus musculus','Homo sapiens','Danio rerio']
output_lines = []
output_fa = 'miRBase/species_mirna/species_mirna.fa'
species_found = []
for record in SeqIO.parse('miRBase/miRBase_seq_all.fa', 'fasta'):
    description = record.description
    specie = ' '.join(description.split(' ')[2:4])
    if specie in species:
        seq = str(record.seq)
        seq = seq.replace('U', 'T')
        output_lines.append(f'>{record.id}\n{seq}\n')
        species_found.append(specie)
with open(output_fa, 'w') as f:
    f.writelines(output_lines)
Counter(species_found)
# Counter({'Homo sapiens': 2656, 'Mus musculus': 1978, 'Gallus gallus': 1235, 'Columba livia': 420, 'Danio rerio': 374, 'Taeniopygia guttata': 334, 'Anas platyrhynchos': 8})
