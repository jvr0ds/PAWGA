from itertools import combinations
from Bio import SeqIO
from Bio import pairwise2
from Bio.Align import substitution_matrices
import csv
import sys

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Uso: python pairwise_alignment.py <ARQUIVO_DE_ENTRADA.fasta (genes)> <ARQUIVO_DE SAIDA.csv (a tabela final)>")
        sys.exit(1)

def align(pair):
    print(f"Alinhando {pair[0].id} (tamanho {len(pair[0].seq)}) com {pair[1].id} (tamanho {len(pair[1].seq)})...")
    blosum62 = substitution_matrices.load("BLOSUM62")
    al = pairwise2.align.globalds(pair[0].seq, pair[1].seq, blosum62, -10, -0.5)[0]
    matches = sum(1 for a, b in zip(al[0], al[1]) if a == b)
    alignment_length = len(al[0])
    identity = (matches / alignment_length) * 100
    print(f"Alinhamento concluído. Identidade: {identity:.2f}%, matches:",matches, ", tamanho do alinhament:",len(al[0]))
    return pair[0].id, pair[1].id, identity


input = sys.argv[1]
print(f"Lendo sequências do arquivo {input}...")
output_csv = sys.argv[2]
print(f"Salvando resultados no arquivo {output_csv}...")

with open(output_csv, "w", newline='') as csvfile:
    csvwriter = csv.writer(csvfile)
    csvwriter.writerow(["Sequence1", "Sequence2", "Identity"])

    total_pairs = 0
    for pair in combinations(SeqIO.parse(input, "fasta"), 2):
        total_pairs += 1
        print(f"\nProcessando par {total_pairs}:")
        seq1_id, seq2_id, identity = align(pair)
        # Escreve os dados no CSV
        csvwriter.writerow([seq1_id, seq2_id, f"{identity:.2f}"])

print(f"\nConcluído! {total_pairs} pares de sequências foram alinhados e salvos em {output_csv}.")