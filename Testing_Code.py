import csv
from Bio import SeqIO
import random
import matplotlib.pyplot as plt
from scipy.stats import linregress
import pandas as pd
import numpy as np

number_of_genes = {'chr1': 7089, 'chr2': 5685, 'chr3': 4158, 'chr4': 3579, 'chr5': 3945, 'chr6': 4230, 'chr7': 3957, 'chr8': 3266, 'chr9': 3188, 'chr10': 3268, 'chr11': 4166, 'chr12': 3859, 'chr13': 2000, 'chr14': 2797, 'chr15': 2819, 'chr16': 3187, 'chr17': 3778, 'chr18': 1654, 'chr19': 3547, 'chr20': 1969, 'chr21': 1134, 'chr22': 1747, 'chrX': 2955, 'chrY': 672}
chromosome_length = {'chr1': 247199719, 'chr2': 242751149, 'chr3': 199446827, 'chr4': 191263063, 'chr5': 180837866, 'chr6': 170896993, 'chr7': 158821424, 'chr8': 146274826, 'chr9': 140442298, 'chr10': 131624737, 'chr11': 131130853, 'chr12': 132289534, 'chr13': 114127980, 'chr14': 106360585, 'chr15': 100114055, 'chr16': 88822254, 'chr17': 78654742, 'chr18': 76117153, 'chr19': 63806651, 'chr20': 62436224, 'chr21': 46944323, 'chr22': 49528953, 'chrX': 154913754, 'chrY': 57741652}
gene_density = {}
efficiency_per_chromosome = {}
chromosome_number = 1

for key in number_of_genes:
    gene_density[key] = ((10**6)*number_of_genes[key])/(chromosome_length[key])

testing_number = 100001

for record in SeqIO.parse("chromosomes_no_Ns_uppercase.fasta", "fasta"):
    big_dna_sequence = str(record.seq)

    for dna_length in range(320,1001):
        Efficiency = 0 

        for number_of_tests in range(testing_number):
            inicio = random.randint(0, len(big_dna_sequence) - dna_length)
            secuencia_dna = big_dna_sequence[inicio:(inicio + dna_length)]

            if all(base in secuencia_dna for base in "AGCT"):
                
                umbral = 14.58389 * dna_length**(-0.51501) + 0.01621

                #Trabajar sobre la secuencia de DNA a analizar
                Total_A = secuencia_dna.count("A"); Prob_A = Total_A/len(secuencia_dna) 
                Total_G = secuencia_dna.count("G"); Prob_G = Total_G/len(secuencia_dna)
                Total_C = secuencia_dna.count("C"); Prob_C = Total_C/len(secuencia_dna)
                Total_T = secuencia_dna.count("T"); Prob_T = Total_T/len(secuencia_dna)

                # Inicializar todos los pares posibles después de A, G, C, T
                pares_posibles = {x+y: 0 for x in "ATGC" for y in "ATGC"}

                # Recorrer la secuencia y contar cuántas veces aparece cada par
                for i in range(len(secuencia_dna) - 1):
                    par =  secuencia_dna[i] + secuencia_dna[i+1]
                    if par not in pares_posibles:
                        continue
                    pares_posibles[par] += 1

                probabilidad_real_pares = {}

                for par, count in pares_posibles.items():
                    base = par[0]
                    if base == "A" and Total_A > 0:
                        probabilidad_real_pares[par] = count / Total_A
                    elif base == "T" and Total_T > 0:
                        probabilidad_real_pares[par] = count / Total_T
                    elif base == "G" and Total_G > 0:
                        probabilidad_real_pares[par] = count / Total_G
                    elif base == "C" and Total_C > 0:
                        probabilidad_real_pares[par] = count / Total_C
                    else:
                        probabilidad_real_pares[par] = 0


                # Comparar probabilidades teóricas con reales para cada base
                Resultado = (
                    abs(Prob_A - probabilidad_real_pares['AA']) + abs(Prob_G - probabilidad_real_pares['AG']) + abs(Prob_C - probabilidad_real_pares['AC']) + abs(Prob_T - probabilidad_real_pares['AT']) +
                    abs(Prob_A - probabilidad_real_pares['GA']) + abs(Prob_G - probabilidad_real_pares['GG']) + abs(Prob_C - probabilidad_real_pares['GC']) + abs(Prob_T - probabilidad_real_pares['GT']) +
                    abs(Prob_A - probabilidad_real_pares['CA']) + abs(Prob_G - probabilidad_real_pares['CG']) + abs(Prob_C - probabilidad_real_pares['CC']) + abs(Prob_T - probabilidad_real_pares['CT']) +
                    abs(Prob_A - probabilidad_real_pares['TA']) + abs(Prob_G - probabilidad_real_pares['TG']) + abs(Prob_C - probabilidad_real_pares['TC']) + abs(Prob_T - probabilidad_real_pares['TT'])
                )

                if Resultado >= umbral:
                    Efficiency += 1
            
        if Efficiency/(testing_number-1) >= 0.95:
            print(f"The program is efficient from {dna_length} base pairs")
            efficiency_per_chromosome[chromosome_number] = dna_length
            chromosome_number += 1
            break
print(efficiency_per_chromosome)

gene_density_keys = list(gene_density.keys())
gene_density_list = [gene_density[k] for k in gene_density_keys]

efficiency_list = [efficiency_per_chromosome[i] for i in range(1, 25)]

with open("data.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Gene density", "Efficiency"])
    for a, b in zip(gene_density_list, efficiency_list):
        writer.writerow([a, b])

df = pd.read_csv("data.csv")
gene_density_list = df["Gene density"].tolist()
efficiency_list = df["Efficiency"].tolist()

slope, intercept, r_value, p_value, std_err = linregress(gene_density_list, efficiency_list)
r2 = r_value**2
print(f"Slope: {slope}, Intercept: {intercept}, R²: {r_value**2}")

x = np.linspace(0, 60, 1000)
def f(x):
    return slope * x + intercept

plt.plot(x, f(x), label = "Fit")

plt.scatter(gene_density_list, efficiency_list, color="royalblue", edgecolor="black", alpha=0.7, s=80, label="Chromosomes")

eq_text = f"y = {slope:.2f}x + {intercept:.2f}\nR² = {r2:.3f}"
plt.text(0.05, 0.15, eq_text, transform=plt.gca().transAxes, 
         fontsize=10, verticalalignment="top",
         bbox=dict(facecolor="white", alpha=0.7, edgecolor="black"))

# Titles and labels
plt.title("Efficiency vs Gene Density", fontsize=14, fontweight="bold")
plt.xlabel("Gene density (genes per Mb)", fontsize=12)
plt.ylabel("Efficiency per chromosome", fontsize=12)

# Grid and nicer ticks
plt.grid(True, linestyle="--", alpha=0.6)
plt.tick_params(axis='both', labelsize=10)

# Add legend
plt.legend()

# Save with better quality
plt.savefig("test.png", dpi=300, bbox_inches="tight")

plt.show()