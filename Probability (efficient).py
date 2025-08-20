#Programa para evaluar si una secuencia es aleatoria o no

# Importar librerías necesarias
from Bio import SeqIO
import random
import numpy as np
import math
import time

#Guardar el tiempo de inicio para saber cuanto tarda en ejecutarse el programa
start_time = time.time()

# Leer el archivo FASTA (puede contener una o varias secuencias)
for record in SeqIO.parse("FASTA_sequence.fasta", "fasta"):

    # Convertir la secuencia leída a una cadena de texto
    secuencia_dna = str(record.seq)
    conjunto_resultados = []

    # Calcular el umbral que servirá para decidir si la secuencia parece real o aleatoria
    umbral = 14.58389 * len(secuencia_dna)**(-0.51501) + 0.01621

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
    
    Resultado = (
        abs(Prob_A - probabilidad_real_pares['AA']) + abs(Prob_G - probabilidad_real_pares['AG']) + abs(Prob_C - probabilidad_real_pares['AC']) + abs(Prob_T - probabilidad_real_pares['AT']) +
        abs(Prob_A - probabilidad_real_pares['GA']) + abs(Prob_G - probabilidad_real_pares['GG']) + abs(Prob_C - probabilidad_real_pares['GC']) + abs(Prob_T - probabilidad_real_pares['GT']) +
        abs(Prob_A - probabilidad_real_pares['CA']) + abs(Prob_G - probabilidad_real_pares['CG']) + abs(Prob_C - probabilidad_real_pares['CC']) + abs(Prob_T - probabilidad_real_pares['CT']) +
        abs(Prob_A - probabilidad_real_pares['TA']) + abs(Prob_G - probabilidad_real_pares['TG']) + abs(Prob_C - probabilidad_real_pares['TC']) + abs(Prob_T - probabilidad_real_pares['TT'])
    )

    if Resultado >= umbral:
        print(f"[OK] Secuencia {record.id} parece ADN real (≥95% confianza)")
    else:
        print(f"[X] Secuencia {record.id} parece aleatoria")

    print(f"Longitud: {len(secuencia_dna)}, Umbral: {umbral:.5f}, Resultado: {Resultado:.5f}\n")  


end_time = time.time()
elapsed = end_time - start_time
print(f"Execution time: {elapsed:.4f} seconds")