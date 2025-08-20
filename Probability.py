
#Programa para evaluar si una secuencia es aleatoria o no

from Bio import SeqIO
import random
import numpy as np
import math

for record in SeqIO.parse("FASTA_sequence.fasta", "fasta"):

        secuencia_dna = str(record.seq)
        conjunto_resultados = []

        umbral = 14.17355 * len(secuencia_dna)**(-0.50857) + 0.00883

        
        #Trabajar sobre la secuencia de DNA a analizar
        Total_A = secuencia_dna.count("A"); Prob_A = Total_A/len(secuencia_dna) 
        Total_G = secuencia_dna.count("G"); Prob_G = Total_G/len(secuencia_dna)
        Total_C = secuencia_dna.count("C"); Prob_C = Total_C/len(secuencia_dna)
        Total_T = secuencia_dna.count("T"); Prob_T = Total_T/len(secuencia_dna)

        # Inicializar todos los pares posibles después de A, G, C, T
        AA = AG = AC = AT = 0
        GA = GG = GC = GT = 0
        CA = CG = CC = CT = 0
        TA = TG = TC = TT = 0

        for i in range(len(secuencia_dna) - 1):
            base = secuencia_dna[i]
            siguiente = secuencia_dna[i+1]

            if base == "A":
                if siguiente == "A": AA += 1
                elif siguiente == "G": AG += 1
                elif siguiente == "C": AC += 1
                else: AT += 1

            elif base == "G":
                if siguiente == "A": GA += 1
                elif siguiente == "G": GG += 1
                elif siguiente == "C": GC += 1
                else: GT += 1

            elif base == "C":
                if siguiente == "A": CA += 1
                elif siguiente == "G": CG += 1
                elif siguiente == "C": CC += 1
                else: CT += 1

            elif base == "T":
                if siguiente == "A": TA += 1
                elif siguiente == "G": TG += 1
                elif siguiente == "C": TC += 1
                else: TT += 1

        # Frecuencias condicionales reales después de A
        Real_AA = AA / Total_A
        Real_AG = AG / Total_A
        Real_AC = AC / Total_A
        Real_AT = AT / Total_A

        # Frecuencias condicionales reales después de G
        Real_GA = GA / Total_G
        Real_GG = GG / Total_G
        Real_GC = GC / Total_G
        Real_GT = GT / Total_G

        # Frecuencias condicionales reales después de C
        Real_CA = CA / Total_C
        Real_CG = CG / Total_C
        Real_CC = CC / Total_C
        Real_CT = CT / Total_C

        # Frecuencias condicionales reales después de T
        Real_TA = TA / Total_T
        Real_TG = TG / Total_T
        Real_TC = TC / Total_T
        Real_TT = TT / Total_T

        # Comparar probabilidades teóricas con reales para cada base
        Resultado = (
            abs(Prob_A - Real_AA) + abs(Prob_G - Real_AG) + abs(Prob_C - Real_AC) + abs(Prob_T - Real_AT) +
            abs(Prob_A - Real_GA) + abs(Prob_G - Real_GG) + abs(Prob_C - Real_GC) + abs(Prob_T - Real_GT) +
            abs(Prob_A - Real_CA) + abs(Prob_G - Real_CG) + abs(Prob_C - Real_CC) + abs(Prob_T - Real_CT) +
            abs(Prob_A - Real_TA) + abs(Prob_G - Real_TG) + abs(Prob_C - Real_TC) + abs(Prob_T - Real_TT)
        )

        if Resultado >= umbral:
            print("La secuencia de DNA es real con un 95% de confianza")
        else:
            print("La secuencia de DNA probablemente es falsa: ha sido generada de forma aleatoria")
        print(umbral)
        print(Resultado)
        print(f"Longitud de la cadena: {len(secuencia_dna)}")

