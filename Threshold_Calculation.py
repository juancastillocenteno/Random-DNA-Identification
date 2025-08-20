import random
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress
from scipy.optimize import curve_fit
import time

start_time = time.time()

Resultado = 0
conjunto_resultados = []
umbral = 0
thresholds = []

for asdf in range(50,1001):
    conjunto_resultados = []
    for xyz in range(10000):

        bases = ["A", "T", "G", "C"]
        random_dna_sequence = "".join(random.choices(bases, k=asdf))
        secuencia_dna = random_dna_sequence

        Total_A = random_dna_sequence.count("A"); Prob_A = Total_A/len(random_dna_sequence) 
        Total_G = random_dna_sequence.count("G"); Prob_G = Total_G/len(random_dna_sequence)
        Total_C = random_dna_sequence.count("C"); Prob_C = Total_C/len(random_dna_sequence)            
        Total_T = random_dna_sequence.count("T"); Prob_T = Total_T/len(random_dna_sequence)

        # Inicializar todos los pares posibles después de A, G, C, T
        pares_posibles = {x+y: 0 for x in "ATGC" for y in "ATGC"}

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

        # Comparar probabilidades teóricas con reales para cada base
        Resultado = (
            abs(Prob_A - probabilidad_real_pares['AA']) + abs(Prob_G - probabilidad_real_pares['AG']) + abs(Prob_C - probabilidad_real_pares['AC']) + abs(Prob_T - probabilidad_real_pares['AT']) +
            abs(Prob_A - probabilidad_real_pares['GA']) + abs(Prob_G - probabilidad_real_pares['GG']) + abs(Prob_C - probabilidad_real_pares['GC']) + abs(Prob_T - probabilidad_real_pares['GT']) +
            abs(Prob_A - probabilidad_real_pares['CA']) + abs(Prob_G - probabilidad_real_pares['CG']) + abs(Prob_C - probabilidad_real_pares['CC']) + abs(Prob_T - probabilidad_real_pares['CT']) +
            abs(Prob_A - probabilidad_real_pares['TA']) + abs(Prob_G - probabilidad_real_pares['TG']) + abs(Prob_C - probabilidad_real_pares['TC']) + abs(Prob_T - probabilidad_real_pares['TT'])
        )
            
        conjunto_resultados.append(Resultado)
    umbral = np.percentile(conjunto_resultados, 95)
    thresholds.append(float(umbral))

print([f"{t:.2f}" for t in thresholds])

longitudes = range(50,1001)

# Define exponential decay model
def exp_decay(x, a, b, c, d):
    return a * np.exp(-b * (x-d)) + c

def power_decay(x, a, b, c):
     return a * (x)**(-b) + c

# Example data setup (replace `thresholds` with your actual data)
# longitudes = list(range(50, 1001))
# thresholds = [...]  # Must have the same length as `longitudes`

# Convert longitudes to array for curve fitting
x_data = np.array(longitudes)
y_data = np.array(thresholds)

# Fit the model
params, _ = curve_fit(power_decay, x_data, y_data, p0=(1, 0.1, 0))  # p0 is initial guess
a, b, c = params

# Generate fitted values
x_fit = np.linspace(min(x_data), max(x_data), 500)
y_fit = power_decay(x_fit, a, b, c)   

# Plotting
plt.figure(figsize=(10, 6))
plt.scatter(x_data, y_data, label="Datos reales", color='blue')
plt.plot(x_fit, y_fit, label="Ajuste exponencial", color='green')
plt.xlabel("Longitud de la secuencia")
plt.ylabel("Umbral (95º percentil)")
plt.title("Lol")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.savefig("fit.png")

# Print fitted parameters
print(f"Ecuación: y = {a:.5f} * x^(-{b:.5f}) + {c:.5f}")
print("Fin del programa. Gracias por su atencion.")

end_time = time.time()
elapsed = end_time - start_time
print(f"Execution time: {elapsed:.4f} seconds")
plt.show()