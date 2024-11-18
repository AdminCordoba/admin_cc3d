import numpy as np
#import math

'''
Microambiente?:
En un rango de 0 a 1000 y 
manteniendo las adhesividades con el medio en 2000, 
así como enfócandonos únicamente en una de las tres adhesividades entre células y 
dejando las otras en un valor constante de 500, 
un muestreo uniforme hace más sentido. 
Además burdamente se observan tres clases de patrones diferentes, 
con puntos de cambio cada tercio del rango, es decir en los puntos 375 y 750. 
De esta manera, es suficiente tomar una granularidad de 3 valores a lo largo del rango, 
i.e. 300, 600 y 900. 
Los resultados de los valores mayores de 1000 son iguales. 
Así que es suficiente con muestrear valores hasta la cota de 1000.

Macroambiente?:
Sin embargo, al variar (conjuntamente) las dos adhesividades que habíamos dejado constantes
observamos un comportamiento logarítmico en los cambios de los patrones,
donde observamos la misma clase de patrones desde los valores de 62.5 hasta 1000,
una clase diferente desde 3.90625 hasta 31.25,
y una clase diferente para valores menores, por ejemplo, 0.97 y 1.95.
Parece haber uno o dos patrones diferentres más en valores menores a 0.97.
Así, el muestreo aquí sería logarítmico,
con tres clases de patrones diferentes,
con puntos de cambio ubicados aproximadamente en los valores 3 y 30 (en una escala del 1 al 1000).
Es suficiente tomar una granularidad de 3 valores a lo largo de este rango,
i.e. 1, 10 y 100.
Los resultados de valores mayores a 1000 son iguales, 
por lo que es suficiente tomar valores hasta la cota de 1000.

# Muestreo logarítmico
vals_log = [0, 10, 100, 1000]
np.logspace(0, 3) # flags o funciones predeterminadas, no odificar a mano el codigo, revisar la base y exponente
combs_log = []
for jam in vals_log:
    for jbm in vals_log:
        for jaa in vals_log:
            for jab in vals_log:
                for jbb in vals_log:
                    combs_log.append([jam, jbm ,jaa, jab, jbb])

print(len(combs_log)) #16807
combs_log_arr = np.array(combs_log)
print(combs_log_arr)

goodm = []
for i in range(len(combs_log)):
    goodm.append(combs_log[i][2] <= combs_log[i][0] and combs_log[i][4] <= combs_log[i][1] and combs_log[i][3] <= combs_log[i][0] and combs_log[i][3] <= combs_log[i][1])
print(len(combs_log_arr[goodm])) #3164
print(len(combs_log_arr[list(~np.array(goodm))])) #13643
print(combs_log_arr[list(~np.array(goodm))])
'''
'''
# Muestreo uniforme 'oficial'
vals_unif = np.linspace(0, 200, 21)
print(vals_unif)

combs_unif = []
for jam in vals_unif:
    for jbm in vals_unif:
        for jaa in vals_unif:
            for jab in vals_unif:
                for jbb in vals_unif:
                    combs_unif.append([jam, jbm ,jaa, jab, jbb])

print(len(combs_unif)) #4084101
combs_unif_arr = np.array(combs_unif)
print(combs_unif_arr)

goodm = []
for i in range(len(combs_unif)):
    goodm.append(combs_unif[i][2] <= (combs_unif[i][0])/2 
                 and combs_unif[i][4] <= (combs_unif[i][1])/2 
                 and combs_unif[i][3] <= (combs_unif[i][0])/2 
                 and combs_unif[i][3] <= (combs_unif[i][1])/2)
print(len(combs_unif_arr[goodm])) #86339
sample = combs_unif_arr[goodm]
print(sample)
print(len(combs_unif_arr[list(~np.array(goodm))])) #3997762
print(combs_unif_arr[list(~np.array(goodm))])
'''

# Corte de plano AA-AB (10*10)
vals_unif = np.linspace(0, 100, 11)
vals_unif = [int(n) for n in vals_unif]
print(vals_unif)

combs_unif = []
for jaa in vals_unif:
    for jab in vals_unif:
        for jbb in vals_unif:
            combs_unif.append([jaa, jab, jbb])

print(len(combs_unif)) #1331
combs_unif_arr = np.array(combs_unif)
print(combs_unif_arr)

sample = combs_unif_arr
print(sample)

