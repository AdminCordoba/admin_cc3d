import os
import pandas as pd
import random

#####################
# Evolutionary code #
#####################

# nuevas generaciones (F1, F2, F3 y así sucesivamente) de los patrones generados: 
# para CADA PATRON DIFERENTE produciremos N HIJOS compuestos por una MUESTRA de las células que conforman a la generación parental
# son capaces de REPRODUCIR PATRONES DE GENERACIONES PARENTALES (heredabilidad)
# presencia o ausencia de INDIVIDUALIDAD a lo largo de las generaciones de acuerdo a lo propuesto por Krakauer et al., 2020

# Paso 1: identificar las diferentes clases de patrones en cada morfoespacio
# Paso 2: para cada una de las clases, tomar un 1 sola o 1 conjunto de simulaciones **
# Paso 3: tomar una o n muestra(s) de células, dependiendo del número de hijos que queremos obtener de cada simulación
# al obtener muestras en espacio heterogéneo, lo que va a variar entre una generación y la siguiente es el num de células de cada alelo y tipo celular,
# pero sus J's sí van a estar todas representadas
# lo que sí va a ser significativo es la comparación de las múltiples repeticiones de hetero vs homo, porque ahí sí son diferentes las J's **
# Paso 4: para cada hijo, mitosis hasta alcanzar 64 células, qué valores para células nuevas? **
# Paso 5: annealing, 6 ciclos
# Paso 6: obtener patrón final y comparar con patrón de generación parental
# Paso 7: repetir por n generaciones **
# Paso 8: individualidad sensu Krakauer

# Comenzando desde paso 3, todas las siguientes generaciones deben tener 32 células de A y 32 de B, sólo con un número diferente de cada alelo
# Setting new generation F1 pif file
cell_type_a = ["a1", "a2"]
cell_type_b = ["b1", "b2"]
weights_a = [2, 1]
weights_b = [1, 2]

a_cells_f1 = random.choices(cell_type_a, weights = weights_a, k = 32)
b_cells_f1 = random.choices(cell_type_b, weights = weights_b, k = 32)

f1 = [a_cells_f1[0:2], b_cells_f1[0:2], a_cells_f1[2:4], b_cells_f1[2:4],
      b_cells_f1[4:6], a_cells_f1[4:6], b_cells_f1[6:8], a_cells_f1[6:8],
      a_cells_f1[8:10], b_cells_f1[8:10], a_cells_f1[10:12], b_cells_f1[10:12],
      b_cells_f1[12:14], a_cells_f1[12:14], b_cells_f1[14:16], a_cells_f1[14:16],
      a_cells_f1[16:18], b_cells_f1[16:18], a_cells_f1[18:20], b_cells_f1[18:20],
      b_cells_f1[20:22], a_cells_f1[20:22], b_cells_f1[22:24], a_cells_f1[22:24],
      a_cells_f1[24:26], b_cells_f1[24:26], a_cells_f1[26:28], b_cells_f1[26:28],
      b_cells_f1[28:30], a_cells_f1[28:30], b_cells_f1[30:32], a_cells_f1[30:32]]

f1 = [item for sublist in f1 for item in sublist]
print(f1)

os.chdir('/home/adminc/Documents/admin_cc3d/scripts')
checkeboard_csv = pd.read_csv('checkerboard_2alleles.csv', header = None)
checkeboard_csv.iloc[:, 1] = f1
checkeboard_csv.to_csv('checkerboard_2alleles_f1.csv')
# Next, I manually convert csv to pif, i.e. replace all commas with spaces and rename file



#hetero_adh_021025 = pd.read_csv('hetero_adh_df_021025')