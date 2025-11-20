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

"Preguntas para Eugenio:"
"- seleccion de patrones a correr para f1"
"- qué valores deben tener las células nuevas en cada generación?, hay justificación biológica tanto para que tengan calores diferentes,"
"como para que los conserven"
"- weights vs distribution"
"- cuántos hijos por patrón?"
"- individualidad"