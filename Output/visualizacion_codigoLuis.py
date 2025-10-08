import numpy as np
import os
import re
import csv
import matplotlib.pyplot as plt

# Directorio de entrada y salida
input_directory = "/home/jupyter-luisraul/multicellularity_patterns_classification-/Datos/2x2/"
output_directory = "/home/jupyter-luisraul/multicellularity_patterns_classification-/Datos/2x2/csv_1009"

# Crear la carpeta de salida si no existe
os.makedirs(output_directory, exist_ok=True)

# Recorrer cada archivo .vtk en el directorio de entrada
for filename in os.listdir(input_directory):
    if filename.endswith(".vtk"):
        filepath = os.path.join(input_directory, filename)
        
        # Generar el nombre del archivo CSV limpio (sin "sim_" ni "_10000")
        clean_filename = filename.replace("sim_", "").replace("_10000", "").replace(".vtk", "")
        output_csv = os.path.join(output_directory, f"{clean_filename}.csv")

        # Leer el archivo .vtk
        with open(filepath, "r") as f:
            lines = f.readlines()

            # Variables auxiliares
            flag_section = ""
            point_types = []
            point_ids = []
            nx, ny = 0, 0

            # Iterar sobre las líneas del archivo
            for line in lines:
                if re.match(r"^[\d\s]+$", line):  # Si la línea contiene solo números, procesa
                    line = line.strip()
                    if flag_section == "CellType":
                        point_types += [int(i) for i in line.split()]
                    elif flag_section == "CellId":
                        point_ids += [int(i) for i in line.split()]
                else:  # Actualiza el flag
                    flag_section = line.split(" ")[0]
                    if flag_section == "DIMENSIONS":
                        nx, ny = map(int, line.split(" ")[1:3])

        # Crear lista para el CSV y datos para visualización, omitiendo fondo
        csv_data = []
        cell_x = []
        cell_y = []
        cell_types = []

        for y in range(ny):
            for x in range(nx):
                cell_id = point_ids[y * nx + x]
                cell_type = point_types[y * nx + x]
                
                # Solo incluir las células, omitiendo fondo (id 0 y tipo 0)
                if cell_id != 0 and cell_type != 0:
                    # Cambiar tipo 1 por 'A' y tipo 2 por 'B'
                    if cell_type == 1:
                        cell_type = 'A'
                    elif cell_type == 2:
                        cell_type = 'B'
                    
                    # Añadir datos para CSV
                    csv_data.append([cell_id, cell_type, x, y, 0])  # Z es 0

                    # Datos para visualización
                    cell_x.append(x)
                    cell_y.append(y)
                    cell_types.append(cell_type) 

        # Guardar los datos en un archivo CSV en la nueva carpeta
        with open(output_csv, mode='w', newline='') as file:
            writer = csv.writer(file)
            writer.writerows(csv_data)  # Solo se escriben los datos, sin los encabezados

        print(f"Archivo CSV guardado en {output_csv}")

        # # Visualización
        # plt.figure(figsize=(10, 8))

        # # Asignar colores según el tipo de célula: 'A' para azul, 'B' para rojo
        # colors = ['blue' if t == 'A' else 'red' for t in cell_types]
        # plt.scatter(cell_x, cell_y, c=colors, alpha=0.6, edgecolor='k', s=50)

        # # Personalizar el gráfico
        # plt.xlabel("Coordenada X")
        # plt.ylabel("Coordenada Y")
        # plt.title(f"Distribución de Células en el Plano XY - {clean_filename}")
        # plt.grid(True)
        # plt.legend(handles=[
        #     plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='blue', markersize=10, label='Célula Tipo A'),
        #     plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='red', markersize=10, label='Célula Tipo B')
        # ], loc="upper right")
        
        # # Mostrar y cerrar el gráfico para liberar memoria
        # plt.show()
        # plt.close()