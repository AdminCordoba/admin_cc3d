import os
import pandas as pd
import matplotlib.pyplot as plt

# Ruta del directorio que contiene los archivos CSV
ruta_directorio = "/home/jupyter-user5/multicellularity_patterns_classification-/Corte2/carpeta_csv"

# Carpeta donde se guardarán las imágenes
ruta_salida_imagenes = os.path.join(ruta_directorio, "imagenes_centroides")
os.makedirs(ruta_salida_imagenes, exist_ok=True)  # Crea la carpeta si no existe

# Obtener una lista de todos los archivos CSV
archivos_csv = [archivo for archivo in os.listdir(ruta_directorio) if archivo.endswith('.csv')]

# Lista para almacenar DataFrames de centroides
dataframes = []

# Iterar sobre cada archivo CSV
for archivo_csv in archivos_csv:
    ruta_completa = os.path.join(ruta_directorio, archivo_csv)
    
    # Leer el archivo CSV
    df = pd.read_csv(ruta_completa, header=None)
    df.columns = ['id', 'Tipo', 'X', 'Y', 'Z']
    
    # Extraer coordenadas y tipo
    X = df['X']
    Y = df['Y']
    tipo = df['Tipo']
    
    # Mapa de colores
    colores = {'A': 'b', 'B': 'r'}
    colores_puntos = [colores[t] for t in tipo]
    
    # Calcular centroides por id
    grupos = df.groupby('id')
    centroides_x = []
    centroides_y = []
    tipos_centroides = []
    
    for id_grupo, grupo in grupos:
        centroid_x_grupo = grupo['X'].mean()
        centroid_y_grupo = grupo['Y'].mean()
        centroides_x.append(centroid_x_grupo)
        centroides_y.append(centroid_y_grupo)
        tipo_centroide = grupo['Tipo'].mode()[0]
        tipos_centroides.append(tipo_centroide)
    
    # Crear figura
    plt.figure(figsize=(6, 5))
    plt.scatter(X, Y, c=colores_puntos, alpha=0.6, label='Células')
    plt.scatter(centroides_x, centroides_y, color='black', marker='x', s=25, label='Centroides')
    
    plt.xlabel('Coordenada X')
    plt.ylabel('Coordenada Y')
    plt.title(f'Distribución y centroides - {archivo_csv}')
    plt.legend()
    
    # Guardar imagen
    nombre_imagen = archivo_csv.replace('.csv', '.png')
    ruta_imagen = os.path.join(ruta_salida_imagenes, nombre_imagen)
    plt.savefig(ruta_imagen, dpi=300, bbox_inches='tight')
    plt.close()  # Cierra la figura para liberar memoria
    
    print(f"✅ Imagen guardada en: {ruta_imagen}")
    
    # Guardar centroides en un DataFrame
    df_centroides = pd.DataFrame({
        "centroides_x": centroides_x,
        "centroides_y": centroides_y,
        "Tipo": tipos_centroides
    })
    dataframes.append(df_centroides)

# Mostrar los DataFrames resultantes
for i, df in enumerate(dataframes):
    print(f"\nDataFrame {i+1}:")
    print(df)