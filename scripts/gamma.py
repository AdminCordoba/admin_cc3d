# Gamma distribution
import math
from scipy.stats import gamma
import numpy as np

# Define desired mean and standard deviation
media = 50
std = 20
variance = std**2
print(f'Promedio predefinido: {media}, Desv std predefinida: {std}')

# Estimate distribution parameters from desired mean and standard deviation
# media = alpha*tetha
# std = tetha*math.sqrt(alpha)

tetha = variance/media
alpha = (media**2)/variance
print(f'Parametros calculados a partir de media y std: tetha: {tetha}, alpha: {alpha}')
print(f'Promedio esperado: {alpha*tetha}, Desv std esperada: {tetha*(math.sqrt(alpha))}')

# Run distribution and get stats
mean, var, skew, kurt = gamma.stats(alpha, loc=0, scale = tetha, moments ='mvsk')
print(f'Promedio proporcionado: {mean}, Desv std proporcionada: {math. sqrt(var)}')

# Generate multiple random values (e.g., 1000) from distribution
num_samples = 10000
random_values_array = gamma.rvs(alpha, loc=0, scale = tetha, size = num_samples)
# random_values_array = np.random.gamma(alpha, tetha, num_samples)

sample_mean = np.mean(random_values_array)
sample_std = np.std(random_values_array)
print(f'Promedio calculado: {sample_mean}, Desv std calculada: {sample_std}')
