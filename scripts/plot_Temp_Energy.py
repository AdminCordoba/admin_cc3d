# Plot Temp and Energy
import os
import pandas as pd
import matplotlib.pyplot as plt

os.chdir('/home/admincordoba/Documents/Adhesividad/scripts')
df = pd.read_csv('temp_energy_0109.csv')
df.rename(columns={'Total system energy': 'Total_energy'}, inplace=True)
print(df)

df['Pottstemp'].plot()
plt.yticks(list(range(5, 70, 5)))
plt.xticks(list(range(0, 11000, 500)))
plt.grid(True)
plt.show()

# plt.plot(Total_energy)
# plt.show()