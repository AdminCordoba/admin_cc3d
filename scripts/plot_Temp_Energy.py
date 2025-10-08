# Plot Temp and Energy
import os
import pandas as pd
import matplotlib.pyplot as plt

os.chdir('/home/adminc/Documents/admin_cc3d/scripts')
df = pd.read_csv('temp_energy.csv')
df.rename(columns={'Total system energy': 'Total_energy'}, inplace=True)
print(df)

df['Total_energy'].plot()
# plt.yticks(list(range(5, 70, 5)))
# plt.xticks(list(range(0, 30500, 1000)))
plt.grid(True)
plt.show()