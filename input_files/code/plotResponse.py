import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_theme()

data = np.loadtxt('test_single_crystal_Al_out.csv', delimiter=',', skiprows=1)

true_strain = data[:,2]
true_stress = data[:, 5]

#data_literature = np.loadtxt('p_vs_u_digitized_fine.csv', delimiter=',', skiprows=1)


plt.figure(figsize=(8, 5))
plt.plot(true_strain, true_stress, linestyle='-', color='g')
plt.xlabel('true stress')
plt.ylabel('true strain')
plt.grid(True)
plt.savefig('stressStrainSingleCrysAl.png', dpi=300)
plt.show()
