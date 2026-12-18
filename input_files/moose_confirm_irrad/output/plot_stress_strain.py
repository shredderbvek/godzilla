import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_theme()

#data_0_dpa = np.loadtxt('single_elem_kalidindi_out.csv', delimiter=',', skiprows=1)
#data_3_dpa = np.loadtxt("single_element_dbh_3_out.csv", delimiter=',', skiprows=1)

#data_0_dpa = np.loadtxt('polycrys_0pa.csv', delimiter=',', skiprows=1)
#data_3_dpa = np.loadtxt("polycrys_3pa.csv", delimiter=',', skiprows=1)

data_abaqus = np.loadtxt('one_element_implicit_update_results.csv', delimiter=',', skiprows=1)
data_moose_kalidindi = np.loadtxt('single_elem_kalidindi_out.csv', delimiter=',', skiprows=1)
data_moose_custom_voce = np.loadtxt('single_elem_out.csv', delimiter=',', skiprows=1)

stress_abaqus = data_abaqus[:, 3]
strain_abaqus = data_abaqus[:, 2]
stress_moose_kalidindi = data_moose_kalidindi[:, 5]
strain_moose_kalidindi = data_moose_kalidindi[:, 4]
stress_moose_custom_voce = data_moose_custom_voce[:, 5]
strain_moose_custom_voce = data_moose_custom_voce[:, 4]

#stress_0_dpa = data_0_dpa[:, 5]
#strain_0_dpa = data_0_dpa[:, 4]
#stress_3_dpa = data_3_dpa[:, 5]
#strain_3_dpa = data_3_dpa[:, 4]

plt.figure(figsize=(8, 5))
plt.plot(strain_abaqus, stress_abaqus, linestyle='-', color='g', label='ABAQUS')
plt.plot(strain_moose_kalidindi, stress_moose_kalidindi, linestyle='-', color='r', label='MOOSE Kalidindi Updatem (volumetric correction)')
plt.plot(strain_moose_custom_voce, stress_moose_custom_voce,linestyle='None', marker='o', label='MOOSE Custom Voce Update (volumetric correction)')
plt.xlabel('Strain')
plt.ylabel('Stress')
plt.title('Stress Strain Response')
plt.legend(loc='lower right')
plt.grid(True)
#plt.savefig('compare_stress_strain_0dpa_vs_3dpa_20grn.png', dpi=300)
plt.show()