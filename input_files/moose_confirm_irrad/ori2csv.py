import numpy as np

angles = np.loadtxt("n20-id1.ori")

assert angles.shape == (20, 3)

np.savetxt(
    "euler_angles.csv",
    angles,
    delimiter=",",
    fmt="%.10f"
)