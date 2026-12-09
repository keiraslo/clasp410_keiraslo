# Lab 5: Groundwater Contamination
# Keira Slocum Climate 410

#importing libraries
import numpy as np
import matplotlib.pyplot as plt

#Part 1: Aquifer Setup
dx = 1000 #E-W
dy = 1000 #N-S

x=np.arrange(0,20000+dx,dx)
y=np.arrange(0,10000+dy,dy)

#groundwater potential
phi = np.full((len(y),len(x)),np.nan)
print(phi.shape)
