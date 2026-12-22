import numpy as np 
import matplotlib.pyplot as plt 
import h5py

cell_width = 1.0 / (64 * 2**7) #code length, change this to be the size of the finest cell  
cube_edge = 128
N = 1000 #number of sample points
rng = np.random.default_rng(1234)

#FFT setup 
k = np.fft.rfftfreq(cube_edge, d = cell_width) 
#P(k) Gaussian with peak at k_peak
k_peak = 1/(np.sqrt(3) * 2000 * 3.086e18 / 4.04446e24)
sigma_k = 1/(np.sqrt(3) * 4000 * 3.086e18 / 4.04446e24)
power_vals = np.exp(-0.5 * ((k - k_peak) / sigma_k)**2) / 2*np.pi*sigma
power_vals[0] = 0.0

#Sample Gaussians Add the power at the sampled wavenumbers
for i in range(0,3): 
    sampled_x = rng.choice(k.size, size = N, p = power_vals / power_vals.sum()) 
    sampled_y = rng.choice(k.size, size = N, p = power_vals / power_vals.sum()) 
    sampled_x = np.where(rng.random(N) < 0.5, sampled_x, (cube_edge - sampled_x) % cube_edge)
    sampled_y = np.where(rng.random(N) < 0.5, sampled_y, (cube_edge - sampled_y) % cube_edge)
    sampled_z = rng.choice(k.size, size = N, p = power_vals / power_vals.sum()) 
    comp_vals = np.zeros((cube_edge, cube_edge, k.size), dtype=complex)
    for j in range(0, N): 
        comp_vals[sampled_x[j]][sampled_y[j]][sampled_z[j]] += np.exp(1j*(rng.random() * 2 * np.pi))
    comp = np.fft.irfftn(comp_vals, s = (cube_edge, cube_edge, cube_edge))
    if i == 0: 
        xcomp = np.pad(comp, ((0,0), (0,1), (0,1)), mode = 'wrap')
    if i == 1: 
        ycomp = np.pad(comp, ((0,1), (0,0), (0,1)), mode = 'wrap')
    if i == 2: 
        zcomp = np.pad(comp, ((0,1), (0,1), (0,0)), mode = 'wrap')

#save to h5
with h5py.File('vector_potential.h5', 'w') as hf: 
    hf.create_dataset('vector_potential_x', data = xcomp) 
    hf.create_dataset('vector_potential_y', data = ycomp) 
    hf.create_dataset('vector_potential_z', data = zcomp) 
