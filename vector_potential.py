import numpy as np 
import matplotlib.pyplot as plt 
import h5py

cell_width = 1.0 / (64 * 2**7) #code length, change this to be the size of the finest cell  
cube_edge = 128
N = 1000 #number of sample points
rng = np.random.default_rng(1234)

peak_pc = 2000
sigma_frac = 0.5 #frac of peak to FWHM

#FFT setup 
k = np.fft.rfftfreq(cube_edge, d = cell_width) 
#P(k) Gaussian with peak at k_peak
k_peak = 1/(peak_pc * 3.086e18 / 4.04446e24)
sigma_k = sigma_frac * k_peak / (2*np.sqrt(2*np.log(2)))
power_vals = np.exp(-0.5 * ((k - k_peak) / sigma_k)**2) / (np.sqrt(2*np.pi)*sigma_k)
power_vals[0] = 0.0

#Sample Gaussians Add the power at the sampled wavenumbers
for i in range(0,3): 
    p = power_vals / power_vals.sum()
    k_mag = rng.choice(k.size, size = N, p = p) #random sample magnitude
    mu = rng.uniform(-1, 1, N) 
    phi = rng.uniform(0, 2*np.pi, N)
    s = np.sqrt(1 - mu**2)
    nx = np.rint(k_mag * s * np.cos(phi)).astype(int)
    ny = np.rint(k_mag * s * np.sin(phi)).astype(int)
    nz = np.rint(k_mag * mu).astype(int)
    flip = nz < 0 
    nx[flip] *= -1 
    ny[flip] *= -1 
    nz[flip] *= -1
    sampled_x, sampled_y, sampled_z = nx % cube_edge, ny % cube_edge, nz
    comp_vals = np.zeros((cube_edge, cube_edge, k.size), dtype=complex)
    for j in range(0, N):
        phase = np.exp(1j * (2*np.pi*rng.random()))
        comp_vals[sampled_x[j]][sampled_y[j]][sampled_z[j]] += phase
        if sampled_z[j] == 0: 
            comp_vals[-sampled_x[j] % cube_edge, -sampled_y[j] % cube_edge, 0] += np.conj(phase)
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

#plot shell-summed power of the last component (z) against the target P(k)
k_target = np.linspace(0, np.max(k), 2000)
power_vals_targ = np.exp(-0.5 * ((k_target - k_peak) / sigma_k)**2) / (np.sqrt(2*np.pi)*sigma_k)
p_targ = power_vals_targ / power_vals.sum()
n = np.fft.fftfreq(cube_edge, d = 1/cube_edge)
nx, ny, nz = np.meshgrid(n, n, np.arange(k.size), indexing = 'ij')
shell = np.rint(np.sqrt(nx**2 + ny**2 + nz**2)).astype(int)
weight = np.where(nz == 0, 1, 2) #kz > 0 modes also stand for their conjugates
power = np.bincount(shell.ravel(), (weight * np.abs(comp_vals)**2).ravel())[:k.size]
plt.plot(k, power / power.sum(), label = 'sampled')
plt.plot(k_target, p_targ, label = 'target P(k)')
plt.axvline(k_peak, ls = '--', c = 'k', label = 'k_peak')
plt.xlim(0, 3 * k_peak)
plt.xlabel('k [1 / code length]')
plt.ylabel('fraction of power per shell')
plt.legend()
plt.savefig('vector_potential_spectrum.png')
