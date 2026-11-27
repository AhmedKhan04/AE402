import numpy as np 
import sympy as sp 
import matplotlib.pyplot as plt 
from scipy.integrate import solve_ivp
np.set_printoptions(precision=3, suppress=True)

mu_E = 398600 
transfer_time = 93 * 60
print(f"transfer_time: {np.round(transfer_time, 3)}")

d_r_0 = np.array([7,0,-1]) * 1000 # km -> m 
d_v_0 = np.array([-10,-10,-0.1])

def get_n(period):
    return 2*np.pi/period 

n = get_n(transfer_time)
print(f"mean motion: {np.round(n, 3)}")

def ODE(t, state): 
    dx, dy,dz, d_dx, d_dy, d_dz = state
    dd_dx = 3*n**2*dx + 2*n*d_dy
    dd_dy = -2*n*d_dx
    dd_dz = -(n**2)*dz
    return np.array([d_dx, d_dy, d_dz, dd_dx, dd_dy, dd_dz])

#t_span = np.linspace(0, 15 * 60, 5000) # number of samples is 5000 for 15 minutes (15*60 seconds)

sol = solve_ivp(ODE,(0, 15 * 60), np.array([d_r_0, d_v_0]).flatten())

state_final = sol.y[:, -1]
d_r_f = state_final[:3]
d_v_f = state_final[3:]
print(f"Final relative position (m): {d_r_f}")
print(f"Final relative velocity (m): {d_v_f}")
print(f"Distance: {np.round(np.linalg.norm(d_r_f) / 1000,3)}")

