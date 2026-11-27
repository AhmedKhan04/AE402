import numpy as np 
import sympy as sp 
import matplotlib.pyplot as plt 

def get_period(mu,a):
    return 2 * np.pi * np.sqrt(a**3/mu)


mu_E = 398600 
a = 6742
transfer_time = get_period(mu_E, a=a)/3 
print(f"transfer_time: {np.round(transfer_time, 3)}")

d_r_0 = np.array([2,1,-1])
d_v_0 = np.array([0,0,3])

def get_n (mu, a):
    return np.sqrt(mu/a**3)

n = get_n(mu_E, a)

def get_phi_vv(t, n):
    phi = np.array([[np.cos(n*t), 2*np.sin(n*t),0],[-2*np.sin(n*t), 4*np.cos(n*t) - 3, 0],[0,0,np.cos(n*t)]])
    return phi 

def get_phi_rr(t,n): 
    phi  = np.array([[4-3*np.cos(n*t),0,0],[6*(np.sin(n*t) - n*t), 1, 0],[0,0,np.cos(n*t)]])
    return phi 

def get_phi_vr(t,n): 
    phi = np.array([[3*n*np.sin(n*t),0,0],[6*n*(np.cos(n*t) - 1), 0, 0],[0,0,-n*np.sin(n*t)]])
    return phi 

def get_phi_rv(t,n): 
    phi = np.array([[n**-1 * np.sin(n*t), 2*n**-1 * (1-np.cos(n*t)), 0], [2*n**-1 * (np.cos(n*t) - 1), n**-1 *(4*np.sin(n*t) - 3*n*t),0],[0,0,n**-1 * np.sin(n*t)]])
    return phi 

def get_v0_plus(t_f, delta_r0,n): 
    return -(np.linalg.inv(get_phi_rv(t_f, n))) @ get_phi_rr(t_f, n) @ delta_r0

def get_vf_minus(t_f, delta_r0, n): 
    dvf = get_phi_vr(t_f, n) @ delta_r0
    dvf += get_phi_vv(t_f, n) @ get_v0_plus(t_f,delta_r0=delta_r0, n=n)
    return dvf 

v0_plus = get_v0_plus(transfer_time, d_r_0, n)  * 1000 # km/s -> m/s 
v0_minus = d_v_0 # already in m/s 
vf_plus = np.array([0,0,0])* 1000 
vf_minus = get_vf_minus(transfer_time, d_r_0, n)* 1000 

def get_delta(v_plus, v_minus): 
    return np.linalg.norm(v_plus - v_minus)

total_DV = get_delta(vf_plus, vf_minus) + get_delta(v0_plus, v0_minus)


print(f"v0_plus: {v0_plus}")
print(f"v0_minus: {v0_minus}")
print(f"vf_plus: {vf_plus}")
print(f"vf_minus: {vf_minus}")
print(f"total_DV: {total_DV}")
