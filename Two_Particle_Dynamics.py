import numpy as np
import matplotlib.pyplot as plt


def LJ_VF(r):
    V = 4 * epsilon * ( (sigma/r)**(12) - (sigma/r)**6 )
    F = 24 * epsilon * ( 2 * ((sigma**12)/(r**(13))) - ( (sigma**6)/(r**7) )) 
    return V , F

def position_verlet(x, v, f_old, dt):
    x_new = x + v * dt + 0.5 * f_old * dt**2
    x_new -= 4.0 * np.rint(x_new / 4.0)
    return x_new

def velocity_verlet(v, f_old, f_new, dt):
    return v + 0.5 * (f_old + f_new) * dt

def simulate_two_atoms(p1_x0, p1_v0, p2_x0, p2_v0, dt):
    """
    This function computes the velocities and positions of particle 
    1 and 2 using LJ-potential and the velocity verlet 
    
    """
    p1_x, p2_x = [p1_x0], [p2_x0]
    p1_v, p2_v = [p1_v0], [p2_v0]
    p1_F, p2_F, V_tot = [], [], []

    r = p2_x0 - p1_x0
    r -= 4.0 * np.rint( r / 4.0)
    V, F = LJ_VF(r)
    p1_F.append(F)
    p2_F.append(-F)
    V_tot.append(V)

    for i in range(N - 1):
        #Update positions
        x1_new = position_verlet(p1_x[-1], p1_v[-1], p1_F[-1], dt)
        x2_new = position_verlet(p2_x[-1], p2_v[-1], p2_F[-1], dt)
        print(x1_new)

        #Compute new forces
        r_new = x2_new - x1_new
            
        V_new, F_new = LJ_VF(r_new)
        #Update velocities
        v1_new = velocity_verlet(p1_v[-1], p1_F[-1], -F_new, dt)
        v2_new = velocity_verlet(p2_v[-1], p2_F[-1], F_new, dt)

        #Store new values
        p1_x.append(x1_new)
        p2_x.append(x2_new)
        p1_v.append(v1_new)
        p2_v.append(v2_new)
        p1_F.append(-F_new)
        p2_F.append(F_new)
        V_tot.append(V_new)
           
    return np.array(p1_x), np.array(p1_v), np.array(p2_x), np.array(p2_v), np.array(V_tot)


def get_energies(v1_list, v2_list, V_tot):
    """ 
    This function calculates the kinetic and total energy given
    the velocitites and potential energy of particle 1 and 2
    
    """
    K_tot = [0.5 * m * ((v1_list[0])**2 + (v2_list[0])**2)]
    H_tot = [V_tot[0] + K_tot[0]]
    for i in range(1, len(v1_list)): 
        K_new = 0.5 * m * ((v1_list[i])**2 + (v2_list[i])**2)
        K_tot.append(K_new)
        H_tot.append(V_tot[i] + K_new)
    return np.array(K_tot), np.array(H_tot)

def check_stability():
    """ 
    This function iterates over the total energy differences for different
    dt values, it checks the fluctations between max and min values to determine
    when our numerical method lose its stability

    """
    dt_values = np.linspace(0.001, 2.0, 100)  
    energy_variations = []

    for dt in dt_values:
        p1_x, p1_v, p2_x, p2_v, V_tot = simulate_two_atoms(0.0, 0.01, 4.0, -0.01, dt)
        K_tot, H_tot = get_energies(p1_v, p2_v, V_tot)
        energy_variations.append(np.max(H_tot) - np.min(H_tot))  

    plt.figure(figsize=(8, 6))
    plt.plot(dt_values, energy_variations, marker='.', linestyle='-', color='black')
    plt.xlabel("Time Step (Δt)")
    plt.ylabel("Energy Variation (ΔH)")
    plt.title("Energy Conservation vs. Time Step")
    plt.grid(True)
    plt.show()


#Constants

epsilon = 0.0103       
sigma = 3.4  
m = 1.0
t0 = 0.0
v0 = 0.0
dt = 0.1 
N = 1000


#Initial conditions

p1_x0 = 0.0
p1_v0 = 0.0  
p2_x0 = 3.0  
p2_v0 = 0.0 


#Plots

# x_values = np.linspace(3.0, 10.0, 100)
# V_x , F_x_analytic = LJ_VF(x_values)
# del_x = np.diff(x_values)
# F_x_fd = - np.diff(V_x) / del_x 

# plt.plot(x_values, F_x_analytic, label="LJ potential (V_x)", color="green")
# plt.plot(x_values, F_x_analytic, label="LJ Force F(x)", color="red")
# plt.xlabel('r (Å) ')
# #plt.ylabel("F(x) (eV/Å)")
# plt.title("Lennard-Jones potential and corresponding force")
# plt.legend()
# plt.show()


p1_x, p1_v, p2_x, p2_v, V_tot = simulate_two_atoms(p1_x0, p1_v0, p2_x0, p2_v0, dt)
time = np.arange(N)  
K_tot, H_tot = get_energies(p1_v, p2_v, V_tot)

# plt.plot(x_values[:-1], F_x_fd, label=r"Finite difference force $F_{fd}$(x)", color="blue")
# plt.plot(x_values, F_x_analytic, label="Analytic force F(x)", color="yellow")
# plt.xlabel('r (Å) ')
# plt.ylabel("F(x) (eV/Å)")
# plt.title("Analytical vs Finite difference forces")
# plt.legend()
# plt.show()

plt.plot(time, p1_x, label="Particle 1", color="blue")
plt.plot(time, p2_x, label="Particle 2", color="green")
plt.xlabel("Time (t)")
plt.ylabel("x(t)")
plt.title("Position x(t)")
plt.legend()
plt.show()

# plt.plot(time, p1_v, label="Particle 1", color="red")
# plt.plot(time, p2_v, label="Particle 2", color="orange")
# plt.xlabel("Time (t)")
# plt.ylabel("v_x(t)")
# plt.title("Velocities v_x(t)")
# plt.legend()
# plt.show()

# plt.plot(time, K_tot, label="K(t)", color="purple")
# plt.plot(time, V_tot, label="V(t)", color="pink")
# plt.plot(time, H_tot, label="H(t)", color="black", linestyle="dashed")
# plt.xlabel("Time (t)")
# plt.ylabel("Energy (eV)")
# plt.title("Energies Over Time")
# plt.legend()
# plt.grid(True)
# plt.show()

# check_stability()

