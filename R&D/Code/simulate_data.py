import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from scipy.optimize import least_squares

def simulate(N0, I0, C0, R0, alpha, beta, lambd, Lambda, mu, delta, epsilon, gamma, months):
    # Time series storage
    N = np.zeros(months + 1)
    I = np.zeros(months + 1)
    C = np.zeros(months + 1)
    R = np.zeros(months + 1)
    
    # Initialize values
    N[0] = N0
    I[0] = I0
    C[0] = C0
    R[0] = R0
    
    # Iterate over time steps
    for t in range(months):
        dN = Lambda - (alpha + lambd) * N[t] + delta * R[t]
        dI = alpha * N[t] - (beta + gamma + lambd) * I[t] 
        dC = beta * I[t] - (mu + epsilon + lambd) * C[t]
        dR = epsilon * C[t] + gamma * I[t] - (delta + lambd) * R[t]
        
        # Update values for the next time step
        N[t + 1] = N[t] + dN
        I[t + 1] = I[t] + dI
        C[t + 1] = C[t] + dC
        R[t + 1] = R[t] + dR
    
    return N, I, C, R

# Initial conditions
N0 = 100000
I0 = 0
C0 = 0
R0 = 0

# Parameters (to be provided by the user)
# alpha_ = 0.035  
# beta_ = 0.0045764
alpha_ = 0.035
beta_ = 0.035
lambd_ = 0.0011815
Lambda_ = 0.1675 
# mu_ = 0.108696   
# delta_ = 0.35  
# epsilon_ = 0.1034
# gamma_ = 0.45  
mu_ = 0.035
delta_ = 0.035
epsilon_ = 0.035
gamma_ = 0.035

# Run simulation
months = 300  # 10 years
N, I, C, R = simulate(N0, I0, C0, R0, alpha_, beta_, lambd_, Lambda_, mu_, delta_, epsilon_, gamma_, months)

# Save data to CSV
data = pd.DataFrame({'Month': np.arange(months + 1), 'N': N, 'I': I, 'C': C, 'R': R})
data.to_csv('population_data.csv', index=False)

# Plot results
time = np.arange(months + 1)
plt.figure(figsize=(10, 6))
plt.plot(time, N, label='N')
plt.plot(time, I, label='I')
plt.plot(time, C, label='C')
plt.plot(time, R, label='R')
plt.xlabel('Time (months)')
plt.ylabel('Population')
plt.title('Population Dynamics over 10 Years')
plt.legend()
plt.grid()
plt.show()

# Add Gaussian noise
noise_std = 1  # Standard deviation of noise
noisy_data = data.copy()
noisy_data[['N', 'I', 'C', 'R']] += np.random.normal(0, noise_std * noisy_data[['N', 'I', 'C', 'R']], noisy_data[['N', 'I', 'C', 'R']].shape)
noisy_data.to_csv('noisy_population_data.csv', index=False)

def residuals(params, data):
    # alpha, beta, lambd, Lambda, mu, delta, epsilon, gamma = params
    alpha, beta, gamma = params
    N, I, C, R = data['N'].values, data['I'].values, data['C'].values, data['R'].values
    
    res = []
    for t in range(len(N) - 1):
        dN = N[t+1] - N[t]
        dI = I[t+1] - I[t]
        dC = C[t+1] - C[t]
        dR = R[t+1] - R[t]
        
        eq1 = dN - (Lambda_ - (alpha + lambd_) * N[t] + delta_ * R[t])
        eq2 = dI - (alpha * N[t] - (beta + gamma + lambd_) * I[t])
        eq3 = dC - (beta * I[t] - (mu_ + epsilon_ + lambd_) * C[t])
        eq4 = dR - (epsilon_ * C[t] + gamma * I[t] - (delta_ + lambd_) * R[t])
        
        res.extend([eq1, eq2, eq3, eq4, dN, dI, dC, dR])
        # res.extend([eq1, eq2, eq3, eq4])
    
    return res


# # Optimize parameters using least squares fitting
# initial_guess = [alpha_, beta_, gamma_]
# result = least_squares(residuals, initial_guess, args=(noisy_data,))
# optimal_params = result.x

# print("Optimal parameters:")
# # print(f"alpha: {optimal_params[0]:.6f}, beta: {optimal_params[1]:.6f}, lambd: {optimal_params[2]:.6f}, ")
# # print(f"Lambda: {optimal_params[3]:.6f}, mu: {optimal_params[4]:.6f}, delta: {optimal_params[5]:.6f}, ")
# # print(f"epsilon: {optimal_params[6]:.6f}, gamma: {optimal_params[7]:.6f}")
# print(f"alpha: {optimal_params[0]:.6f}, beta: {optimal_params[1]:.6f}, gamma: {optimal_params[2]:.6f}")