import numpy as np
from scipy.optimize import least_squares

# Data for total female population by year (N_t)
N_t = np.array([
    417950642, 427149608, 436361801, 445615493, 454779606, 463956344, 473233111, 
    482540305, 491879889, 501237652, 510669298, 520253493, 529727319, 538973038, 
    548226047, 557250128, 566062902, 574698451, 583079198, 591637549, 600383478, 
    609034769, 617557834, 625952834, 634011081, 641725761, 649527205, 657238304, 
    664608905, 671679248, 678442228, 684279793
])

# Data for prevalence of HPV cancer by year (C_t)
C_t = np.array([
    267570.9611, 271616.9256, 275705.4515, 274073.7991, 274981.2206, 276387.2458, 
    280624.3342, 285187.9922, 288223.1846, 289514.1671, 287303.8003, 284719.1063, 
    284942.0885, 280450.8179, 275683.6136, 278318.5388, 284330.1878, 290674.5076, 
    301063.372, 307776.3671, 317721.5889, 323939.5645, 343266.5688, 371189.4989, 
    382129.7507, 400080.6667, 419826.9115, 441820.9205, 445036.5927, 448512.6828, 
    468693.7574, 480648.9059
])

lam = 0.014178  # Hardcoded value of lambda per 1,000 female adults
epsilon = 0.1034
mu = 0.108696
delta = 0.35

# Initialize parameters and variables
num_years = len(C_t) - 1  # 1991-2021 corresponds to 31 years
R_t = np.zeros(num_years + 1)
I_t = np.zeros(num_years + 1)

# Update R_t and I_t definitions
for t in range(num_years + 1):
    R_t[t] = (9 * N_t[t] + 24 * C_t[t]) / 119
    I_t[t] = (10 * N_t[t] - 13 * C_t[t]) / 119

# Define residuals function
def residuals(params):
    alpha, beta, gamma= params
    
    res = []

    for t in range(num_years):
        Nt = N_t[t]
        Rt = R_t[t]
        Rt1 = R_t[t + 1]
        Ct = C_t[t]
        Ct1 = C_t[t + 1]
        It = I_t[t]
        It1 = I_t[t + 1]

        eq1 = 2 * alpha * Nt - (2 * alpha + lam + mu - 1) * Ct - (2 * alpha + delta + lam - 1) * Rt \
              - (2 * alpha + beta + gamma + 2 * lam - 1) * It - (2 * It1 + Rt1 + Ct1)

        eq2 = It1 - alpha * Nt + (alpha + beta + 2 * gamma + lam - 1) * It + (alpha + epsilon) * Ct - Rt1 \
              - (lam + delta - alpha - 1) * Rt

        eq3 = It1 + (alpha + 2* beta + gamma + lam - 1) * It - alpha * (Nt - Rt) - Ct1 - (lam + mu + epsilon - alpha - 1) * Ct

        eq4 = Ct1 + (lam + mu + 2 * epsilon - 1) * Ct - Rt1 - (lam + delta - 1) * Rt - (beta - gamma) * It

        eq5 = 2 * Rt1 - It1 + Ct1 - alpha * Nt + Rt * (alpha + 2 * lam + 2 * delta - 2) - It * (gamma - alpha - lam + 1) \
              - Ct * (epsilon - alpha - lam - mu + 1)

        res.extend([eq1, eq2, eq3, eq4, eq5])

    return res

# Initial guesses for the parameters
initial_guess = [0.0052, 0.0045764, 0.45]

bounds = (np.zeros(3), np.ones(3))

# Solve the system of equations
# solution = least_squares(residuals, initial_guess)
solution = least_squares(residuals, initial_guess, bounds=bounds)

# Extract the parameter values
alpha, beta, gamma= solution.x

# Print the results
print("Fitted parameters:")
print(f"Alpha: {alpha:.4f}")
print(f"Beta: {beta:.4f}")
print(f"Gamma: {gamma:.4f}")
print(f"Delta: {delta:.4f}")
print(f"Epsilon: {epsilon:.4f}")
print(f"Mu: {mu:.4f}")
print(f"Lam (hardcoded): {0.014178:.4f}")
