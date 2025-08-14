import numpy as np
from scipy.optimize import least_squares
from sklearn.linear_model import RANSACRegressor, LinearRegression

# Given data
N_t = np.array([
    417950642, 427149608, 436361801, 445615493, 454779606, 463956344, 473233111, 
    482540305, 491879889, 501237652, 510669298, 520253493, 529727319, 538973038, 
    548226047, 557250128, 566062902, 574698451, 583079198, 591637549, 600383478, 
    609034769, 617557834, 625952834, 634011081, 641725761, 649527205, 657238304, 
    664608905, 671679248, 678442228, 684279793
])

C_t = np.array([
    267570.9611, 271616.9256, 275705.4515, 274073.7991, 274981.2206, 276387.2458, 
    280624.3342, 285187.9922, 288223.1846, 289514.1671, 287303.8003, 284719.1063, 
    284942.0885, 280450.8179, 275683.6136, 278318.5388, 284330.1878, 290674.5076, 
    301063.372, 307776.3671, 317721.5889, 323939.5645, 343266.5688, 371189.4989, 
    382129.7507, 400080.6667, 419826.9115, 441820.9205, 445036.5927, 448512.6828, 
    468693.7574, 480648.9059
])

# Constants
lam = 0.014178  
epsilon = 0.1034
mu = 0.108696
delta = 0.35

num_years = len(C_t) - 1  

# Compute R_t and I_t
R_t = np.zeros(num_years + 1)
I_t = np.zeros(num_years + 1)

for t in range(num_years + 1):
    R_t[t] = (9 * N_t[t] + 24 * C_t[t]) / 119
    I_t[t] = (10 * N_t[t] - 13 * C_t[t]) / 119

# Prepare data for RANSAC
X_data = []
y_data = []

for t in range(num_years):
    Nt = N_t[t]
    Rt = R_t[t]
    Rt1 = R_t[t + 1]
    Ct = C_t[t]
    Ct1 = C_t[t + 1]
    It = I_t[t]
    It1 = I_t[t + 1]

    # Independent variables
    X_data.append([Nt, Ct, Rt, It, Rt1, Ct1, It1])

    # Dependent variables (derived from the equations)
    eq1 = 2 * Nt - (2 + lam + mu - 1) * Ct - (2 + delta + lam - 1) * Rt \
          - (2 + lam - 1) * It - (2 * It1 + Rt1 + Ct1)

    y_data.append(eq1)

# Convert to numpy arrays
X_data = np.array(X_data)
y_data = np.array(y_data)

# Create RANSAC model with Linear Regression
from sklearn.linear_model import Lasso

ransac = RANSACRegressor(
    estimator=Lasso(alpha=0.001, positive=True),  # Force positive values
    min_samples=15,  
    max_trials=100,  
    residual_threshold=1e5,  
    random_state=42
)


# Fit the model
ransac.fit(X_data, y_data)

# Extract coefficients (alpha, beta, gamma)
alpha, beta, gamma, _, _, _, _ = ransac.estimator_.coef_

# Print estimated parameters
print("Fitted parameters using RANSAC:")
print(f"Alpha: {alpha:.6f}")
print(f"Beta: {beta:.6f}")
print(f"Gamma: {gamma:.6f}")
print(f"Delta: {delta:.4f}")
print(f"Epsilon: {epsilon:.4f}")
print(f"Mu: {mu:.4f}")
print(f"Lam (hardcoded): {lam:.4f}")

# Number of inliers
print(f"Number of inliers: {ransac.inlier_mask_.sum()} out of {len(y_data)}")
