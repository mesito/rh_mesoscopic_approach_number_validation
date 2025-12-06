#!/usr/bin/env python3
"""
CORRECTED GUE Simulation for BGMH Validation
=============================================

Uses same methodology as working greens_honest_test.py
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import pandas as pd
from numpy.fft import fft, ifft, fftfreq

# Set random seed
np.random.seed(42)

print("="*80)
print("CORRECTED GUE SIMULATION FOR BGMH VALIDATION")
print("="*80)
print()

# =============================================================================
# GUE LEVEL GENERATION
# =============================================================================

def gue_spacing_distribution(s):
    """Wigner-Dyson distribution"""
    return (32.0 / np.pi**2) * s**2 * np.exp(-4.0 * s**2 / np.pi)

def generate_gue_spacings(n_levels):
    """Generate GUE spacings via rejection sampling"""
    spacings = []
    max_pdf = gue_spacing_distribution(1.0)
    
    while len(spacings) < n_levels:
        s_propose = np.random.exponential(scale=1.0)
        u = np.random.uniform(0, max_pdf)
        if u <= gue_spacing_distribution(s_propose):
            spacings.append(s_propose)
    
    spacings = np.array(spacings)
    spacings = spacings / np.mean(spacings)  # Normalize
    
    return spacings

def generate_gue_levels(n_levels, center=0, mean_spacing=1.0):
    """Generate GUE eigenvalues"""
    spacings = generate_gue_spacings(n_levels)
    spacings = spacings * mean_spacing
    
    levels = np.cumsum(spacings)
    levels = levels - np.mean(levels) + center
    
    return levels

# =============================================================================
# PRIME RESONANCES
# =============================================================================

def generate_primes(n_primes):
    """Generate first n primes"""
    def is_prime(n):
        if n < 2:
            return False
        for i in range(2, int(n**0.5) + 1):
            if n % i == 0:
                return False
        return True
    
    primes = []
    n = 2
    while len(primes) < n_primes:
        if is_prime(n):
            primes.append(n)
        n += 1
    
    return np.array(primes)

def generate_prime_signal_coefficients(n_values, T, n_primes=50):
    """
    Generate Fourier coefficients with prime phase structure
    
    f̂_n = Σ_p p^{-1/2} exp(i·n·log(p)) / sqrt(log(p))
    """
    primes = generate_primes(n_primes)
    
    f_hat = np.zeros(len(n_values), dtype=complex)
    
    for i, n in enumerate(n_values):
        for p in primes:
            phase = n * np.log(p)
            amplitude = 1.0 / (np.sqrt(p) * np.sqrt(np.log(p)))
            f_hat[i] += amplitude * np.exp(1j * phase)
    
    # Normalize
    f_hat = f_hat / np.linalg.norm(f_hat) * np.sqrt(len(n_values))
    
    return f_hat

# =============================================================================
# SIGNAL GENERATION (USING WORKING CODE METHODOLOGY)
# =============================================================================

def construct_signal_gaussian(M, N_samples, T_period):
    """Model 1: Gaussian random noise"""
    M = int(M)  # Ensure integer
    dt = T_period / N_samples
    t = np.linspace(0, T_period, N_samples, endpoint=False)
    
    M_half = M // 2
    
    # Generate random Fourier coefficients for high-half band
    f_hat = np.zeros(N_samples, dtype=complex)
    
    for n in range(M_half + 1, M + 1):
        if n < N_samples // 2:
            f_hat[n] = (np.random.randn() + 1j * np.random.randn()) / np.sqrt(2)
    
    for n in range(-M, -M_half):
        idx = N_samples + n
        if idx < N_samples and n != 0:
            f_hat[idx] = (np.random.randn() + 1j * np.random.randn()) / np.sqrt(2)
    
    # Time domain signal
    f = ifft(f_hat) * N_samples
    
    return t, f, dt

def construct_signal_gue(M, N_samples, T_period):
    """Model 2: GUE-distributed frequencies"""
    M = int(M)  # Ensure integer
    dt = T_period / N_samples
    t = np.linspace(0, T_period, N_samples, endpoint=False)
    
    M_half = M // 2
    M_center = (M + M_half) / 2
    mean_spacing = (M - M_half) / ((M - M_half) * 0.8)  # ~80% fill
    
    # Generate GUE levels
    n_levels = int((M - M_half) * 0.8)
    gue_n_values = generate_gue_levels(n_levels, center=M_center, 
                                      mean_spacing=mean_spacing)
    
    # Round to integers
    gue_n_values = np.round(gue_n_values).astype(int)
    gue_n_values = gue_n_values[(gue_n_values > M_half) & (gue_n_values <= M)]
    gue_n_values = np.unique(gue_n_values)  # Remove duplicates
    
    f_hat = np.zeros(N_samples, dtype=complex)
    
    for n in gue_n_values:
        if n < N_samples // 2:
            phase = np.random.uniform(0, 2*np.pi)
            f_hat[n] = np.exp(1j * phase)
            
            # Add negative frequency for reality
            if -n != 0:
                idx = N_samples - n
                if idx < N_samples:
                    f_hat[idx] = np.conj(f_hat[n])
    
    # Time domain
    f = ifft(f_hat) * N_samples
    
    return t, f, dt

def construct_signal_prime(M, N_samples, T_period, T):
    """Model 3: Prime resonance signal"""
    M = int(M)  # Ensure integer
    dt = T_period / N_samples
    t = np.linspace(0, T_period, N_samples, endpoint=False)
    
    M_half = M // 2
    
    # Get frequencies in band
    n_values_pos = np.arange(M_half + 1, M + 1)
    
    # Generate prime-structured coefficients
    prime_coeffs = generate_prime_signal_coefficients(n_values_pos, T, n_primes=30)
    
    f_hat = np.zeros(N_samples, dtype=complex)
    
    for i, n in enumerate(n_values_pos):
        if n < N_samples // 2:
            f_hat[n] = prime_coeffs[i]
            
            # Negative frequency
            idx = N_samples - n
            if idx < N_samples:
                f_hat[idx] = np.conj(prime_coeffs[i])
    
    # Time domain
    f = ifft(f_hat) * N_samples
    
    return t, f, dt

def construct_signal_combined(M, N_samples, T_period, T):
    """Model 4: Combined GUE + Prime"""
    M = int(M)  # Ensure integer
    dt = T_period / N_samples
    t = np.linspace(0, T_period, N_samples, endpoint=False)
    
    # Get GUE signal
    _, f_gue, _ = construct_signal_gue(M, N_samples, T_period)
    
    # Get prime signal
    _, f_prime, _ = construct_signal_prime(M, N_samples, T_period, T)
    
    # Combine: 60% GUE, 40% prime
    f = 0.6 * f_gue + 0.4 * f_prime
    
    return t, f, dt

# =============================================================================
# ENERGY AND DERIVATIVE COMPUTATION (FROM WORKING CODE)
# =============================================================================

def compute_energy(g, dt):
    """Energy ∫|g|² dt"""
    return np.trapz(np.abs(g)**2, dx=dt)

def compute_derivative(g, dt):
    """Spectral derivative"""
    N = len(g)
    g_hat = fft(g) / N
    freqs = fftfreq(N, dt)
    dg_hat = 2j * np.pi * freqs * g_hat
    dg = ifft(dg_hat) * N
    return dg

def solve_differential_equation(f, M, N_samples, dt):
    """
    Solve -∂²_t Ψ = f
    
    In Fourier: Ψ̂_n = f̂_n / (2πn)²
    """
    M = int(M)  # Ensure integer
    f_hat = fft(f) / N_samples
    freqs = fftfreq(N_samples, dt)
    
    Psi_hat = np.zeros(N_samples, dtype=complex)
    
    M_half = M // 2
    for i, freq in enumerate(freqs):
        n = int(round(freq / (1.0 / (N_samples * dt))))
        if abs(n) > M_half and abs(n) <= M:
            if freq != 0:
                Psi_hat[i] = f_hat[i] / (2 * np.pi * freq)**2
    
    Psi = ifft(Psi_hat) * N_samples
    return Psi

# =============================================================================
# TEST BGMH FOR EACH MODEL
# =============================================================================

def test_bgmh_model(signal_constructor, h, M, T, N_samples=1024, n_trials=40):
    """Test BGMH for a given signal model"""
    T_period = 2 * h  # CRITICAL: Use same period as working code!
    
    ratios = []
    
    for trial in range(n_trials):
        # Generate signal
        if 'T' in signal_constructor.__code__.co_varnames:
            t, f, dt = signal_constructor(M, N_samples, T_period, T)
        else:
            t, f, dt = signal_constructor(M, N_samples, T_period)
        
        # Compute energies using working methodology
        E_f = compute_energy(f, dt)
        
        # Solve PDE
        Psi = solve_differential_equation(f, M, N_samples, dt)
        
        # Derivative
        dPsi = compute_derivative(Psi, dt)
        
        # Energy of derivative
        E_dPsi = compute_energy(dPsi, dt)
        
        # Ratio
        R = E_dPsi / E_f if E_f > 1e-10 else 0
        
        # Normalized
        ratio_normalized = R / (h**2 / M**2)
        
        ratios.append(ratio_normalized)
    
    ratios = np.array(ratios)
    
    return np.mean(ratios), np.std(ratios), ratios

# =============================================================================
# RUN TESTS
# =============================================================================

print("Running corrected GUE validation...")
print()

# Test cases (T-linked)
test_cases = [
    {"T": 1e4, "h": 0.1086, "M": 9.21},
    {"T": 1e10, "h": 0.0434, "M": 23.03},
    {"T": 1e15, "h": 0.0290, "M": 34.54},
]

models = [
    ("Gaussian", construct_signal_gaussian),
    ("GUE", construct_signal_gue),
    ("Prime", construct_signal_prime),
    ("Combined", construct_signal_combined),
]

results = []

N_samples = 1024

for case in test_cases:
    T = case["T"]
    h = case["h"]
    M = case["M"]
    
    print(f"Testing T = {T:.0e}, h = {h:.4f}, M = {M:.2f}")
    print(f"  h²/M² = {h**2/M**2:.3e}")
    print()
    
    for model_name, signal_func in models:
        mean, std, all_r = test_bgmh_model(signal_func, h, M, T, 
                                           N_samples=N_samples, n_trials=40)
        
        results.append({
            "T": T,
            "Model": model_name,
            "Mean": mean,
            "Std": std,
            "Min": np.min(all_r),
            "Max": np.max(all_r),
        })
        
        print(f"  {model_name:15s}: {mean:.3f} ± {std:.3f}")
    
    print()

# =============================================================================
# ANALYSIS
# =============================================================================

df = pd.DataFrame(results)

print("="*80)
print("COMPARISON WITH BASELINE (GAUSSIAN)")
print("="*80)
print()

gaussian_data = df[df["Model"] == "Gaussian"]
gaussian_mean = gaussian_data["Mean"].mean()

for model in ["GUE", "Prime", "Combined"]:
    model_data = df[df["Model"] == model]
    model_mean = model_data["Mean"].mean()
    
    # Statistical test
    gauss_values = gaussian_data["Mean"].values
    model_values = model_data["Mean"].values
    
    t_stat, p_val = stats.ttest_ind(gauss_values, model_values)
    
    diff = model_mean - gaussian_mean
    rel_diff = (diff / gaussian_mean) * 100
    
    print(f"{model:15s}")
    print(f"  Mean:       {model_mean:.3f}")
    print(f"  Difference: {diff:+.3f} ({rel_diff:+.1f}%)")
    print(f"  p-value:    {p_val:.3f}")
    
    if p_val < 0.05:
        print(f"  ⚠️  SIGNIFICANT DIFFERENCE")
    else:
        print(f"  ✓  No significant difference")
    
    print()

# =============================================================================
# VERDICT
# =============================================================================

print("="*80)
print("FINAL VERDICT")
print("="*80)
print()

combined_data = df[df["Model"] == "Combined"]
combined_mean = combined_data["Mean"].mean()
combined_max = combined_data["Mean"].max()

print(f"Gaussian baseline:  C_op = {gaussian_mean:.3f}")
print(f"Combined (mean):    C_op = {combined_mean:.3f}")
print(f"Combined (max):     C_op = {combined_max:.3f}")
print()

degradation = (combined_mean - gaussian_mean) / gaussian_mean * 100
print(f"Degradation: {degradation:+.1f}%")
print()

# Determine status
if combined_max < 0.22:
    status = "🟢 ROBUST"
    confidence = "75-85%"
    verdict = "BGMH survives arithmetic structure"
elif combined_max < 0.30:
    status = "🟡 MODERATE RISK"
    confidence = "60-70%"
    verdict = "BGMH shows moderate degradation"
else:
    status = "🔴 HIGH RISK"
    confidence = "30-50%"
    verdict = "BGMH fails under arithmetic structure"

print(f"{status}")
print(f"Revised confidence: {confidence}")
print(f"Verdict: {verdict}")
print()

# Save results
df.to_csv('/mnt/user-data/outputs/gue_validation_corrected.csv', index=False)
print("Saved: gue_validation_corrected.csv")

print("="*80)
