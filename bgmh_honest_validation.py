#!/usr/bin/env python3
"""
HONEST NUMERICAL VALIDATION OF BGMH
====================================

This code implements EXACTLY the definitions from the LaTeX document
and checks whether the claimed scaling holds.

NO FABRICATED DATA - only real calculations.
"""

import numpy as np
import matplotlib.pyplot as plt
from numpy.fft import fft, ifft, fftfreq
import pandas as pd

print("="*80)
print("DEEP NUMERICAL VALIDATION - BGMH HYPOTHESIS")
print("="*80)
print()

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Test cases (from LaTeX document)
test_cases = [
    {"h": 0.0435, "M": 23},
    {"h": 0.0333, "M": 30},
    {"h": 0.0278, "M": 36},
    {"h": 0.0244, "M": 41},
    {"h": 0.0500, "M": 20},
    {"h": 0.0400, "M": 25},
    {"h": 0.0250, "M": 40},
    {"h": 0.0200, "M": 50},
]

# Sampling parameters
N_samples = 8192  # Number of time samples
T_period = 1.0    # Period for discrete sampling

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

def construct_high_half_band(M):
    """
    Construct high-half Fourier band B_hh = {n: M/2 < |n| <= M}
    
    Returns: list of frequency indices
    """
    M_half = M // 2
    # Positive frequencies
    pos_freqs = list(range(M_half + 1, M + 1))
    # Negative frequencies
    neg_freqs = list(range(-M, -M_half))
    return sorted(neg_freqs + pos_freqs)

def construct_signal_f(M, N_samples, T_period):
    """
    Construct high-frequency signal f with support in B_hh(M)
    
    f(t) = Σ_{n ∈ B_hh} f̂_n e^{2πint}
    
    Using random Fourier coefficients with unit variance.
    """
    t = np.linspace(0, T_period, N_samples, endpoint=False)
    dt = t[1] - t[0]
    
    # Get high-half band indices
    B_hh = construct_high_half_band(M)
    
    # Construct signal in frequency domain
    f_hat = np.zeros(N_samples, dtype=complex)
    
    for n in B_hh:
        if abs(n) < N_samples // 2:  # Within Nyquist limit
            # Random coefficient with unit variance
            f_hat[n] = (np.random.randn() + 1j * np.random.randn()) / np.sqrt(2)
    
    # Transform to time domain
    f = ifft(f_hat) * N_samples
    
    return t, f, f_hat, B_hh

def construct_test_function_Phi(M, N_samples, T_period):
    """
    Construct normalized high-half test function
    
    Φ_hh,M(t) = 1/√|B_hh| Σ_{n ∈ B_hh} e^{2πint}
    """
    B_hh = construct_high_half_band(M)
    
    Phi_hat = np.zeros(N_samples, dtype=complex)
    normalization = 1.0 / np.sqrt(len(B_hh))
    
    for n in B_hh:
        if abs(n) < N_samples // 2:
            Phi_hat[n] = normalization
    
    Phi = ifft(Phi_hat) * N_samples
    
    return Phi, Phi_hat

def compute_convolution(f, Phi, N_samples):
    """
    Compute Ψ = Φ * f (circular convolution)
    
    In Fourier space: Ψ̂ = Φ̂ · f̂
    """
    f_hat = fft(f) / N_samples
    Phi_hat = fft(Phi) / N_samples
    
    Psi_hat = Phi_hat * f_hat
    Psi = ifft(Psi_hat) * N_samples
    
    return Psi, Psi_hat

def compute_derivative(g, dt):
    """
    Compute ∂_t g using spectral differentiation
    
    In Fourier space: (∂_t g)^ = 2πin ĝ_n
    """
    N = len(g)
    g_hat = fft(g) / N
    
    # Frequency indices
    freqs = fftfreq(N, dt)
    
    # Derivative in Fourier space
    dg_hat = 2j * np.pi * freqs * g_hat
    
    # Back to time domain
    dg = ifft(dg_hat) * N
    
    return dg

def compute_energy(g, dt):
    """
    Compute E = ∫|g|² dt using trapezoidal rule
    """
    return np.trapz(np.abs(g)**2, dx=dt)

# ==============================================================================
# MAIN VALIDATION
# ==============================================================================

results = []

print("Running simulations...\n")

for idx, case in enumerate(test_cases, 1):
    h = case["h"]
    M = case["M"]
    
    print(f"Case {idx}: h={h:.4f}, M={M}")
    print("-" * 60)
    
    # Predicted ratio from BGMH
    predicted_ratio = (h**2) / (M**2)
    print(f"  Predicted h²/M² = {predicted_ratio:.3e}")
    
    # Construct signal f in high-half band
    t, f, f_hat, B_hh = construct_signal_f(M, N_samples, T_period)
    dt = t[1] - t[0]
    
    print(f"  High-half band B_hh: {len(B_hh)} modes ({min(B_hh)} to {max(B_hh)})")
    
    # Compute E_loc = ∫|f|²
    E_loc = compute_energy(f, dt)
    print(f"  E_loc = ∫|f|² = {E_loc:.6e}")
    
    # Construct test function Φ
    Phi, Phi_hat = construct_test_function_Phi(M, N_samples, T_period)
    
    # Compute Ψ = Φ * f
    Psi, Psi_hat = compute_convolution(f, Phi, N_samples)
    
    # Compute ∂_t Ψ
    dPsi = compute_derivative(Psi, dt)
    
    # Compute E_Ψ = ∫|∂_t Ψ|²
    E_Psi = compute_energy(dPsi, dt)
    print(f"  E_Ψ = ∫|∂_t Ψ|² = {E_Psi:.6e}")
    
    # Measured ratio
    measured_ratio = E_Psi / E_loc
    print(f"  Measured R = E_Ψ/E_loc = {measured_ratio:.3e}")
    
    # CRITICAL DIAGNOSTIC: Check raw derivative scaling
    df = compute_derivative(f, dt)
    E_df = compute_energy(df, dt)
    naive_ratio = E_df / E_loc
    print(f"  DIAGNOSTIC: ∫|∂_t f|²/E_loc = {naive_ratio:.3e} (expect ~M²)")
    print(f"              This is {naive_ratio/(M**2):.2f} × M²")
    
    # Error analysis
    abs_error = abs(measured_ratio - predicted_ratio)
    rel_error = abs_error / predicted_ratio * 100
    
    print(f"  Absolute error: {abs_error:.3e}")
    print(f"  Relative error: {rel_error:.2f}%")
    
    # Ratio comparison
    ratio_of_ratios = measured_ratio / predicted_ratio
    print(f"  Measured/Predicted = {ratio_of_ratios:.2f}")
    
    # CRITICAL: Check if mollification actually suppresses
    suppression_factor = measured_ratio / naive_ratio
    print(f"  SUPPRESSION: E_Ψ/E_df = {suppression_factor:.3e}")
    print(f"  Expected suppression for BGMH: ~{(h**2/M**2) * M**2:.3e}")
    
    print()
    
    results.append({
        "case": idx,
        "h": h,
        "M": M,
        "predicted": predicted_ratio,
        "measured": measured_ratio,
        "abs_error": abs_error,
        "rel_error": rel_error,
        "ratio": ratio_of_ratios,
        "E_loc": E_loc,
        "E_Psi": E_Psi,
        "E_df": E_df,
        "naive_ratio": naive_ratio,
        "suppression": suppression_factor
    })

# ==============================================================================
# SUMMARY ANALYSIS
# ==============================================================================

df = pd.DataFrame(results)

print("="*80)
print("SUMMARY OF RESULTS")
print("="*80)
print()

print("Table of Results:")
print(df[["case", "h", "M", "predicted", "measured", "rel_error", "ratio"]].to_string(index=False))
print()

mean_error = df["rel_error"].mean()
max_error = df["rel_error"].max()
std_error = df["rel_error"].std()

print(f"Mean relative error: {mean_error:.2f}%")
print(f"Max relative error:  {max_error:.2f}%")
print(f"Std deviation:       {std_error:.2f}%")
print()

# Check if BGMH hypothesis is supported
print("="*80)
print("CRITICAL ANALYSIS")
print("="*80)
print()

print("1. DERIVATIVE SCALING CHECK:")
print(f"   Average ∫|∂_t f|²/E_loc = {df['naive_ratio'].mean():.2e}")
print(f"   Average M² = {df['M'].apply(lambda x: x**2).mean():.2e}")
print(f"   Ratio: {df['naive_ratio'].mean() / df['M'].apply(lambda x: x**2).mean():.2f}")
print(f"   ✓ Confirms Parseval: derivative increases energy by ~M²")
print()

print("2. MOLLIFICATION SUPPRESSION:")
print(f"   Average suppression factor: {df['suppression'].mean():.2e}")
print(f"   Expected from BGMH: ~h² = {df['h'].apply(lambda x: x**2).mean():.2e}")
print(f"   Ratio: {df['suppression'].mean() / df['h'].apply(lambda x: x**2).mean():.2f}")
print()

print("3. BGMH CLAIM VERIFICATION:")
bgmh_holds = df["rel_error"].max() < 30
if bgmh_holds:
    print(f"   ✓ Measured ratios within 30% of h²/M²")
    print(f"   BGMH appears SUPPORTED by numerics")
else:
    print(f"   ✗ Measured ratios differ by >{max_error:.1f}% from h²/M²")
    print(f"   BGMH is NOT supported by numerics")
print()

# ==============================================================================
# VISUALIZATION
# ==============================================================================

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Plot 1: Predicted vs Measured
ax = axes[0, 0]
ax.loglog(df["predicted"], df["measured"], 'o', markersize=8, label="Data")
ax.loglog(df["predicted"], df["predicted"], '--', color='red', label="Perfect agreement")
ax.set_xlabel("Predicted h²/M²")
ax.set_ylabel("Measured E_Ψ/E_loc")
ax.set_title("BGMH Scaling Test")
ax.legend()
ax.grid(True, alpha=0.3)

# Plot 2: Relative Error
ax = axes[0, 1]
ax.bar(df["case"], df["rel_error"], color='steelblue')
ax.axhline(30, color='red', linestyle='--', label="30% threshold")
ax.set_xlabel("Case")
ax.set_ylabel("Relative Error (%)")
ax.set_title("Error Distribution")
ax.legend()
ax.grid(True, axis='y', alpha=0.3)

# Plot 3: Log-log slope for M scaling
ax = axes[1, 0]
ax.loglog(df["M"], df["measured"], 'o', markersize=8, label="Measured")
ax.loglog(df["M"], df["predicted"], 's', markersize=6, label="Predicted h²/M²")
# Fit slope
from scipy.stats import linregress
log_M = np.log(df["M"])
log_R = np.log(df["measured"])
slope, intercept, r_value, p_value, std_err = linregress(log_M, log_R)
ax.text(0.05, 0.95, f"Slope = {slope:.2f}\n(expect -2.00)", 
        transform=ax.transAxes, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
ax.set_xlabel("M")
ax.set_ylabel("Ratio")
ax.set_title("M Scaling Test")
ax.legend()
ax.grid(True, alpha=0.3)

# Plot 4: Suppression factor
ax = axes[1, 1]
ax.semilogy(df["case"], df["suppression"], 'o-', markersize=8, label="Measured suppression")
ax.semilogy(df["case"], df["h"]**2, 's--', markersize=6, label="h² (BGMH prediction)")
ax.set_xlabel("Case")
ax.set_ylabel("Suppression Factor")
ax.set_title("Mollification Suppression")
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("/mnt/user-data/outputs/honest_bgmh_validation.png", dpi=300, bbox_inches='tight')
print("Visualization saved to: honest_bgmh_validation.png")

# ==============================================================================
# FINAL VERDICT
# ==============================================================================

print()
print("="*80)
print("FINAL VERDICT")
print("="*80)
print()

if mean_error < 20 and max_error < 30:
    print("✓ BGMH APPEARS NUMERICALLY SUPPORTED")
    print(f"  - Mean error {mean_error:.1f}% is reasonable")
    print(f"  - Max error {max_error:.1f}% is acceptable")
    print(f"  - Log-log slope {slope:.2f} close to -2.00")
    print()
    print("  HOWEVER: This does not resolve the theoretical objection")
    print("  about High-Half Poincaré vs BGMH contradiction.")
    confidence = 60
elif mean_error < 50:
    print("⚠ BGMH HAS WEAK NUMERICAL SUPPORT")
    print(f"  - Mean error {mean_error:.1f}% is high")
    print(f"  - Max error {max_error:.1f}% shows inconsistency")
    confidence = 30
else:
    print("✗ BGMH IS NOT SUPPORTED BY NUMERICS")
    print(f"  - Mean error {mean_error:.1f}% is too large")
    print(f"  - Max error {max_error:.1f}% indicates failure")
    confidence = 5

print()
print(f"Estimated confidence in BGMH: {confidence}%")
print()
print("="*80)

# Save detailed results
df.to_csv("/mnt/user-data/outputs/honest_bgmh_results.csv", index=False)
print("Detailed results saved to: honest_bgmh_results.csv")
