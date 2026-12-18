"""Q4: unit check of the Milky Way bar deceleration (Chiba, Friske & Schoenrich 2021) (V, 1208)."""
KMSKPC_PER_GYR = 1.0227  # 1 km/s/kpc = 1.0227 Gyr^-1
Om = 35.0
for eta in [0.0036, 0.0036 - 0.0011, 0.0036 + 0.0011]:
    Omg = Om*KMSKPC_PER_GYR
    dOm = -eta*Omg**2/KMSKPC_PER_GYR  # in km/s/kpc/Gyr
    print(f"eta={eta:.4f}: dOmega/dt = {dOm:.2f} km/s/kpc/Gyr ; Omega/|dOmega/dt| = {Om/abs(dOm):.1f} Gyr")
sig = 4.5/1.4
print(f"significance of non-zero deceleration (Gaussian): {sig:.1f} sigma")
# if a model brakes k times the observed rate
for k in [0, 0.25, 1, 4]:
    print(f"model braking = {k} x observed -> dOmega/dt = {-4.5*k:.1f} km/s/kpc/Gyr ; tension with -4.5+-1.4: {abs(-4.5*k + 4.5)/1.4:.1f} sigma")
