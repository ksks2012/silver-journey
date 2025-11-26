import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['figure.dpi'] = 120

# ==================== Parameter Settings ====================
c = 1.0          # Joukowski parameter
b = 0.1          # Circle center offset (controls thickness)
R = c + b        # Circle radius (let circle pass through ζ=c)
U_inf = 1.0      # Freestream velocity
alpha_deg = 5.0  # Angle of attack (degree)
alpha = np.deg2rad(alpha_deg)

# Calculate circulation satisfying Kutta condition (theoretical formula)
Gamma = 4 * np.pi * R * U_inf * np.sin(alpha + np.arcsin(b/R))
print(f"Circulation Gamma = {Gamma:.4f}")

# ==================== Joukowski Transform Function ====================
def joukowski(zeta):
    return zeta + c**2 / zeta

# ==================== Complex Potential w(ζ) ====================
# In ζ plane: uniform flow + doublet on cylinder + vortex (circulation)
def complex_potential(zeta):
    return U_inf * np.exp(-1j*alpha) * zeta + \
           U_inf * np.exp(+1j*alpha) * (R**2 / zeta) + \
           1j * Gamma / (2*np.pi) * np.log(zeta)

# Complex velocity dw/dz = (dw/dζ) / (dz/dζ)
def complex_velocity_z(zeta):
    dw_dzeta = U_inf * np.exp(-1j*alpha) - \
               U_inf * np.exp(+1j*alpha) * (R**2 / zeta**2) + \
               1j * Gamma / (2*np.pi*zeta)
    dz_dzeta = 1 - c**2 / zeta**2
    # Avoid division by zero
    mask = np.abs(dz_dzeta) < 1e-12
    dz_dzeta = np.where(mask, 1e-12, dz_dzeta)
    return dw_dzeta / dz_dzeta

# ==================== Generate Airfoil Contour ====================
theta = np.linspace(0, 2*np.pi, 400)
zeta_circle = -b + R * np.exp(1j*theta)     # Points on circle
z_airfoil = joukowski(zeta_circle)
x_airfoil = np.real(z_airfoil)
y_airfoil = np.imag(z_airfoil)

# ==================== Calculate Airfoil Surface Velocity and Cp ====================
V_mag = np.zeros(len(theta))
Cp = np.zeros(len(theta))

for i in range(len(theta)):
    zeta = zeta_circle[i]
    # Cylinder surface velocity (analytical solution)
    V_theta = 2 * U_inf * np.sin(alpha + np.arcsin(b/R) - theta[i])
    # Transform to z plane (Joukowski transform magnifies velocity)
    dz_dzeta = 1 - c**2 / zeta**2
    # Avoid division by zero
    if np.abs(dz_dzeta) < 1e-12:
        dz_dzeta = 1e-12
    V_z = V_theta / np.abs(dz_dzeta)   # |dw/dz| = |dw/dζ| / |dz/dζ|
    V_mag[i] = np.abs(V_z)
    Cp[i] = 1 - (V_mag[i]/U_inf)**2

# ==================== Plotting ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 5))

# 1. Streamline plot
x_start = np.linspace(-2.5, 0.5, 12)
y_start = np.linspace(-1.5, 1.5, 20)
X_start, Y_start = np.meshgrid(x_start, y_start)
zeta_start = X_start + 1j*Y_start
z_start = joukowski(zeta_start)
x0, y0 = np.real(z_start), np.imag(z_start)

ax1.streamplot(X_start, Y_start, 
               np.real(complex_velocity_z(zeta_start)),
               np.imag(complex_velocity_z(zeta_start)),
               density=2, linewidth=1, arrowsize=1)
ax1.plot(x_airfoil, y_airfoil, 'k', lw=2)
ax1.set_xlim(-2, 2); ax1.set_ylim(-1.5, 1.5)
ax1.set_aspect('equal')
ax1.set_title(f'Joukowski Airfoil Streamlines\nα = {alpha_deg}°')

# 2. Pressure coefficient distribution (airfoil surface)
chord_pos = np.arctan2(y_airfoil, x_airfoil)
idx = np.argsort(chord_pos)
ax2.plot(x_airfoil[idx], -Cp[idx], 'b-', lw=2, label='Calculated')
ax2.plot([min(x_airfoil), max(x_airfoil)], [1, 1], 'k--', alpha=0.5)
ax2.plot([min(x_airfoil), max(x_airfoil)], [0, 0], 'k--', alpha=0.5)
ax2.set_xlabel('x/c')
ax2.set_ylabel('-Cp')
ax2.set_title('Pressure Coefficient Distribution')
ax2.grid(True, alpha=0.3)
ax2.legend()

# 3. Cp polar plot (classical method)
ax3.plot(theta*180/np.pi, -Cp, 'r-', lw=2)
ax3.set_xlabel('Angle on circle θ (deg)')
ax3.set_ylabel('-Cp')
ax3.set_title('Cp vs θ on original circle')
ax3.grid(True, alpha=0.3)

plt.tight_layout()
plt.show()

# ==================== Calculate Lift Coefficient ====================
# Theoretical value from thin airfoil theory
CL_theory = 2 * np.pi * (alpha + np.arcsin(b/R))

# Kutta-Joukowski theorem: L = rho * U_inf * Gamma (per unit span)
# CL = L / (0.5 * rho * U_inf^2 * chord)
# For Joukowski airfoil, chord = 4c, so CL = 2*Gamma/(U_inf*chord)
chord = 4 * c  # Approximate chord length for Joukowski airfoil
CL_kutta_joukowski = 2 * Gamma / (U_inf * chord)

# Calculate CL using surface pressure integration
# CL = integral of Cp * n_y ds, where n_y is outward normal y-component
# For parametric representation, ds = |dz/dtheta| dtheta
dz_dtheta = np.gradient(z_airfoil)
ds = np.abs(dz_dtheta)
# Normal vector components (outward)
normal_x = np.imag(dz_dtheta) / ds
normal_y = -np.real(dz_dtheta) / ds

# Remove extreme values that might cause numerical issues
Cp_clipped = np.clip(Cp, -20, 20)
valid_mask = np.isfinite(Cp_clipped) & np.isfinite(normal_y) & np.isfinite(ds)

if np.any(valid_mask):
    # Lift coefficient from pressure integration
    CL_pressure = np.trapezoid(Cp_clipped[valid_mask] * normal_y[valid_mask] * ds[valid_mask]) / chord
else:
    CL_pressure = np.nan

print(f"Theoretical CL (thin airfoil theory) ≈ {CL_theory:.4f}")
print(f"CL from Kutta-Joukowski theorem      = {CL_kutta_joukowski:.4f}")
print(f"CL from pressure integration         = {CL_pressure:.4f}")
print(f"Chord length estimate                = {chord:.4f}")