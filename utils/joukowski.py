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

# ==================== Plotting Multiple Planes ====================
fig = plt.figure(figsize=(24, 15))

# Create subplots for different visualizations
ax1 = plt.subplot(2, 3, 1)  # ζ plane streamlines
ax2 = plt.subplot(2, 3, 2)  # z plane streamlines  
ax3 = plt.subplot(2, 3, 3)  # Potential and stream function contours
ax4 = plt.subplot(2, 3, 4)  # Pressure coefficient distribution
ax5 = plt.subplot(2, 3, 5)  # Cp polar plot
ax6 = plt.subplot(2, 3, 6)  # Velocity magnitude in z plane

# ==================== 1. ζ Plane Streamlines ====================
x_zeta = np.linspace(-2.5, 1.5, 14)
y_zeta = np.linspace(-1.8, 1.8, 20)
X_zeta, Y_zeta = np.meshgrid(x_zeta, y_zeta)
zeta_grid = X_zeta + 1j*Y_zeta

# Calculate velocity in ζ plane (before transformation)
dw_dzeta = U_inf * np.exp(-1j*alpha) - \
           U_inf * np.exp(+1j*alpha) * (R**2 / zeta_grid**2) + \
           1j * Gamma / (2*np.pi*zeta_grid)

u_zeta = np.real(dw_dzeta)
v_zeta = np.imag(dw_dzeta)

ax1.streamplot(X_zeta, Y_zeta, u_zeta, v_zeta,
               density=2, linewidth=1, arrowsize=1, color='C0')
# Draw the original circle
circle_theta = np.linspace(0, 2*np.pi, 100)
circle_x = -b + R * np.cos(circle_theta)
circle_y = R * np.sin(circle_theta)
ax1.plot(circle_x, circle_y, 'k-', lw=3, label='Original Circle')
ax1.set_xlim(-2.5, 1.5)
ax1.set_ylim(-1.8, 1.8)
ax1.set_aspect('equal')
ax1.set_title(f'ζ Plane (Circle) Streamlines\nα = {alpha_deg}°', fontsize=10)
ax1.grid(True, alpha=0.3)
ax1.legend(fontsize=9)

# ==================== 2. z Plane Streamlines (Physical) ====================
# Inverse Joukowski transform function
def inverse_joukowski(z):
    w = z / 2
    discriminant = w**2 - (c/2)**2
    sqrt_term = np.sqrt(discriminant + 0j)  # Handle complex sqrt
    zeta1 = w + sqrt_term
    zeta2 = w - sqrt_term
    # Choose the branch with larger magnitude (exterior to circle)
    mask = np.abs(zeta1) >= np.abs(zeta2)
    return np.where(mask, zeta1, zeta2)

# Create regular grid in physical plane
x_phys_grid = np.linspace(-2.2, 1.5, 25)
y_phys_grid = np.linspace(-1.2, 1.2, 18)
X_phys, Y_phys = np.meshgrid(x_phys_grid, y_phys_grid)
Z_phys = X_phys + 1j*Y_phys

# Calculate corresponding ζ points
zeta_phys = inverse_joukowski(Z_phys)

# Remove points too close to airfoil
min_distance = 0.08
airfoil_complex = x_airfoil + 1j*y_airfoil
distance_to_airfoil = np.min([np.abs(Z_phys - af_point) for af_point in airfoil_complex[::10]], axis=0)
valid_mask = distance_to_airfoil > min_distance

# Calculate velocity in physical plane
vel_z_phys = complex_velocity_z(zeta_phys)
u_phys = np.real(vel_z_phys)
v_phys = np.imag(vel_z_phys)

# Mask out invalid regions
u_phys = np.where(valid_mask, u_phys, 0)
v_phys = np.where(valid_mask, v_phys, 0)

ax2.streamplot(X_phys, Y_phys, u_phys, v_phys,
               density=2.0, linewidth=1, arrowsize=1, color='C1')
ax2.plot(x_airfoil, y_airfoil, 'k-', lw=3, label='Joukowski Airfoil')
ax2.set_xlim(-2.2, 1.5)
ax2.set_ylim(-1.2, 1.2)
ax2.set_aspect('equal')
ax2.set_title(f'z Plane (Physical) Streamlines\nα = {alpha_deg}°', fontsize=10)
ax2.grid(True, alpha=0.3)
ax2.legend(fontsize=9)

# ==================== 3. Potential and Stream Function Contours ====================
# Calculate complex potential and stream function in ζ plane
W_zeta = complex_potential(zeta_grid)
phi_zeta = np.real(W_zeta)  # Velocity potential
psi_zeta = np.imag(W_zeta)  # Stream function

# Contour levels
phi_levels = np.linspace(np.min(phi_zeta), np.max(phi_zeta), 15)
psi_levels = np.linspace(np.min(psi_zeta), np.max(psi_zeta), 20)

ax3.contour(X_zeta, Y_zeta, phi_zeta, levels=phi_levels, colors='red', alpha=0.6, linewidths=1)
ax3.contour(X_zeta, Y_zeta, psi_zeta, levels=psi_levels, colors='blue', alpha=0.6, linewidths=1)
ax3.plot(circle_x, circle_y, 'k-', lw=3)
ax3.set_xlim(-2.5, 1.5)
ax3.set_ylim(-1.8, 1.8)
ax3.set_aspect('equal')
ax3.set_title('Potential (red) & Stream (blue) Lines\nin ζ Plane', fontsize=10)
ax3.grid(True, alpha=0.3)

# ==================== 4. Pressure Coefficient Distribution ====================
chord_pos = np.arctan2(y_airfoil, x_airfoil)
idx = np.argsort(chord_pos)
ax4.plot(x_airfoil[idx], -Cp[idx], 'b-', lw=2, label='Calculated')
ax4.axhline(y=1, color='k', linestyle='--', alpha=0.5, label='Stagnation')
ax4.axhline(y=0, color='k', linestyle='--', alpha=0.5)
ax4.set_xlabel('x/c')
ax4.set_ylabel('-Cp')
ax4.set_title('Pressure Coefficient Distribution', fontsize=10)
ax4.grid(True, alpha=0.3)
ax4.legend(fontsize=9)

# ==================== 5. Cp Polar Plot ====================
ax5.plot(theta*180/np.pi, -Cp, 'r-', lw=2)
ax5.set_xlabel('Angle on circle θ (deg)')
ax5.set_ylabel('-Cp')
ax5.set_title('Cp vs θ on original circle', fontsize=10)
ax5.grid(True, alpha=0.3)

# ==================== 6. Velocity Magnitude in Physical Plane ====================
# Calculate velocity magnitude in physical plane
vel_mag_phys = np.sqrt(u_phys**2 + v_phys**2)
# Mask extreme values for better visualization
vel_mag_clipped = np.clip(vel_mag_phys, 0, 3*U_inf)
vel_mag_clipped = np.where(valid_mask, vel_mag_clipped, np.nan)

contour_levels = np.linspace(0, 2.5*U_inf, 20)
cs = ax6.contourf(X_phys, Y_phys, vel_mag_clipped, levels=contour_levels, 
                  cmap='viridis', alpha=0.8)
cbar = plt.colorbar(cs, ax=ax6, label='|V|/U∞', shrink=0.8)
cbar.ax.tick_params(labelsize=8)
ax6.plot(x_airfoil, y_airfoil, 'k-', lw=2)
ax6.set_xlim(-2.2, 1.5)
ax6.set_ylim(-1.2, 1.2)
ax6.set_aspect('equal')
ax6.set_title('Velocity Magnitude in Physical Plane', fontsize=10)
ax6.grid(True, alpha=0.3)

plt.tight_layout(pad=2.0, h_pad=3.0, w_pad=2.0)
plt.subplots_adjust(hspace=0.3, wspace=0.25)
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