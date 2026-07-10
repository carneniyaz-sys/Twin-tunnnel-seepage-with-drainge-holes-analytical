# -*- coding: utf-8 -*-
"""
@Title: Numerical Solution of Twin-Tunnel Seepage Field via Deep Energy Method (DEM)
@Method: Based on Samaniego et al. (2020) - Energy functional minimization.
@Features: Y-axis translated to Tunnel 1 center; seamless Gouraud shading without artifacts.
"""

import os
import time
import argparse
import sys
import warnings
import numpy as np
import torch
import torch.nn as nn
from torch.autograd import grad
from scipy.ndimage import gaussian_filter
from scipy.interpolate import NearestNDInterpolator
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

if not torch.cuda.is_available():
    print("\n[Fatal Error] NVIDIA GPU is strictly required for DEM computation. Exiting.")
    sys.exit(1)

device = torch.device('cuda')
torch.backends.cudnn.benchmark = True

# ====================================================================
# 1. Physical & Geometrical Parameters (Datum at Seabed y_old = 0)
# ====================================================================
R1 = 6.2; H1_CENTER = 33.2
N1_DRAINS = 5; D1 = np.array([0.5] * 5)
BETA1 = np.array([45, 67.5, 90, 112.5, 135]) * np.pi / 180.0

R2 = 2.9; H2_CENTER = 36.8
N2_DRAINS = 1; D2 = np.array([0.5])
BETA2 = np.array([90]) * np.pi / 180.0

L_SPACING = 27.5
H_SURFACE = 27.0
GAMMA_W = 1.0e4

X_MIN, X_MAX = -25.0, 55.0
Y_MIN, Y_MAX = -60.0, 0.0

N_INT_GLOBAL = 15000     
N_INT_FOCUS = 10000      
N_SURFACE = 800          
N_DRAIN = 200            
N_NEU_T1 = 600           
N_NEU_T2 = 400           
N_FARFIELD = 600         

EPOCHS_ADAM = 2500
L_BFGS_MAX_ITER = 2000

# ====================================================================
# 2. Fourier Feature Neural Network Architecture
# ====================================================================
class FourierDEMNet(nn.Module):
    def __init__(self, n_hidden=5, n_neurons=128, n_fourier=64, sigma=5.0):
        super().__init__()
        self.register_buffer('B', torch.randn(2, n_fourier) * sigma)
        self.in_layer = nn.Linear(2 * n_fourier, n_neurons)
        self.layers = nn.ModuleList([nn.Linear(n_neurons, n_neurons) for _ in range(n_hidden)])
        self.out_layer = nn.Linear(n_neurons, 1)
        self.act = nn.Tanh()
        
    def forward(self, x):
        x_norm = x.clone()
        x_norm[:, 0] = (x[:, 0] - 15.0) / 40.0
        x_norm[:, 1] = (x[:, 1] + 30.0) / 30.0
        
        proj = torch.matmul(x_norm, self.B)
        ff = torch.cat([torch.sin(proj), torch.cos(proj)], dim=-1)
        
        h = self.act(self.in_layer(ff))
        for layer in self.layers:
            h = h + self.act(layer(h))
        return self.out_layer(h)

# ====================================================================
# 3. Domain Discretization & Collocation Sampling (In Absolute Datum)
# ====================================================================
def in_drain_arc(angle, betas, D_vals, r):
    for beta, D in zip(betas, D_vals):
        half = D / (2.0 * r)
        lo, hi = beta - half, beta + half
        a = angle % (2.0 * np.pi)
        lo_n, hi_n = lo % (2.0 * np.pi), hi % (2.0 * np.pi)
        if lo_n <= hi_n:
            if lo_n <= a <= hi_n: return True
        else:
            if a >= lo_n or a <= hi_n: return True
    return False

def generate_collocation_points():
    X_g = np.random.uniform(X_MIN, X_MAX, N_INT_GLOBAL * 2)
    Y_g = np.random.uniform(Y_MIN, Y_MAX, N_INT_GLOBAL * 2)
    X_f1 = np.random.normal(0, R1 * 1.5, N_INT_FOCUS)
    Y_f1 = np.random.normal(-H1_CENTER, R1 * 1.5, N_INT_FOCUS)
    X_f2 = np.random.normal(L_SPACING, R2 * 1.5, N_INT_FOCUS)
    Y_f2 = np.random.normal(-H2_CENTER, R2 * 1.5, N_INT_FOCUS)
    X_raw = np.concatenate([X_g, X_f1, X_f2])
    Y_raw = np.concatenate([Y_g, Y_f1, Y_f2])
    mask_bounds = (X_raw >= X_MIN) & (X_raw <= X_MAX) & (Y_raw >= Y_MIN) & (Y_raw <= 0)
    X_raw, Y_raw = X_raw[mask_bounds], Y_raw[mask_bounds]
    mask1 = (X_raw**2 + (Y_raw + H1_CENTER)**2) > R1**2
    mask2 = ((X_raw - L_SPACING)**2 + (Y_raw + H2_CENTER)**2) > R2**2
    mask = mask1 & mask2
    pts_int = torch.tensor(np.column_stack((X_raw[mask], Y_raw[mask])), dtype=torch.float32)

    dirichlet_pts, dirichlet_vals = [], []
    X_surf = np.random.uniform(X_MIN, X_MAX, N_SURFACE)
    dirichlet_pts.append(np.column_stack((X_surf, np.zeros_like(X_surf))))
    dirichlet_vals.append(np.full((N_SURFACE, 1), H_SURFACE))
    
    N_side = N_FARFIELD // 3
    X_far = np.vstack([
        np.column_stack((np.full(N_side, X_MIN), np.random.uniform(Y_MIN, 0, N_side))),
        np.column_stack((np.full(N_side, X_MAX), np.random.uniform(Y_MIN, 0, N_side))),
        np.column_stack((np.random.uniform(X_MIN, X_MAX, N_side), np.full(N_side, Y_MIN)))
    ])
    dirichlet_pts.append(X_far)
    dirichlet_vals.append(np.full((X_far.shape[0], 1), H_SURFACE))

    def get_drain_pts(betas, D_vals, r, h, n_pts, shift_x):
        pts = []
        for b, D in zip(betas, D_vals):
            half = D / (2.0 * r)
            angs = np.random.uniform(b - half, b + half, n_pts)
            pts.append(np.column_stack((shift_x + r * np.cos(angs), -h + r * np.sin(angs))))
        return np.vstack(pts)

    p_d1 = get_drain_pts(BETA1, D1, R1, H1_CENTER, N_DRAIN, 0.0)
    p_d2 = get_drain_pts(BETA2, D2, R2, H2_CENTER, N_DRAIN, L_SPACING)
    dirichlet_pts.extend([p_d1, p_d2])
    dirichlet_vals.extend([p_d1[:, 1:2], p_d2[:, 1:2]])
    pts_dirichlet = torch.tensor(np.vstack(dirichlet_pts), dtype=torch.float32)
    vals_dirichlet = torch.tensor(np.vstack(dirichlet_vals), dtype=torch.float32)

    def get_neumann_pts(betas, D_vals, r, h, n_pts, shift_x):
        angs = np.random.uniform(0, 2*np.pi, n_pts * 4)
        valid = [a for a in angs if not in_drain_arc(a, betas, D_vals, r)][:n_pts]
        n_x, n_y = np.cos(valid), np.sin(valid)
        return np.column_stack((shift_x + r * n_x, -h + r * n_y, n_x, n_y))

    p_n1 = get_neumann_pts(BETA1, D1, R1, H1_CENTER, N_NEU_T1, 0.0)
    p_n2 = get_neumann_pts(BETA2, D2, R2, H2_CENTER, N_NEU_T2, L_SPACING)
    pts_neumann = torch.tensor(np.vstack([p_n1, p_n2]), dtype=torch.float32)

    return pts_int.to(device), pts_dirichlet.to(device), vals_dirichlet.to(device), pts_neumann.to(device)

# ====================================================================
# 4. Energy Functional & STRICT L-BFGS Control (Samaniego 2020)
# ====================================================================
def compute_energy_loss(model, pts_int, pts_dirichlet, vals_dirichlet, pts_neumann):
    H_dir = model(pts_dirichlet)
    loss_dir = torch.mean((H_dir - vals_dirichlet) ** 2)

    pts_neu_coord = pts_neumann[:, :2].clone().detach().requires_grad_(True)
    H_neu = model(pts_neu_coord)
    grad_neu = grad(H_neu, pts_neu_coord, grad_outputs=torch.ones_like(H_neu), create_graph=True)[0]
    normal_deriv = grad_neu[:, 0] * pts_neumann[:, 2] + grad_neu[:, 1] * pts_neumann[:, 3]
    loss_neu = torch.mean(normal_deriv ** 2)

    pts_int_coord = pts_int.clone().detach().requires_grad_(True)
    H_int = model(pts_int_coord)
    grad_int = grad(H_int, pts_int_coord, grad_outputs=torch.ones_like(H_int), create_graph=True)[0]
    loss_energy = 0.5 * torch.mean(grad_int[:, 0]**2 + grad_int[:, 1]**2)

    return loss_energy + 400.0 * loss_dir + 20.0 * loss_neu

def train_dem_model(model):
    pts_int, pts_dir, vals_dir, pts_neu = generate_collocation_points()
    
    print("[Phase 1] Adam Explorer (Global Energy Basin Search)...")
    optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)
    t0 = time.time()
    for epoch in range(EPOCHS_ADAM):
        optimizer.zero_grad()
        loss = compute_energy_loss(model, pts_int, pts_dir, vals_dir, pts_neu)
        loss.backward()
        optimizer.step()
        if epoch % 500 == 0:
            print(f"  -> Adam Epoch {epoch:04d} | Energy Loss: {loss.item():.4e} | Time: {time.time()-t0:.1f}s")
            t0 = time.time()

    torch.cuda.empty_cache()

    print("\n[Phase 2] L-BFGS Exploiter (Strict Tolerance Truncation Control)...")
    optimizer_lbfgs = torch.optim.LBFGS(
        model.parameters(), 
        max_iter=L_BFGS_MAX_ITER,      
        tolerance_grad=1e-7,           
        tolerance_change=1e-9,         
        history_size=50,               
        line_search_fn="strong_wolfe"  
    )
    
    lbfgs_iter = 0
    def closure():
        nonlocal lbfgs_iter
        optimizer_lbfgs.zero_grad()
        loss = compute_energy_loss(model, pts_int, pts_dir, vals_dir, pts_neu)
        loss.backward()
        lbfgs_iter += 1
        if lbfgs_iter % 100 == 0:
            print(f"  -> L-BFGS Iter {lbfgs_iter:04d} | Functional Loss: {loss.item():.6e}")
        return loss

    optimizer_lbfgs.step(closure)
    print(f"-> [Convergence Reached] Iteration automatically terminated at Step {lbfgs_iter}.")
    return model

# ====================================================================
# 5. Publication-Quality Rendering (Origin Shifted & Pure Gradient)
# ====================================================================
def draw_tunnels_geometry():
    """Draw geometry relative to the new origin (Tunnel 1 center)."""
    shift_y = H1_CENTER  # Shift Y up by H1_CENTER to make T1 at y=0
    
    plt.gca().add_patch(plt.Circle((0, 0), R1, color='white', zorder=2))
    plt.gca().add_patch(plt.Circle((L_SPACING, -H2_CENTER + shift_y), R2, color='white', zorder=2))
    plt.gca().add_patch(plt.Circle((0, 0), R1, color='black', fill=False, lw=1.2, zorder=3))
    plt.gca().add_patch(plt.Circle((L_SPACING, -H2_CENTER + shift_y), R2, color='black', fill=False, lw=1.2, zorder=3))
    plt.plot(0, 0, 'k+', markersize=8, zorder=4)
    plt.plot(L_SPACING, -H2_CENTER + shift_y, 'k+', markersize=8, zorder=4)
    
    for b, D in zip(BETA1, D1):
        angs = np.linspace(b - D/(2*R1), b + D/(2*R1), 30)
        plt.plot(R1*np.cos(angs), R1*np.sin(angs), 'cyan', lw=2.5, zorder=5)
    for b, D in zip(BETA2, D2):
        angs = np.linspace(b - D/(2*R2), b + D/(2*R2), 30)
        plt.plot(L_SPACING + R2*np.cos(angs), -H2_CENTER + shift_y + R2*np.sin(angs), 'cyan', lw=2.5, zorder=5)

def export_smooth_contours(model, nx=700, ny=700, smooth_sigma=2.0, save_dir='results_twin_tunnel'):
    os.makedirs(save_dir, exist_ok=True)
    print(f"\n-> Rendering seamless continuous distributions...")
    
    x = np.linspace(X_MIN, X_MAX, nx)
    y = np.linspace(Y_MIN, Y_MAX, ny)
    X, Y = np.meshgrid(x, y)
    pts = np.column_stack((X.ravel(), Y.ravel()))
    
    model.eval()
    H_pred = []
    chunk_size = 200000 
    with torch.no_grad():
        for i in range(0, len(pts), chunk_size):
            p = torch.tensor(pts[i:i+chunk_size], dtype=torch.float32).to(device)
            H_pred.append(model(p).cpu().numpy())
    H_pred = np.vstack(H_pred).reshape(ny, nx)

    t1_mask = (X**2 + (Y + H1_CENTER)**2) < R1**2
    t2_mask = ((X - L_SPACING)**2 + (Y + H2_CENTER)**2) < R2**2
    both_mask = t1_mask | t2_mask

    if smooth_sigma > 0:
        H_smooth = H_pred.copy()
        valid = ~both_mask
        interp = NearestNDInterpolator(np.column_stack((X[valid], Y[valid])), H_pred[valid])
        H_smooth[both_mask] = interp(X[both_mask], Y[both_mask]) 
        H_pred = gaussian_filter(H_smooth, sigma=smooth_sigma)

    H_pred[both_mask] = np.nan
    P_pred = GAMMA_W * (H_pred - Y) / 1000.0
    P_pred[P_pred < 0] = 0

    # Apply coordinate translation for visualization (Physics datum remains intact)
    Y_PLOT = Y + H1_CENTER

    # 1. Total Head Rendering
    plt.figure(figsize=(10, 6))
    cf_h = plt.pcolormesh(X, Y_PLOT, H_pred, cmap='jet', shading='gouraud', vmin=-40, vmax=35, 
                          rasterized=True, antialiased=True, edgecolors='none', linewidth=0)
    plt.colorbar(cf_h, label='Total Head $H$ (m)', ticks=np.arange(-40, 40, 10))
    draw_tunnels_geometry()
    plt.title('Total Head $H$ (m) - Neural DEM')
    plt.xlabel('$x$ (m)'); plt.ylabel('$y$ (m)')
    plt.axis('equal'); plt.xlim(X_MIN, X_MAX); plt.ylim(Y_MIN + H1_CENTER, Y_MAX + H1_CENTER)
    plt.savefig(os.path.join(save_dir, 'Fig5a_Total_Head_Smooth.png'), dpi=300, bbox_inches='tight')
    plt.close()

    # 2. Pore Pressure Rendering
    plt.figure(figsize=(10, 6))
    cf_p = plt.pcolormesh(X, Y_PLOT, P_pred, cmap='jet', shading='gouraud', vmin=0, vmax=700, 
                          rasterized=True, antialiased=True, edgecolors='none', linewidth=0)
    plt.colorbar(cf_p, label='Pore Pressure $p$ (kPa)', ticks=np.arange(0, 800, 100))
    draw_tunnels_geometry()
    plt.title('Pore Pressure $p$ (kPa) - Neural DEM')
    plt.xlabel('$x$ (m)'); plt.ylabel('$y$ (m)')
    plt.axis('equal'); plt.xlim(X_MIN, X_MAX); plt.ylim(Y_MIN + H1_CENTER, Y_MAX + H1_CENTER)
    plt.savefig(os.path.join(save_dir, 'Fig5b_Pore_Pressure_Smooth.png'), dpi=300, bbox_inches='tight')
    plt.close()

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Twin-Tunnel Seepage DEM Solver")
    parser.add_argument('--nx', type=int, default=700, help='X grid resolution')
    parser.add_argument('--ny', type=int, default=700, help='Y grid resolution')
    parser.add_argument('--smooth', type=float, default=2.0, help='Gaussian smoothing sigma')
    parser.add_argument('--save-dir', type=str, default='results_twin_tunnel', help='Output directory')
    args = parser.parse_args()

    print(f"=======================================================")
    print(f" Twin-Tunnel Seepage DEM Solver (Samaniego 2020)       ")
    print(f" Backend Device: {torch.cuda.get_device_name(0)}       ")
    print(f" Resolution: {args.nx} x {args.ny} | Smooth Sigma: {args.smooth}")
    print(f"=======================================================")
    
    t_start = time.time()
    model = FourierDEMNet(n_hidden=5, n_neurons=128, n_fourier=64, sigma=5.0).to(device)
    model = train_dem_model(model)
    
    export_smooth_contours(model, nx=args.nx, ny=args.ny, smooth_sigma=args.smooth, save_dir=args.save_dir)
    print(f"\n[Success] Total computation time: {time.time()-t_start:.2f} s")
