"""
Τρισδιάστατη Εξίσωση Διάχυσης Θερμότητας
u_t = alpha * (u_xx + u_yy + u_zz)
Χωρίο: [0,1]^3, Dirichlet u=0 στα όρια
IC: u(x,y,z,0) = 100*exp[-50((x-0.5)^2 + (y-0.5)^2 + (z-0.5)^2)]
Αναλυτική λύση μέσω χωρισμού μεταβλητών (Fourier-Sine)
"""

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.widgets import Slider
from matplotlib.colors import Normalize
import warnings
warnings.filterwarnings('ignore')

matplotlib.use("TkAgg")

# ── Παράμετροι ────────────────────────────────────────────────────────────────
alpha  = 1.0   # θερμική διαχυτότητα
N_max  = 7     # μέγιστος αριθμός ορών (μόνο περιττοί: 1,3,5,7)
GRID   = 32    # ανάλυση πλέγματος για heatmap / scatter
PI     = np.pi

# ── Fourier-Sine συντελεστές I_n ──────────────────────────────────────────────
def I_n(n):
    """
    I_n = 100^(1/3) * sqrt(pi/50) * exp(-n^2*pi^2/200) * sin(n*pi/2)
    Μόνο περιττά n δίνουν μη-μηδενικό αποτέλεσμα.
    """
    return (100 ** (1/3)) * np.sqrt(PI / 50) * np.exp(-n**2 * PI**2 / 200) * np.sin(n * PI / 2)

# Προϋπολογισμός συντελεστών B_nmp = 8 * I_n * I_m * I_p (μόνο περιττοί)
odd = [n for n in range(1, N_max + 1, 2)]
coeffs = []
for n in odd:
    for m in odd:
        for p in odd:
            B = 8 * I_n(n) * I_n(m) * I_n(p)
            if abs(B) > 1e-8:
                coeffs.append((n, m, p, B))

# ── Αναλυτική λύση ────────────────────────────────────────────────────────────
def u_solution(X, Y, Z, t):
    """
    u(x,y,z,t) = sum_nmp B_nmp * sin(nπx)*sin(mπy)*sin(pπz) * exp(-alpha*pi^2*(n^2+m^2+p^2)*t)
    X, Y, Z: arrays ίδιου σχήματος
    """
    result = np.zeros_like(X, dtype=float)
    for (n, m, p, B) in coeffs:
        decay = np.exp(-alpha * PI**2 * (n**2 + m**2 + p**2) * t)
        result += B * np.sin(n*PI*X) * np.sin(m*PI*Y) * np.sin(p*PI*Z) * decay
    return result

# ── Πλέγματα ──────────────────────────────────────────────────────────────────
xy = np.linspace(0, 1, GRID)
X2, Y2 = np.meshgrid(xy, xy, indexing='ij')          # για heatmap (z=0.5)
Z_mid   = np.full_like(X2, 0.5)

# Για scatter: αραιό 3D πλέγμα
sg = np.linspace(0.05, 0.95, 14)
Xs, Ys, Zs = np.meshgrid(sg, sg, sg, indexing='ij')
Xs, Ys, Zs = Xs.ravel(), Ys.ravel(), Zs.ravel()

# Για καμπύλη u_max vs t
t_curve = np.linspace(0, 0.12, 200)
umax_curve = np.array([u_solution(X2, Y2, Z_mid, t).max() for t in t_curve])

# Fourier συντελεστές για bar chart (διαγώνιοι όροι n=m=p)
nvals  = odd
Bdiag  = [abs(8 * I_n(n)**3) for n in nvals]

# ── Χρωματική κλίμακα ─────────────────────────────────────────────────────────
CMAP_HEAT    = 'inferno'
CMAP_SCATTER = 'plasma'

# ══════════════════════════════════════════════════════════════════════════════
#  FIGURE
# ══════════════════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(14, 9), facecolor='#0f1117')
fig.suptitle('3D Εξίσωση Διάχυσης Θερμότητας  —  Αναλυτική Λύση (Fourier-Sine)',
             color='white', fontsize=13, y=0.98)

gs = gridspec.GridSpec(3, 3, figure=fig,
                       left=0.07, right=0.97, top=0.93, bottom=0.14,
                       hspace=0.45, wspace=0.35)

ax_heat    = fig.add_subplot(gs[0:2, 0])     # heatmap
ax_decay   = fig.add_subplot(gs[0:2, 1])     # u_max vs t
ax_fourier = fig.add_subplot(gs[0:2, 2])     # Fourier bar
ax_scatter = fig.add_subplot(gs[0:2, :],     # 3D scatter (κάτω αριστερά)
                              projection='3d')

# Ξαναφτιάχνω layout: 2x2 grid
plt.close(fig)

fig = plt.figure(figsize=(14, 9), facecolor='#0f1117')
fig.suptitle('3D Εξίσωση Διάχυσης Θερμότητας  —  Αναλυτική Λύση (Fourier-Sine)',
             color='white', fontsize=13, y=0.98)

gs = gridspec.GridSpec(2, 2, figure=fig,
                       left=0.07, right=0.97, top=0.92, bottom=0.18,
                       hspace=0.4, wspace=0.35)

ax_heat    = fig.add_subplot(gs[0, 0])
ax_decay   = fig.add_subplot(gs[0, 1])
ax_fourier = fig.add_subplot(gs[1, 0])
ax_scatter = fig.add_subplot(gs[1, 1], projection='3d')

for ax in [ax_heat, ax_decay, ax_fourier]:
    ax.set_facecolor('#1a1d27')
    for spine in ax.spines.values():
        spine.set_edgecolor('#444')
ax_scatter.set_facecolor('#1a1d27')

# ── Panel 1: Heatmap ───────────────────────────────────────────────────────────
def draw_heatmap(t):
    ax_heat.cla()
    ax_heat.set_facecolor('#1a1d27')
    U = u_solution(X2, Y2, Z_mid, t)
    U = np.clip(U, 0, None)
    im = ax_heat.contourf(xy, xy, U, levels=60, cmap=CMAP_HEAT)
    ax_heat.contour(xy, xy, U, levels=10, colors='white', alpha=0.2, linewidths=0.4)
    ax_heat.set_title(f'Τομή  z = 0.5   (t = {t:.4f})', color='white', fontsize=10, pad=6)
    ax_heat.set_xlabel('x', color='white', fontsize=9)
    ax_heat.set_ylabel('y', color='white', fontsize=9)
    ax_heat.tick_params(colors='white', labelsize=8)
    for spine in ax_heat.spines.values():
        spine.set_edgecolor('#444')
    return im

# ── Panel 2: u_max vs t ────────────────────────────────────────────────────────
ax_decay.plot(t_curve, umax_curve, color='#f97316', lw=1.8, label='$u_{max}(t)$')
ax_decay.set_xlabel('t', color='white', fontsize=9)
ax_decay.set_ylabel('$u_{max}$', color='white', fontsize=9)
ax_decay.set_title('Μέγιστη θερμοκρασία vs t', color='white', fontsize=10, pad=6)
ax_decay.tick_params(colors='white', labelsize=8)
ax_decay.set_xlim(0, 0.12)
ax_decay.grid(True, alpha=0.15, color='white')
tau = 1 / (3 * alpha * PI**2)
ax_decay.axvline(tau, color='#22d3ee', lw=1, ls='--', alpha=0.7, label=f'τ = {tau:.4f}')
ax_decay.legend(fontsize=8, facecolor='#1a1d27', labelcolor='white', framealpha=0.6)
vline_decay = ax_decay.axvline(0, color='#a78bfa', lw=1.5, ls='-')

# ── Panel 3: Fourier bar ───────────────────────────────────────────────────────
bars = ax_fourier.bar([str(n) for n in nvals], Bdiag,
                      color='#3b82f6', edgecolor='#1d4ed8', alpha=0.85)
ax_fourier.set_xlabel('n  (n = m = p)', color='white', fontsize=9)
ax_fourier.set_ylabel('$|B_{nnn}|$', color='white', fontsize=9)
ax_fourier.set_title('Σύγκλιση Fourier-Sine συντελεστών', color='white', fontsize=10, pad=6)
ax_fourier.tick_params(colors='white', labelsize=8)
ax_fourier.grid(True, axis='y', alpha=0.15, color='white')
for spine in ax_fourier.spines.values():
    spine.set_edgecolor('#444')

# ── Panel 4: 3D Scatter ────────────────────────────────────────────────────────
def draw_scatter(t):
    ax_scatter.cla()
    ax_scatter.set_facecolor('#1a1d27')
    Uvals = u_solution(Xs, Ys, Zs, t)
    Uvals = np.clip(Uvals, 0, None)
    mask  = Uvals > 0.3
    if mask.sum() > 0:
        norm = Normalize(vmin=0, vmax=max(Uvals.max(), 0.01))
        sc = ax_scatter.scatter(Xs[mask], Ys[mask], Zs[mask],
                                c=Uvals[mask], cmap=CMAP_SCATTER,
                                norm=norm, s=20, alpha=0.7)
    ax_scatter.set_xlabel('x', color='white', fontsize=8, labelpad=2)
    ax_scatter.set_ylabel('y', color='white', fontsize=8, labelpad=2)
    ax_scatter.set_zlabel('z', color='white', fontsize=8, labelpad=2)
    ax_scatter.set_title(f'3D κατανομή  (t = {t:.4f})', color='white', fontsize=10, pad=4)
    ax_scatter.tick_params(colors='white', labelsize=7)
    ax_scatter.xaxis.pane.fill = False
    ax_scatter.yaxis.pane.fill = False
    ax_scatter.zaxis.pane.fill = False
    ax_scatter.xaxis.pane.set_edgecolor('#333')
    ax_scatter.yaxis.pane.set_edgecolor('#333')
    ax_scatter.zaxis.pane.set_edgecolor('#333')
    ax_scatter.set_xlim(0, 1); ax_scatter.set_ylim(0, 1); ax_scatter.set_zlim(0, 1)

# ── Slider ────────────────────────────────────────────────────────────────────
ax_slider = fig.add_axes([0.12, 0.06, 0.76, 0.025], facecolor='#1a1d27')
slider = Slider(ax_slider, 't', 0.0, 0.12,
                valinit=0.0, valstep=0.001,
                color='#3b82f6', track_color='#1a1d27')
slider.label.set_color('white')
slider.valtext.set_color('white')

# Αρχική σχεδίαση
draw_heatmap(0.0)
draw_scatter(0.0)

# ── Callback ──────────────────────────────────────────────────────────────────
def update(val):
    t = slider.val
    draw_heatmap(t)
    draw_scatter(t)
    vline_decay.set_xdata([t, t])
    fig.canvas.draw_idle()

slider.on_changed(update)

plt.show()