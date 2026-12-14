"""
Interactive Zeeman Effect Simulation for NV Center in Diamond (100) Cut
=======================================================================
Uses matplotlib sliders to adjust:
  - theta (polar angle of B from [001])
  - phi   (azimuthal angle of B in the (001) plane)
  - |B|   (magnetic field magnitude in mT)

Two panels:
  Left  — Energy levels vs. field magnitude (0 → |B|) for a selected NV family
  Right — ODMR frequencies for all 4 NV orientations at the current (theta, phi, |B|)

Physics imported from nv_zeeman_simulation.py.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, RadioButtons, TextBox
from mpl_toolkits.mplot3d import Axes3D          # noqa: F401 — registers '3d'
from scipy.linalg import eigh

# ── Import physics engine from the main simulation module ──────────────────────

from nv_zeeman_simulation import (
    D_GS, GAMMA_E, NV_AXES,
    energy_levels, odmr_frequencies, track_levels,
)

# ── Helpers ────────────────────────────────────────────────────────────────────

N_SWEEP = 200   # field-sweep resolution (kept moderate for snappy updates)

NV_LABELS = list(NV_AXES.keys())
NV_COLORS = ['tab:blue', 'tab:red', 'tab:green', 'tab:orange']
LVL_COLORS  = ['tab:green', 'tab:blue', 'tab:red']
LVL_LABELS  = [r'$|m_s\!=\!0\rangle$',
               r'$|m_s\!=\!-1\rangle$',
               r'$|m_s\!=\!+1\rangle$']


def b_hat_from_angles(theta_deg, phi_deg):
    """Unit vector for field direction (spherical coords, z = [001])."""
    t = np.radians(theta_deg)
    p = np.radians(phi_deg)
    return np.array([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)])


def compute_sweep(theta_deg, phi_deg, B_max_mT, nv_label):
    """Energy-level sweep from 0 → B_max for one NV family (GHz)."""
    b_hat  = b_hat_from_angles(theta_deg, phi_deg)
    B_mags = np.linspace(0., B_max_mT * 1e-3, N_SWEEP)       # mT → T
    B_vecs = np.outer(B_mags, b_hat)
    energies = track_levels(B_vecs, NV_AXES[nv_label]) * 1e-3  # MHz → GHz
    return B_mags * 1e3, energies   # return mT, GHz


def compute_odmr_all(theta_deg, phi_deg, B_max_mT):
    """ODMR sweeps for all 4 NV families (GHz)."""
    b_hat  = b_hat_from_angles(theta_deg, phi_deg)
    B_mags = np.linspace(0., B_max_mT * 1e-3, N_SWEEP)
    result = {}
    for label, nv_axis in NV_AXES.items():
        odmr = np.array([odmr_frequencies(Bm * b_hat, nv_axis)
                         for Bm in B_mags]) * 1e-3   # GHz
        result[label] = odmr
    return B_mags * 1e3, result


# ── Build the figure ───────────────────────────────────────────────────────────

fig = plt.figure(figsize=(15, 8))
fig.subplots_adjust(left=0.05, right=0.82, bottom=0.32, top=0.93, wspace=0.30)

ax_lvl  = fig.add_axes([0.05, 0.35, 0.35, 0.55])   # Panel 1
ax_odmr = fig.add_axes([0.45, 0.35, 0.35, 0.55])    # Panel 2
#ax_lvl  = fig.add_subplot(1, 2, 1)    # energy levels
#ax_odmr = fig.add_subplot(1, 2, 2)    # ODMR all orientations

# Initial parameters
init_theta = 54.74
init_phi   = 45.0
init_Bmax  = 50.0       # mT
init_nv    = '[111]'

# ── Initial plots ──────────────────────────────────────────────────────────────

# Panel 1 — energy levels for selected NV
B_arr, E_arr = compute_sweep(init_theta, init_phi, init_Bmax, init_nv)
lvl_lines = []
for k in range(3):
    ln, = ax_lvl.plot(B_arr, E_arr[:, k], color=LVL_COLORS[k], lw=2,
                      label=LVL_LABELS[k])
    lvl_lines.append(ln)

ax_lvl.set_xlabel('Magnetic Field (mT)')
ax_lvl.set_ylabel('Energy / $h$  (GHz)')
title_lvl = ax_lvl.set_title(
    f'Energy Levels — NV {init_nv}\n'
    f'$\\theta$={init_theta:.2f}°  $\\phi$={init_phi:.2f}°  |B|={init_Bmax:.2f} mT')
ax_lvl.legend(fontsize=9, loc='upper left')
ax_lvl.grid(True, alpha=0.3)

# Panel 2 — ODMR for all 4 NV families
B_arr2, odmr_dict = compute_odmr_all(init_theta, init_phi, init_Bmax)

# ── Cursor state (shared mutable refs) ────────────────────────────────────────
B_arr2_ref = [B_arr2]     # updated in update() — used by cursor interpolation
odmr_ref   = [odmr_dict]  # updated in update()
cursor_B   = [init_Bmax * 0.5]   # current cursor field position (mT)

odmr_lines = {}
for (label, odmr_data), color in zip(odmr_dict.items(), NV_COLORS):
    proj = abs(np.dot(b_hat_from_angles(init_theta, init_phi), NV_AXES[label]))
    ln_lo, = ax_odmr.plot(B_arr2, odmr_data[:, 0], color=color, lw=2,
                          label=f'{label} (|cos|={proj:.3f})')
    ln_hi, = ax_odmr.plot(B_arr2, odmr_data[:, 1], color=color, lw=2, ls='--')
    odmr_lines[label] = (ln_lo, ln_hi)

d_line = ax_odmr.axhline(D_GS * 1e-3, color='gray', ls=':', lw=1,
                          label=f'D = {D_GS*1e-3:.3f} GHz')

# Cursor: vertical dashed line + one circle (f-) and square (f+) per NV family
cursor_vline = ax_odmr.axvline(cursor_B[0], color='black', ls='--', lw=1.5, zorder=5)
cursor_dots  = {}
for (lbl, odmr_data), col in zip(odmr_dict.items(), NV_COLORS):
    dl, = ax_odmr.plot([], [], 'o', color=col, ms=7, zorder=6, clip_on=True)
    dh, = ax_odmr.plot([], [], 's', color=col, ms=7, zorder=6, clip_on=True)
    cursor_dots[lbl] = (dl, dh)

ax_odmr.set_xlabel('Magnetic Field (mT)')
ax_odmr.set_ylabel('ODMR Frequency (GHz)')
title_odmr = ax_odmr.set_title('ODMR — All 4 NV Orientations\n(solid = $f_-$, dashed = $f_+$)')
ax_odmr.legend(fontsize=8, loc='upper right')
ax_odmr.grid(True, alpha=0.3)

# ── Sliders ────────────────────────────────────────────────────────────────────

slider_color = '#d0d8e8'
ax_theta = fig.add_axes([0.10, 0.18, 0.50, 0.03])
ax_phi   = fig.add_axes([0.10, 0.12, 0.50, 0.03])
ax_bmax  = fig.add_axes([0.10, 0.06, 0.50, 0.03])

sl_theta = Slider(ax_theta, r'$\theta$ (°)',   0., 180., valinit=init_theta,
                  valstep=0.01, color=slider_color)
sl_phi   = Slider(ax_phi,   r'$\phi$ (°)',     0., 360., valinit=init_phi,
                  valstep=0.01, color=slider_color)
sl_bmax  = Slider(ax_bmax,  '|B| max (mT)',    1., 200., valinit=init_Bmax,
                  valstep=1.0, color=slider_color)

# ── Text input boxes (type exact values) ──────────────────────────────────────

tb_props = dict(textalignment='center')
ax_tb_theta = fig.add_axes([0.64, 0.18, 0.06, 0.03])
ax_tb_phi   = fig.add_axes([0.64, 0.12, 0.06, 0.03])
ax_tb_bmax  = fig.add_axes([0.64, 0.06, 0.06, 0.03])

tb_theta = TextBox(ax_tb_theta, '', initial=f'{init_theta:.2f}', **tb_props)
tb_phi   = TextBox(ax_tb_phi,   '', initial=f'{init_phi:.2f}',   **tb_props)
tb_bmax  = TextBox(ax_tb_bmax,  '', initial=f'{init_Bmax:.2f}',  **tb_props)

# ── Cursor slider + textbox (below ODMR panel) ─────────────────────────────────

ax_sl_cursor = fig.add_axes([0.45, 0.27, 0.22, 0.025])
sl_cursor    = Slider(ax_sl_cursor, 'Cursor (mT)', 0., init_Bmax,
                      valinit=cursor_B[0], color='#ffe0b2')
ax_tb_cursor = fig.add_axes([0.70, 0.27, 0.055, 0.025])
tb_cursor    = TextBox(ax_tb_cursor, '', initial=f'{cursor_B[0]:.1f}',
                       textalignment='center')

# ── 3D crystal / B-field orientation panel ────────────────────────────────────

ax_3d = fig.add_axes([0.80, 0.60, 0.20, 0.33], projection='3d')

def draw_3d_panel(theta_deg, phi_deg):
    """Draw cube wireframe, four NV axes, and the B-field arrow."""
    ax_3d.cla()

    # Cube wireframe (unit cell, corners at ±1)
    r = 1.0
    for s1 in [-r, r]:
        for s2 in [-r, r]:
            ax_3d.plot3D([-r, r], [s1, s1], [s2, s2], color='gray', lw=0.8, alpha=1)
            ax_3d.plot3D([s1, s1], [-r, r], [s2, s2], color='gray', lw=0.8, alpha=1)
            ax_3d.plot3D([s1, s1], [s2, s2], [-r, r], color='gray', lw=0.8, alpha=1)

    # Four NV ⟨111⟩ axes — arrows from origin
    s = 1.35
    for (label, nv), color in zip(NV_AXES.items(), NV_COLORS):
        ax_3d.quiver(0, 0, 0, s*nv[0], s*nv[1], s*nv[2],
                     color=color, arrow_length_ratio=0.2, lw=2.0)
        ax_3d.quiver(0, 0, 0, -s*nv[0], -s*nv[1], -s*nv[2],
                     color=color, arrow_length_ratio=0.2, lw=2.0, ls = '--')
        # Faint extension in opposite direction
        #ax_3d.plot3D([0, -s*nv[0]], [0, -s*nv[1]], [0, -s*nv[2]],
        #             color=color, lw=2, alpha=1, ls='--')

    # B-field arrow (thick, black)
    b = b_hat_from_angles(theta_deg, phi_deg)
    ax_3d.quiver(0, 0, 0, s*b[0], s*b[1], s*b[2],
                 color='black', arrow_length_ratio=0.13, lw=2.8)
    ax_3d.text(s*b[0]*1.15, s*b[1]*1.15, s*b[2]*1.15, 'B',
               color='black', fontsize=9, fontweight='bold', ha='center')

    # Styling
    lim = 1.6
    ax_3d.set_xlim(-lim, lim); ax_3d.set_ylim(-lim, lim); ax_3d.set_zlim(-lim, lim)
    ax_3d.set_xlabel('[100]', fontsize=7, labelpad=-2)
    ax_3d.set_ylabel('[010]', fontsize=7, labelpad=-2)
    ax_3d.set_zlabel('[001]', fontsize=7, labelpad=-2)
    ax_3d.tick_params(labelsize=5, pad=-2)
    ax_3d.view_init(elev=20, azim=-55)
    ax_3d.set_title('Crystal & B field', fontsize=9, pad=-2)

draw_3d_panel(init_theta, init_phi)

# ── NV family selector ────────────────────────────────────────────────────────

ax_radio = fig.add_axes([0.84, 0.40, 0.14, 0.18])
ax_radio.set_title('NV family', fontsize=10, pad=8)
radio = RadioButtons(ax_radio, NV_LABELS, active=NV_LABELS.index(init_nv))


# ── Cursor readout: position label + 4 NV indicator boxes (replaces info box) ──

ax_cursor_lbl = fig.add_axes([0.83, 0.345, 0.15, 0.028])
ax_cursor_lbl.axis('off')
cursor_pos_text = ax_cursor_lbl.text(0.5, 0.5, f'Cursor: {cursor_B[0]:.1f} mT',
                                      ha='center', va='center',
                                      fontsize=8, fontweight='bold')

readout_texts = {}
_readout_y = [0.255, 0.170, 0.085, 0.000]   # bottom edges for 4 boxes
for (lbl, col), ry in zip(zip(NV_LABELS, NV_COLORS), _readout_y):
    arx = fig.add_axes([0.83, ry, 0.15, 0.075])
    for spine in arx.spines.values():
        spine.set_edgecolor(col)
        spine.set_linewidth(2)
    arx.set_facecolor('#fafafa')
    arx.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    txt = arx.text(0.5, 0.5, f'{lbl}\nf-: —\nf+: —',
                   ha='center', va='center', fontsize=7.5, color=col,
                   family='monospace', transform=arx.transAxes, fontweight='bold')
    readout_texts[lbl] = txt


# ── Cursor helpers ────────────────────────────────────────────────────────────

def interp_odmr_at(B_mT):
    """Interpolate f-, f+ for all 4 NV families at B_mT (mT) via linear interp."""
    B = B_arr2_ref[0]
    return {lbl: (float(np.interp(B_mT, B, odmr_ref[0][lbl][:, 0])),
                  float(np.interp(B_mT, B, odmr_ref[0][lbl][:, 1])))
            for lbl in NV_LABELS}


def update_cursor(B_mT=None):
    """Move cursor line, update intersection dots and readout boxes."""
    if B_mT is None:
        B_mT = cursor_B[0]
    cursor_B[0] = B_mT
    cursor_vline.set_xdata([B_mT, B_mT])
    # Clamp to visible range for dot/readout computation
    xlim    = ax_odmr.get_xlim()
    B_clamp = float(np.clip(B_mT, xlim[0], xlim[1]))
    freqs   = interp_odmr_at(B_clamp)
    for lbl, (fm, fp) in freqs.items():
        dl, dh = cursor_dots[lbl]
        dl.set_data([B_clamp], [fm])
        dh.set_data([B_clamp], [fp])
        readout_texts[lbl].set_text(
            f'{lbl}\nf-: {fm:.4f} GHz\nf+: {fp:.4f} GHz')
    cursor_pos_text.set_text(f'Cursor: {B_mT:.2f} mT')
    fig.canvas.draw_idle()


# ── Update callback ───────────────────────────────────────────────────────────

current_nv = [init_nv]     # mutable container for radio callback

def update(_=None):
    theta  = sl_theta.val
    phi    = sl_phi.val
    Bmax   = sl_bmax.val
    nv_lbl = current_nv[0]

    # ---- Panel 1: energy levels for selected NV ----
    B_arr, E_arr = compute_sweep(theta, phi, Bmax, nv_lbl)
    for k in range(3):
        lvl_lines[k].set_xdata(B_arr)
        lvl_lines[k].set_ydata(E_arr[:, k])
    ax_lvl.set_xlim(B_arr[0], B_arr[-1])
    ax_lvl.set_ylim(E_arr.min() - 0.15, E_arr.max() + 0.15)
    title_lvl.set_text(
        f'Energy Levels — NV {nv_lbl}\n'
        f'$\\theta$={theta:.1f}°  $\\phi$={phi:.1f}°  |B|={Bmax:.0f} mT')

    # ---- Panel 2: ODMR all orientations ----
    B_arr2, odmr_dict = compute_odmr_all(theta, phi, Bmax)
    b_hat = b_hat_from_angles(theta, phi)
    all_odmr_vals = []
    for (label, odmr_data), color in zip(odmr_dict.items(), NV_COLORS):
        ln_lo, ln_hi = odmr_lines[label]
        ln_lo.set_xdata(B_arr2)
        ln_lo.set_ydata(odmr_data[:, 0])
        ln_hi.set_xdata(B_arr2)
        ln_hi.set_ydata(odmr_data[:, 1])
        all_odmr_vals.append(odmr_data)
    all_odmr_vals = np.concatenate(all_odmr_vals)
    ax_odmr.set_xlim(B_arr2[0], B_arr2[-1])
    ax_odmr.set_ylim(all_odmr_vals.min() - 0.1, all_odmr_vals.max() + 0.1)

    # Update legend labels with new projections
    handles = []
    labels  = []
    for (label, nv_axis), color in zip(NV_AXES.items(), NV_COLORS):
        proj = abs(np.dot(b_hat, nv_axis))
        ln_lo, ln_hi = odmr_lines[label]
        ln_lo.set_label(f'{label} (|cos|={proj:.3f})')
        handles.append(ln_lo)
        labels.append(ln_lo.get_label())
    handles.append(d_line)
    labels.append(d_line.get_label())
    ax_odmr.legend(handles, labels, fontsize=8, loc='upper right')

    # ---- Refresh cursor sweep data and slider range ----
    B_arr2_ref[0] = B_arr2
    odmr_ref[0]   = odmr_dict
    sl_cursor.valmax = Bmax
    sl_cursor.ax.set_xlim(0., Bmax)
    update_cursor(float(np.clip(cursor_B[0], 0., Bmax)))

    # ---- 3D orientation panel ----
    draw_3d_panel(theta, phi)

    fig.canvas.draw_idle()


def on_nv_select(label):
    current_nv[0] = label
    update()


# Flag to prevent infinite loops when slider ↔ textbox sync each other
_syncing = [False]

def _slider_changed(_=None):
    """Called when any slider moves — sync text boxes, then update plots."""
    if _syncing[0]:
        return
    _syncing[0] = True
    tb_theta.set_val(f'{sl_theta.val:.2f}')
    tb_phi.set_val(f'{sl_phi.val:.2f}')
    tb_bmax.set_val(f'{sl_bmax.val:.0f}')
    _syncing[0] = False
    update()

def _tb_theta_submit(text):
    if _syncing[0]:
        return
    try:
        val = np.clip(float(text), 0., 180.)
    except ValueError:
        return
    _syncing[0] = True
    sl_theta.set_val(val)
    _syncing[0] = False
    update()

def _tb_phi_submit(text):
    if _syncing[0]:
        return
    try:
        val = np.clip(float(text), 0., 360.)
    except ValueError:
        return
    _syncing[0] = True
    sl_phi.set_val(val)
    _syncing[0] = False
    update()

def _tb_bmax_submit(text):
    if _syncing[0]:
        return
    try:
        val = np.clip(float(text), 1., 200.)
    except ValueError:
        return
    _syncing[0] = True
    sl_bmax.set_val(val)
    _syncing[0] = False
    update()

sl_theta.on_changed(_slider_changed)
sl_phi.on_changed(_slider_changed)
sl_bmax.on_changed(_slider_changed)
tb_theta.on_submit(_tb_theta_submit)
tb_phi.on_submit(_tb_phi_submit)
tb_bmax.on_submit(_tb_bmax_submit)
radio.on_clicked(on_nv_select)

# ── Cursor callbacks ──────────────────────────────────────────────────────────

_sc           = [False]   # cursor sync flag (prevents slider ↔ textbox loops)
_cursor_drag  = [False]   # True while mouse button held on ax_odmr


def _cursor_move_to(x_mT):
    """Central entry-point: move cursor to x_mT, sync slider + textbox."""
    xlim = ax_odmr.get_xlim()
    B = float(np.clip(x_mT, xlim[0], xlim[1]))
    _sc[0] = True
    sl_cursor.set_val(B)
    tb_cursor.set_val(f'{B:.2f}')
    _sc[0] = False
    update_cursor(B)


def _cursor_sl_changed(_=None):
    if _sc[0]:
        return
    _sc[0] = True
    tb_cursor.set_val(f'{sl_cursor.val:.2f}')
    _sc[0] = False
    update_cursor(sl_cursor.val)


def _cursor_tb_submit(text):
    if _sc[0]:
        return
    try:
        val = float(text)
    except ValueError:
        return
    _cursor_move_to(val)


def _odmr_press(event):
    """Left-click on ODMR panel → jump cursor and begin drag."""
    if event.inaxes is ax_odmr and event.button == 1:
        _cursor_drag[0] = True
        if event.xdata is not None:
            _cursor_move_to(event.xdata)


def _odmr_motion(event):
    """Mouse drag on ODMR panel → follow cursor."""
    if _cursor_drag[0] and event.inaxes is ax_odmr and event.xdata is not None:
        _cursor_move_to(event.xdata)


def _odmr_release(event):
    _cursor_drag[0] = False


sl_cursor.on_changed(_cursor_sl_changed)
tb_cursor.on_submit(_cursor_tb_submit)
fig.canvas.mpl_connect('button_press_event',   _odmr_press)
fig.canvas.mpl_connect('motion_notify_event',  _odmr_motion)
fig.canvas.mpl_connect('button_release_event', _odmr_release)

# Initial cursor draw
update_cursor(cursor_B[0])

plt.show()
