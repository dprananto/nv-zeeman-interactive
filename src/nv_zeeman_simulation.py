"""
Zeeman Effect Simulation for NV Center in Diamond (100) Cut Crystal
=====================================================================
Ground-state spin Hamiltonian in the NV eigenbasis (units: MHz = h × GHz):

    H / h = D·Sz² + E·(Sx² − Sy²) + γe·(Bx·Sx + By·Sy + Bz·Sz)

where Bx, By, Bz are the field components projected onto the NV frame.

Physical parameters (room temperature)
──────────────────────────────────────
  D    = 2877.0 MHz    zero-field splitting (ZFS), ground state
  E    ≈    0.0 MHz    rhombic strain parameter (0–5 MHz in real samples)
  γe   = 28025.0 MHz/T  electron gyromagnetic ratio  (g·µB/h, g ≈ 2.0028)

(100)-cut diamond has four inequivalent NV families along the ⟨111⟩ axes.

References
──────────
  Doherty et al., Phys. Rep. 528, 1 (2013)
  Rondin et al., Rep. Prog. Phys. 77, 056503 (2014)
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
from pathlib import Path

# ── Output folder ───────────────────────────────────────────────────────────────

FIGURE_DIR = Path(__file__).parent / "nv_zeeman_figures"
try:
    FIGURE_DIR.mkdir(exist_ok=True)
except OSError:
    pass

# ── Physical constants ──────────────────────────────────────────────────────────

D_GS    = 2877.0    # MHz — ground-state zero-field splitting
E_GS    =    0.0    # MHz — rhombic ZFS (strain); set nonzero for strained samples
GAMMA_E = 28025.0   # MHz/T — electron gyromagnetic ratio  (g·µB/h, g = 2.0028)

# (100)-cut diamond: four NV families along ⟨111⟩ directions (unit vectors)
NV_AXES = {
    '[111]':    np.array([ 1,  1,  1], dtype=float) / np.sqrt(3),
    '[1-1-1]':  np.array([ 1, -1, -1], dtype=float) / np.sqrt(3),
    '[-11-1]':  np.array([-1,  1, -1], dtype=float) / np.sqrt(3),
    '[-1-11]':  np.array([-1, -1,  1], dtype=float) / np.sqrt(3),
}

# ── Spin-1 operators  (basis: |+1⟩, |0⟩, |−1⟩) ──────────────────────────────

_r2 = 1.0 / np.sqrt(2)
Sx = _r2 * np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex)
Sy = _r2 * np.array([[0,-1j,0],[1j, 0,-1j],[0,1j, 0]], dtype=complex)
Sz = np.diag([1., 0., -1.]).astype(complex)

# Precompute products used in Hamiltonian
_Sz2  = Sz @ Sz                   # diag(1, 0, 1)
_SxSy = Sx @ Sx - Sy @ Sy        # rhombic ZFS term


# ── Coordinate geometry ────────────────────────────────────────────────────────

def _nv_frame(nv_axis: np.ndarray):
    """Return orthonormal (ex, ey, ez) with ez along nv_axis."""
    ez  = nv_axis / np.linalg.norm(nv_axis)
    ref = np.array([1., 0., 0.]) if abs(ez[0]) < 0.9 else np.array([0., 1., 0.])
    ex  = np.cross(ez, ref); ex /= np.linalg.norm(ex)
    ey  = np.cross(ez, ex)
    return ex, ey, ez


# ── Hamiltonian ────────────────────────────────────────────────────────────────

def hamiltonian(B_lab: np.ndarray, nv_axis: np.ndarray) -> np.ndarray:
    """
    Full spin Hamiltonian in the NV quantisation frame (MHz).

    Parameters
    ----------
    B_lab   : (3,) array — magnetic field vector in Tesla (lab frame)
    nv_axis : (3,) unit vector along the NV symmetry axis (lab frame)

    Returns
    -------
    H : (3, 3) complex ndarray, units of MHz
    """
    ex, ey, ez = _nv_frame(nv_axis)
    Bx = float(np.dot(B_lab, ex))
    By = float(np.dot(B_lab, ey))
    Bz = float(np.dot(B_lab, ez))   # component along NV axis

    H_zfs = D_GS * _Sz2 + E_GS * _SxSy
    H_zee = GAMMA_E * (Bx * Sx + By * Sy + Bz * Sz)
    return H_zfs + H_zee


def energy_levels(B_lab: np.ndarray, nv_axis: np.ndarray):
    """Return (eigenvalues in MHz, eigenvectors), sorted ascending."""
    vals, vecs = eigh(hamiltonian(B_lab, nv_axis))
    return vals, vecs


# ── ODMR transition frequencies ────────────────────────────────────────────────

def odmr_frequencies(B_lab: np.ndarray, nv_axis: np.ndarray):
    """
    Two allowed ODMR transition frequencies (MHz):
        f₋ = E(ms=−1) − E(ms=0)
        f₊ = E(ms=+1) − E(ms=0)

    Valid for |B| well below the ground-state level anti-crossing
    (GSLAC ≈ D / γe ≈ 102.7 mT).

    Returns
    -------
    f_minus, f_plus : floats in MHz
    """
    vals, _ = energy_levels(B_lab, nv_axis)
    # With H = D·Sz² + Zeeman and B < GSLAC:
    #   vals[0] = ms=0  (≈0 at low field)
    #   vals[1] = ms=-1 (≈D − γe·B∥)
    #   vals[2] = ms=+1 (≈D + γe·B∥)
    return vals[1] - vals[0], vals[2] - vals[0]


# ── Level-continuity tracking ──────────────────────────────────────────────────

def track_levels(B_vecs: np.ndarray, nv_axis: np.ndarray) -> np.ndarray:
    """
    Compute energy levels along a field sweep with continuity tracking.
    Uses the Hungarian algorithm on eigenvector overlaps to avoid artificial
    level re-ordering at near-degeneracies.

    Parameters
    ----------
    B_vecs  : (N, 3) array of field vectors in Tesla
    nv_axis : (3,) unit vector

    Returns
    -------
    energies : (N, 3) array in MHz, columns ordered ms = 0, -1, +1
               (ms defined along +nv_axis; sweep should start at low field)
    """
    N = len(B_vecs)
    energies = np.empty((N, 3))
    # Start from the pure spin states |0>, |-1>, |+1> (basis order: +1, 0, -1).
    # At B = 0 the ms = +/-1 levels are degenerate, so the order returned by the
    # eigensolver there is arbitrary and cannot be used to label them.
    vecs_prev = np.eye(3, dtype=complex)[:, [1, 2, 0]]

    for i, B in enumerate(B_vecs):
        vals, vecs = energy_levels(B, nv_axis)
        # Maximise total overlap (Hungarian matching)
        overlap = np.abs(vecs_prev.conj().T @ vecs)   # shape (3, 3)
        _, col_ind = linear_sum_assignment(1.0 - overlap)
        energies[i] = vals[col_ind]
        vecs_prev   = vecs[:, col_ind]

    return energies


# ── Simulation 1: energy levels + ODMR vs |B| ─────────────────────────────────

def plot_energy_and_odmr(theta_deg: float = 54.74, phi_deg: float = 45.0,
                          B_max: float = 0.10, nv_label: str = '[111]',
                          n_points: int = 400):
    """
    Energy levels and ODMR transition frequencies vs. field magnitude.

    Parameters
    ----------
    theta_deg, phi_deg : field direction in degrees from lab [001] axis
    B_max   : maximum field (Tesla)
    nv_label: one of '[111]', '[1-1-1]', '[-11-1]', '[-1-11]'
    n_points: number of field steps
    """
    nv_axis = NV_AXES[nv_label]
    theta   = np.radians(theta_deg)
    phi     = np.radians(phi_deg)
    b_hat   = np.array([np.sin(theta)*np.cos(phi),
                         np.sin(theta)*np.sin(phi),
                         np.cos(theta)])

    B_mags = np.linspace(0., B_max, n_points)
    B_vecs = np.outer(B_mags, b_hat)                  # (N, 3)
    energies = track_levels(B_vecs, nv_axis) * 1e-3   # MHz → GHz

    # ODMR frequencies
    odmr = np.array([odmr_frequencies(B_vecs[i], nv_axis)
                     for i in range(n_points)]) * 1e-3  # GHz

    # ── Plot ──
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    # Panel 1 — energy levels
    # At small B, sorted eigenvalues correspond to: [ms=0, ms=−1, ms=+1]
    lvl_labels = [r'$|m_s = 0\rangle$',
                  r'$|m_s = -1\rangle$',
                  r'$|m_s = +1\rangle$']
    lvl_colors = ['tab:green', 'tab:blue', 'tab:red']
    for k, (lbl, col) in enumerate(zip(lvl_labels, lvl_colors)):
        ax1.plot(B_mags * 1e3, energies[:, k], color=col, lw=2, label=lbl)

    ax1.set_xlabel('Magnetic Field (mT)', fontsize=12)
    ax1.set_ylabel('Energy / $h$  (GHz)', fontsize=12)
    ax1.set_title(f'NV Ground-State Levels  [NV {nv_label}]\n'
                  f'B direction: $\\theta$={theta_deg:.1f}°, $\\phi$={phi_deg:.1f}°',
                  fontsize=12)
    ax1.legend(fontsize=11)
    ax1.grid(True, alpha=0.3)

    # Panel 2 — ODMR transition frequencies
    ax2.plot(B_mags * 1e3, odmr[:, 0], color='tab:purple', lw=2,
             label=r'$f_-$  ($|0\rangle \leftrightarrow |-1\rangle$)')
    ax2.plot(B_mags * 1e3, odmr[:, 1], color='tab:orange', lw=2,
             label=r'$f_+$  ($|0\rangle \leftrightarrow |+1\rangle$)')
    ax2.axhline(D_GS * 1e-3, color='gray', ls='--', lw=1.2,
                label=f'$D$ = {D_GS*1e-3:.3f} GHz')
    ax2.set_xlabel('Magnetic Field (mT)', fontsize=12)
    ax2.set_ylabel('ODMR Frequency (GHz)', fontsize=12)
    ax2.set_title('ODMR Transition Frequencies', fontsize=12)
    ax2.legend(fontsize=11)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(FIGURE_DIR / 'zeeman_energy_odmr.png', dpi=300, bbox_inches='tight')
    plt.show()

    # Numerical summary at B_max
    B_vec_max = B_max * b_hat
    vals_max, _ = energy_levels(B_vec_max, nv_axis)
    f1, f2 = odmr_frequencies(B_vec_max, nv_axis)
    B_par  = np.dot(B_vec_max, nv_axis)
    B_perp = np.linalg.norm(np.cross(B_vec_max, nv_axis))
    print("=" * 65)
    print(f"NV CENTER ZEEMAN  ·  (100)-cut diamond  ·  NV {nv_label}")
    print("=" * 65)
    print(f"  B direction   : θ = {theta_deg:.2f}°, φ = {phi_deg:.2f}°")
    print(f"  B∥NV          = {B_par*1e3:.2f} mT")
    print(f"  B⊥NV          = {B_perp*1e3:.2f} mT")
    print(f"\nAt |B| = {B_max*1e3:.1f} mT:")
    print(f"  Eigenvalues   : {vals_max[0]:.2f}  {vals_max[1]:.2f}  "
          f"{vals_max[2]:.2f}  MHz")
    print(f"  f₋ = {f1*1e-3:.4f} GHz      f₊ = {f2*1e-3:.4f} GHz")
    print(f"  Analytic Δf/2 = γe·|B∥| = {GAMMA_E*abs(B_par)*1e-3:.4f} GHz")
    print("=" * 65)


# ── Simulation 2: all four NV orientations ─────────────────────────────────────

def plot_all_orientations(B_direction_deg=(0., 0.), B_max: float = 0.10,
                           n_points: int = 300):
    """
    ODMR frequencies for all four NV families in (100)-cut diamond
    vs. field magnitude for a fixed field direction.

    Parameters
    ----------
    B_direction_deg : (theta_deg, phi_deg) field direction from [001]
    B_max           : maximum field (Tesla)
    """
    theta = np.radians(B_direction_deg[0])
    phi   = np.radians(B_direction_deg[1])
    b_hat = np.array([np.sin(theta)*np.cos(phi),
                      np.sin(theta)*np.sin(phi),
                      np.cos(theta)])

    B_mags = np.linspace(0., B_max, n_points)
    fig, ax = plt.subplots(figsize=(10, 6))
    colors = ['tab:blue', 'tab:red', 'tab:green', 'tab:orange']

    for (label, nv_axis), color in zip(NV_AXES.items(), colors):
        odmr_arr = np.array([
            odmr_frequencies(Bm * b_hat, nv_axis) for Bm in B_mags
        ]) * 1e-3   # GHz
        proj = abs(np.dot(b_hat, nv_axis))
        ax.plot(B_mags * 1e3, odmr_arr[:, 0], color=color, lw=2,
                label=f'NV {label}  (|cos θ| = {proj:.3f})')
        ax.plot(B_mags * 1e3, odmr_arr[:, 1], color=color, lw=2, ls='--')

    ax.axhline(D_GS * 1e-3, color='gray', ls=':', lw=1.2,
               label=f'$D$ = {D_GS*1e-3:.3f} GHz')
    ax.set_xlabel('Magnetic Field (mT)', fontsize=12)
    ax.set_ylabel('ODMR Frequency (GHz)', fontsize=12)
    ax.set_title(
        f'ODMR — All 4 NV Orientations  ·  (100)-cut Diamond\n'
        f'B ∥ [θ={B_direction_deg[0]:.0f}°, φ={B_direction_deg[1]:.0f}°]'
        f'   (solid = $f_-$, dashed = $f_+$)', fontsize=12)
    ax.legend(fontsize=9, loc='upper right')
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(FIGURE_DIR / 'odmr_all_orientations.png', dpi=300, bbox_inches='tight')
    plt.show()


# ── Simulation 3: angular dependence of ODMR splitting ─────────────────────────

def plot_angular_dependence(B_magnitude: float = 0.010, n_angles: int = 181):
    """
    ODMR splitting (f₊ − f₋) vs. polar angle of B for each NV family.

    Analytic expectation: Δf = 2 γe |B · n̂NV|  (linear in projection).
    """
    theta_arr = np.linspace(0., 180., n_angles)
    fig, ax = plt.subplots(figsize=(10, 6))
    colors = ['tab:blue', 'tab:red', 'tab:green', 'tab:orange']

    for (label, nv_axis), color in zip(NV_AXES.items(), colors):
        splittings = []
        for td in theta_arr:
            B_vec = B_magnitude * np.array([np.sin(np.radians(td)), 0.,
                                             np.cos(np.radians(td))])
            f1, f2 = odmr_frequencies(B_vec, nv_axis)
            splittings.append((f2 - f1) * 1e-3)   # GHz
        ax.plot(theta_arr, splittings, color=color, lw=2, label=f'NV {label}')

    # Analytic overlay for [111]
    nv0 = NV_AXES['[111]']
    ana = [2 * GAMMA_E * B_magnitude
           * abs(np.dot(np.array([np.sin(np.radians(t)), 0.,
                                   np.cos(np.radians(t))]), nv0)) * 1e-3
           for t in theta_arr]
    ax.plot(theta_arr, ana, 'k:', lw=1.8,
            label=r'Analytic [111]:  $2\gamma_e |B_\parallel|$')

    ax.set_xlabel('Polar Angle of B from [001] (degrees)', fontsize=12)
    ax.set_ylabel(r'ODMR Splitting  $f_+ - f_-$  (GHz)', fontsize=12)
    ax.set_title(f'Angular Dependence of ODMR Splitting  '
                 f'(|B| = {B_magnitude*1e3:.0f} mT)', fontsize=12)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(FIGURE_DIR / 'angular_odmr_splitting.png', dpi=300, bbox_inches='tight')
    plt.show()


# ── Main ───────────────────────────────────────────────────────────────────────

if __name__ == "__main__":

    print("\n=== Simulation 1: B ∥ [111] NV axis (θ≈54.74°, φ=45°) ===")
    # At θ=54.74°, φ=45°, b_hat ≈ [111]/√3 — perfectly along the [111] NV axis.
    # Expect: f± = D ± γe·B_max → clean linear splitting.
    plot_energy_and_odmr(theta_deg=54.74, phi_deg=45.0, B_max=0.10,
                         nv_label='[111]')

    print("\n=== Simulation 2: B ∥ [001], all four NV orientations ===")
    # All four NV axes are equivalent at [001]: each makes 54.74° with [001].
    # → All four ODMR pairs overlap (degenerate by symmetry).
    plot_all_orientations(B_direction_deg=(0., 0.), B_max=0.10)

    print("\n=== Simulation 3: B ∥ [110] (θ=90°, φ=45°), all orientations ===")
    # [110] direction breaks the 4-fold symmetry of (100) diamond into two pairs.
    plot_all_orientations(B_direction_deg=(90., 45.), B_max=0.10)

    print("\n=== Simulation 4: Angular dependence of ODMR splitting, |B|=10 mT ===")
    plot_angular_dependence(B_magnitude=0.010)

    print(f"\nDone. Figures saved to: {FIGURE_DIR}")
